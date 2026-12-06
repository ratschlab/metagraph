#include <algorithm>
#include <cerrno>
#include <limits>

#include <netinet/in.h>
#include <netinet/tcp.h>
#if defined(__APPLE__)
#include <netinet/tcp_fsm.h>
#endif
#include <sys/socket.h>
#include <zlib.h>
#include <json/json.h>
#include <server_http.hpp>

#include "common/logger.hpp"
#include "common/unix_tools.hpp"
#include "server_utils.hpp"


namespace mtg {
namespace cli {

using mtg::common::logger;

/**
 * Compress a STL string using zlib with given compression level and return
 * the binary data.
 * zlib counts input in uInt (32 bits), so the input goes in pieces of at most
 * |max_input_per_call| bytes. A single piece would drop everything past 4 GiB
 * and still finish a valid stream.
 * Source: https://panthema.net/2007/0328-ZLibString.html
 */
std::string compress_string(const std::string &str,
                            int compressionlevel = Z_BEST_COMPRESSION,
                            size_t max_input_per_call = std::numeric_limits<uInt>::max()) {
    z_stream zs; // z_stream is zlib's control structure
    memset(&zs, 0, sizeof(zs));

    if (deflateInit(&zs, compressionlevel) != Z_OK)
        throw std::runtime_error("deflateInit failed while compressing.");

    const char *next_in = str.data();
    size_t remaining = str.size();

    int ret;
    char outbuffer[32768];
    std::string outstring;

    // retrieve the compressed bytes blockwise
    do {
        if (zs.avail_in == 0 && remaining) {
            zs.avail_in = std::min(remaining, max_input_per_call);
            zs.next_in = reinterpret_cast<Bytef *>(const_cast<char *>(next_in));
            next_in += zs.avail_in;
            remaining -= zs.avail_in;
        }
        zs.next_out = reinterpret_cast<Bytef *>(outbuffer);
        zs.avail_out = sizeof(outbuffer);

        ret = deflate(&zs, remaining ? Z_NO_FLUSH : Z_FINISH);

        // append the block to the output string
        outstring.append(outbuffer, sizeof(outbuffer) - zs.avail_out);
    } while (ret == Z_OK);

    deflateEnd(&zs);

    if (ret != Z_STREAM_END) { // an error occurred that was not EOF
        std::ostringstream oss;
        oss << "Exception during zlib compression: (" << ret << ") " << zs.msg;
        throw std::runtime_error(oss.str());
    }

    return outstring;
}

bool is_compression_requested(const std::shared_ptr<HttpServer::Request> &request) {
    auto encoding_header = request->header.find("Accept-Encoding");
    return encoding_header != request->header.end()
            && encoding_header->second.find("deflate") != std::string::npos;
}

namespace {

// The pinned HTTP library exposes no socket accessor. Explicit instantiation can name
// the private member ([temp.spec.general]/6).
auto request_connection(const HttpServer::Request &request);
template <auto Member>
struct ConnectionOf {
    friend auto request_connection(const HttpServer::Request &request) {
        return (request.*Member).lock();
    }
};
template struct ConnectionOf<&HttpServer::Request::connection>;

} // namespace

bool client_gone(const HttpServer::Request &request) {
    auto connection = request_connection(request);
    if (!connection)
        return true;
    return peer_closed(connection->socket->lowest_layer().native_handle());
}

// Queued bytes can hide a FIN or the server's own shutdown from MSG_PEEK.
// A half-closed client can still read. Cache-off searches suppress the response
// only if a stop check observes the FIN before all work has started.
// SYN_RECV can be live with TCP Fast Open.
static bool tcp_peer_finished(int fd) {
#if defined(__linux__)
    struct tcp_info info;
    socklen_t length = sizeof(info);
    if (::getsockopt(fd, IPPROTO_TCP, TCP_INFO, &info, &length) != 0)
        return false;
    return info.tcpi_state != TCP_ESTABLISHED && info.tcpi_state != TCP_SYN_RECV;
#elif defined(__APPLE__)
    struct tcp_connection_info info;
    socklen_t length = sizeof(info);
    if (::getsockopt(fd, IPPROTO_TCP, TCP_CONNECTION_INFO, &info, &length) != 0)
        return false;
    return info.tcpi_state != TCPS_ESTABLISHED && info.tcpi_state != TCPS_SYN_RECEIVED;
#else
    (void)fd;
    return false;
#endif
}

bool peer_closed(int fd) {
    if (fd < 0)
        return true;
    char byte;
    ssize_t n;
    do {
        n = ::recv(fd, &byte, 1, MSG_PEEK | MSG_DONTWAIT);
    } while (n < 0 && errno == EINTR);
    if (n == 0)
        return true;     // closed: an orderly close or a half-close
    if (n > 0) {
        return tcp_peer_finished(fd);
    }
    return errno == ECONNRESET || errno == ENOTCONN || errno == EPIPE || errno == ETIMEDOUT
        || errno == EBADF || errno == ENOTSOCK;
}

Json::Value parse_json_string(const std::string &msg) {
    Json::Value json;

    Json::CharReaderBuilder rbuilder;
    std::unique_ptr<Json::CharReader> reader { rbuilder.newCharReader() };
    std::string errors;

    if (!reader->parse(msg.data(), msg.data() + msg.size(), &json, &errors))
        throw std::invalid_argument("Invalid JSON: " + errors);

    return json;
}

void check_request_fields(const Json::Value &request,
                          std::initializer_list<std::string_view> known) {
    if (!request.isObject())
        throw std::invalid_argument("The request must be a JSON object");
    for (const std::string &name : request.getMemberNames()) {
        if (std::find(known.begin(), known.end(), name) == known.end())
            throw std::invalid_argument("Unknown field '" + name + "'");
    }
}

std::string json_str_with_error_msg(const std::string &msg) {
    Json::Value root;
    root["error"] = msg;
    return Json::writeString(Json::StreamWriterBuilder(), root);
}

void process_request(std::shared_ptr<HttpServer::Response> &response,
                     const std::shared_ptr<HttpServer::Request> &request,
                     size_t request_id,
                     const std::function<std::string(const std::string &)> &process,
                     std::function<void(const SimpleWeb::error_code &)> on_sent) {
    logger->info("[Server] {} request {} from {}", request->path, request_id,
                 request->remote_endpoint().address().to_string());
    Timer timer;
    std::string content = request->content.string();
    SimpleWeb::CaseInsensitiveMultimap header({ { "Content-Type", "application/json" } });
    SimpleWeb::StatusCode status;
    std::string ret;

    try {
        status = SimpleWeb::StatusCode::success_ok;
        // process() is expected to return the response body already
        // serialized as JSON (a std::string).
        ret = process(content);
        if (is_compression_requested(request)) {
            ret = compress_string(ret);
            header.insert(std::make_pair("Content-Encoding", "deflate"));
            header.insert(std::make_pair("Content-Length", std::to_string(ret.size())));
        }
    } catch (const ClientGone &e) {
        // Discard any pipelined request behind the cancelled search.
        logger->info("[Server] Request {}: {}; no response written", request_id, e.what());
        response->close_connection_after_response = true;
        return;
    } catch (const CurrentlyInitializingError& e) {
        logger->info("[Server] Got a request during initialization. Asked to come back later");
        status = SimpleWeb::StatusCode::server_error_service_unavailable;
        header.insert(std::make_pair("Retry-After", "60")); // ask to come back in 60 seconds
        ret = json_str_with_error_msg("Server is currently initializing. Retry after 60 seconds.");
    } catch (const std::exception& e) {
        logger->warn("[Server] Error on request {}: {}", request_id, e.what());
        status = SimpleWeb::StatusCode::client_error_bad_request;
        ret = json_str_with_error_msg(e.what());
    } catch (...) {
        logger->warn("[Server] Error on request {}", request_id);
        status = SimpleWeb::StatusCode::server_error_internal_server_error;
        ret = json_str_with_error_msg("Internal server error");
    }
    double processing_time = timer.elapsed();
    response->write(status, ret, header);
    response->send(std::move(on_sent));
    logger->info("[Server] Request {} processing time: {:.3f} sec, response size: {:.1f} KB, "
                 "finished in {:.3f} sec",
                 request_id, processing_time, (double)ret.size() / 1000, timer.elapsed());
}


} // namespace cli
} // namespace mtg
