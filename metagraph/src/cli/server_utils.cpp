#include <algorithm>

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
 * Source: https://panthema.net/2007/0328-ZLibString.html
 */
std::string compress_string(const std::string &str,
                            int compressionlevel = Z_BEST_COMPRESSION) {
    z_stream zs; // z_stream is zlib's control structure
    memset(&zs, 0, sizeof(zs));

    if (deflateInit(&zs, compressionlevel) != Z_OK)
        throw std::runtime_error("deflateInit failed while compressing.");

    zs.next_in = (Bytef *)(str.data());
    zs.avail_in = str.size(); // set the z_stream's input

    int ret;
    char outbuffer[32768];
    std::string outstring;

    // retrieve the compressed bytes blockwise
    do {
        zs.next_out = reinterpret_cast<Bytef *>(outbuffer);
        zs.avail_out = sizeof(outbuffer);

        ret = deflate(&zs, Z_FINISH);

        if (outstring.size() < zs.total_out) {
            // append the block to the output string
            outstring.append(outbuffer, zs.total_out - outstring.size());
        }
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
                     const std::function<std::optional<std::string>(const std::string &)> &process,
                     std::function<void(const SimpleWeb::error_code &)> on_sent,
                     const SimpleWeb::StatusCode *response_status) {
    logger->info("[Server] {} request {} from {}", request->path, request_id,
                 request->remote_endpoint().address().to_string());
    Timer timer;
    std::string content = request->content.string();
    send_json_response(response, request, request_id, timer, [&] { return process(content); },
                       std::move(on_sent), response_status);
}

void send_json_response(const std::shared_ptr<HttpServer::Response> &response,
                        const std::shared_ptr<HttpServer::Request> &request,
                        size_t request_id, const Timer &timer,
                        const std::function<std::optional<std::string>()> &body,
                        std::function<void(const SimpleWeb::error_code &)> on_sent,
                        const SimpleWeb::StatusCode *response_status) {
    SimpleWeb::CaseInsensitiveMultimap header({ { "Content-Type", "application/json" } });
    if (response_status)
        header.emplace("Cache-Control", "no-store");
    SimpleWeb::StatusCode status;
    std::string ret;

    try {
        status = SimpleWeb::StatusCode::success_ok;
        auto result = body();
        if (!result)
            return;
        ret = std::move(*result);
        if (response_status)
            status = *response_status;
        if (is_compression_requested(request)) {
            ret = compress_string(ret);
            header.insert(std::make_pair("Content-Encoding", "deflate"));
            header.insert(std::make_pair("Content-Length", std::to_string(ret.size())));
        }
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
