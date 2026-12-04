#ifndef __METAGRAPH_SERVER_UTILS_HPP__
#define __METAGRAPH_SERVER_UTILS_HPP__

#include <initializer_list>
#include <stdexcept>
#include <string_view>

#include <server_http.hpp>


namespace mtg {
namespace cli {

using HttpServer = SimpleWeb::Server<SimpleWeb::HTTP>;

/**
 * Run a handler returning serialized JSON, then write the response.
 * on_sent receives the socket write's error code; success does not confirm
 * receipt by the client application. /search uses failures to prioritize
 * retaining results for retries.
 */
void process_request(std::shared_ptr<HttpServer::Response> &response,
                     const std::shared_ptr<HttpServer::Request> &request,
                     size_t request_id,
                     const std::function<std::string(const std::string &)> &process,
                     std::function<void(const SimpleWeb::error_code &)> on_sent = nullptr);

class CurrentlyInitializingError : public std::runtime_error {
  public:
    CurrentlyInitializingError()
        : std::runtime_error("Server is currently initializing") {}
};

// The client of the request is gone: nothing is written, and the connection is closed
// (process_request logs the text as "Request <id>: <text>; no response written")
class ClientGone : public std::runtime_error {
  public:
    using std::runtime_error::runtime_error;
};

/**
 * Whether the client of |request| is gone: peer_closed() on its socket. Safe from any thread
 * while the handler runs, also from several at once (a /search asks it from its pool's and
 * OpenMP's threads): it only reads the socket's state (recv MSG_PEEK|MSG_DONTWAIT, which
 * consumes nothing, and getsockopt), which may run beside another such call; while a handler
 * runs, the HTTP server has no read pending on the socket (the next read starts after the
 * response was sent); the only other thread that can touch it is the content timeout's, whose
 * close() is a shutdown and a cancel (the descriptor stays open), safe beside a peek; and the
 * connection, with its descriptor, lives as long as the handler holds the Request.
 */
bool client_gone(const HttpServer::Request &request);

// Whether the peer of the connected TCP socket |fd| is gone: a non-blocking peek (consuming
// nothing) finds the connection closed — an orderly close or a half-close (the peer will send
// nothing more; nginx's default treats it the same) — or reset, or |fd| holds no connection (a
// negative or closed descriptor, or one that is no socket). Data waiting (a pipelined request,
// a trailing CRLF) hides a close behind it from the peek, so then the kernel's TCP state is
// read (Linux TCP_INFO, macOS TCP_CONNECTION_INFO): any state past ESTABLISHED is gone — the
// peer's FIN (CLOSE_WAIT) or reset (CLOSED), and the server's own shutdown at its content
// timeout (FIN_WAIT1/2 and the states after it), in which nothing can be delivered either —,
// ESTABLISHED (and SYN_RECV, a TCP Fast Open connection's, which this server does not enable)
// connected. On another platform, or for a socket that is not TCP, data waiting reads
// "connected" (a close behind it is then not seen until the data is read). Nothing to read
// yet: connected. An error that says nothing about the peer reads "connected".
bool peer_closed(int fd);

Json::Value parse_json_string(const std::string &msg);

// Refuse a request that is not an object or has a field outside |known|, so that a
// misspelled field is never ignored
void check_request_fields(const Json::Value &request,
                          std::initializer_list<std::string_view> known);

} // namespace cli
} // namespace mtg

#endif // __METAGRAPH_SERVER_UTILS_HPP__
