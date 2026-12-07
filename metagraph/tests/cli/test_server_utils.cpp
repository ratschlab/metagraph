#include <chrono>
#include <functional>
#include <string>
#include <thread>
#include <utility>

#include <netinet/in.h>
#include <sys/socket.h>
#include <unistd.h>
#include <zlib.h>

#include <limits>

#include "gtest/gtest.h"


namespace mtg::cli {
// server_checks.hpp (the declarations, without the HTTP library)
bool peer_closed(int fd);
std::string compress_string(const std::string &text, int level, bool gzip,
                            const std::function<void()> &check, size_t max_piece);
} // namespace mtg::cli

namespace {

using mtg::cli::compress_string;
using mtg::cli::peer_closed;

// a connected TCP pair on the loopback: (client, server side)
std::pair<int, int> tcp_pair() {
    const int listener = ::socket(AF_INET, SOCK_STREAM, 0);
    sockaddr_in addr {};
    addr.sin_family = AF_INET;
    addr.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    addr.sin_port = 0;
    EXPECT_EQ(0, ::bind(listener, reinterpret_cast<sockaddr*>(&addr), sizeof(addr)));
    EXPECT_EQ(0, ::listen(listener, 1));
    socklen_t len = sizeof(addr);
    EXPECT_EQ(0, ::getsockname(listener, reinterpret_cast<sockaddr*>(&addr), &len));
    const int client = ::socket(AF_INET, SOCK_STREAM, 0);
    EXPECT_EQ(0, ::connect(client, reinterpret_cast<sockaddr*>(&addr), sizeof(addr)));
    const int server = ::accept(listener, nullptr, nullptr);
    ::close(listener);
    return { client, server };
}

// the peer's close takes a moment to arrive
bool becomes_closed(int fd) {
    for (int i = 0; i < 200; ++i) {
        if (peer_closed(fd))
            return true;
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    return false;
}

// The departure check of a /search: a peek that consumes nothing tells a connected client
// (idle, or with a request waiting) from one that closed, half-closed or reset its connection
TEST(PeerClosed, TellsAGoneClient) {
    {
        auto [client, server] = tcp_pair();
        EXPECT_FALSE(peer_closed(server));
        const char data[] = "GET / HTTP/1.1\r\n\r\n";
        ASSERT_EQ(static_cast<ssize_t>(sizeof(data) - 1), ::send(client, data, sizeof(data) - 1, 0));
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
        EXPECT_FALSE(peer_closed(server)) << "a pipelined request waiting";
        // the peek consumed nothing
        char buf[64];
        EXPECT_EQ(static_cast<ssize_t>(sizeof(data) - 1), ::recv(server, buf, sizeof(buf), 0));
        EXPECT_FALSE(peer_closed(server));
        ::close(client);
        EXPECT_TRUE(becomes_closed(server)) << "closed";
        ::close(server);
    }
    {
        auto [client, server] = tcp_pair();
        ::shutdown(client, SHUT_WR);
        EXPECT_TRUE(becomes_closed(server)) << "half-closed";
        ::close(client);
        ::close(server);
    }
    {
        auto [client, server] = tcp_pair();
        linger l { 1, 0 };
        ::setsockopt(client, SOL_SOCKET, SO_LINGER, &l, sizeof(l));
        ::close(client);
        EXPECT_TRUE(becomes_closed(server)) << "reset";
        ::close(server);
    }
    EXPECT_TRUE(peer_closed(-1));
}

// Bytes waiting past the request — a trailing CRLF (RFC 9112 §2.2), a pipelined request — hide
// a close behind them from a peek, which returns the bytes: the connection's TCP state tells. A
// client that sent them and stays connected is not gone; nothing is consumed either way
TEST(PeerClosed, SeesACloseBehindWaitingBytes) {
#if defined(__linux__) || defined(__APPLE__)
    for (const std::string &waiting : { std::string("\r\n"),
                                        std::string("GET /stats HTTP/1.1\r\nHost: x\r\n\r\n") }) {
        for (const char *how : { "close", "half-close", "reset" }) {
            auto [client, server] = tcp_pair();
            ASSERT_EQ(static_cast<ssize_t>(waiting.size()),
                      ::send(client, waiting.data(), waiting.size(), 0));
            std::this_thread::sleep_for(std::chrono::milliseconds(20));
            EXPECT_FALSE(peer_closed(server)) << how << ": connected, bytes waiting";
            if (std::string(how) == "reset") {
                linger l { 1, 0 };
                ::setsockopt(client, SOL_SOCKET, SO_LINGER, &l, sizeof(l));
                ::close(client);
            } else if (std::string(how) == "half-close") {
                ::shutdown(client, SHUT_WR);
            } else {
                ::close(client);
            }
            EXPECT_TRUE(becomes_closed(server)) << how << " behind " << waiting.size()
                                                << " waiting byte(s)";
            if (std::string(how) != "reset") {
                // the peek consumed nothing: the bytes are still there to read
                char buf[64];
                EXPECT_EQ(static_cast<ssize_t>(waiting.size()),
                          ::recv(server, buf, sizeof(buf), MSG_DONTWAIT)) << how;
            }
            if (std::string(how) == "half-close")
                ::close(client);
            ::close(server);
        }
    }
#endif
}

// The server's own shutdown (the HTTP server's content timeout) behind waiting bytes: Linux
// keeps the bytes, so the peek returns them and the state is FIN_WAIT2, which must not read
// "connected" while the client keeps its end open — the search would compute on past the
// timeout. macOS discards them on SHUT_RD: the peek reads the end. Gone on both. A descriptor
// that holds no connection — not a socket, or closed — is gone too, as the header says
// (ENOTSOCK and EBADF must not read "connected")
TEST(PeerClosed, SeesTheServersOwnShutdown) {
#if defined(__linux__) || defined(__APPLE__)
    for (const std::string &waiting : { std::string("\r\n"),
                                        std::string("GET /stats HTTP/1.1\r\nHost: x\r\n\r\n") }) {
        auto [client, server] = tcp_pair();
        ASSERT_EQ(static_cast<ssize_t>(waiting.size()),
                  ::send(client, waiting.data(), waiting.size(), 0));
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
        EXPECT_FALSE(peer_closed(server)) << "connected, " << waiting.size() << " byte(s) waiting";
        ::shutdown(server, SHUT_RDWR);
        // the client keeps its end open: only the server's state tells
        EXPECT_TRUE(becomes_closed(server)) << "own shutdown behind " << waiting.size()
                                            << " waiting byte(s)";
        ::close(client);
        ::close(server);
    }
    {
        // nothing waiting: the peek reads the end on both platforms
        auto [client, server] = tcp_pair();
        ::shutdown(server, SHUT_RDWR);
        EXPECT_TRUE(becomes_closed(server)) << "own shutdown, nothing waiting";
        ::close(client);
        ::close(server);
    }
#endif
    int pipe_fds[2];
    ASSERT_EQ(0, ::pipe(pipe_fds));
    EXPECT_TRUE(peer_closed(pipe_fds[0])) << "not a socket";
    ::close(pipe_fds[0]);
    ::close(pipe_fds[1]);
    // the descriptor just closed: nothing in this test opens another one before the call
    EXPECT_TRUE(peer_closed(pipe_fds[0])) << "a closed descriptor";
}

std::string inflate_string(const std::string &compressed) {
    z_stream zs {};
    EXPECT_EQ(Z_OK, inflateInit(&zs));
    zs.next_in = reinterpret_cast<Bytef*>(const_cast<char*>(compressed.data()));
    zs.avail_in = compressed.size();
    std::string out;
    char buffer[4096];
    int ret;
    do {
        zs.next_out = reinterpret_cast<Bytef*>(buffer);
        zs.avail_out = sizeof(buffer);
        ret = inflate(&zs, Z_NO_FLUSH);
        out.append(buffer, sizeof(buffer) - zs.avail_out);
    } while (ret == Z_OK);
    EXPECT_EQ(Z_STREAM_END, ret);
    inflateEnd(&zs);
    return out;
}

// zlib takes at most 4 GiB of input per call: a body fed in pieces decompresses whole,
// shown here with pieces of a few bytes instead of 4 GiB
TEST(CompressString, FeedsTheWholeInput) {
    std::string body;
    for (int i = 0; body.size() < 100'000; ++i) {
        body += "{\"seq_description\":\"q" + std::to_string(i) + "\"},";
    }
    // 0 and SIZE_MAX mean zlib's own limit
    for (size_t piece : { size_t(0), size_t(1), size_t(7), size_t(4096), body.size(),
                          body.size() + 1, std::numeric_limits<size_t>::max() }) {
        EXPECT_EQ(body, inflate_string(compress_string(body, Z_BEST_COMPRESSION, false, nullptr,
                                                       piece)))
                << "piece " << piece;
    }
    EXPECT_EQ("", inflate_string(compress_string("", Z_BEST_COMPRESSION, false, nullptr, 7)));
}

} // namespace
