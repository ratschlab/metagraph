"""A /search whose client is gone: once the client's close, reset or half-close of its connection
has reached the server, the request starts no further record, batch or pair (a record in progress
finishes), writes nothing, closes the connection and logs one line:

  [Server] Request <id>: client gone, /search stopped: <r> of <n> records started, <p> of <P>
  pairs started; no response written

so that its handler and its threads are free for the next request long before the request would
have ended. With the result cache on, a client gone stops nothing: the request computes to its
end and stores its answer, so that the client's retry is a hit.

The fixture is slow by construction: a telomere-like pair (50 records each holding (CCCTAA)n, so
that each repeat k-mer has about 330 coordinates in every record) searched with many records of
the repeat, query_coords. Each test measures the request without a disconnect on its own server
right before, closes at a fraction of that time and states the numbers it saw (stderr). A request
too fast here to be stopped meaningfully skips the test (with the reason), rather than failing it.
"""

import json
import os
import random
import re
import select
import shlex
import socket
import subprocess
import sys
import threading
import time
import unittest
from tempfile import TemporaryDirectory

import requests

from base import PROTEIN_MODE, TestingBase, METAGRAPH, graph_file_extension

ROW_DIFF_BRWT_COORD = '.row_diff_brwt_coord.annodbg'
STOP = re.compile(r'Request (\d+): (client gone), /search stopped: (\d+) of (\d+) '
                  r'records started, (\d+) of (\d+) pairs started; no response written\n')
STARTED = re.compile(r'\[Server\] /search request (\d+) from ')
LISTENING = re.compile(r'\[Server\] Listening on port (\d+)')
# the client closes at this fraction of the undisturbed request's time, measured on the same
# server right before; a request faster than MIN_FULL_S skips the test (a stop could not be told
# from the request's end)
CLOSE_AT = 0.15
MIN_FULL_S = 1.5


def done_line(request_id):
    """the line of |request_id| that process_request logs once it has handed its answer to
    the HTTP server for sending (never for a stopped request)"""
    return re.compile(rf'\[Server\] Request {request_id} processing time: ')


def note(*args):
    print('[test_search_stop]', *args, file=sys.stderr, flush=True)


def by_pair(text):
    """the answer |text| of a list of graphs with each record's rows and cuts in one order: a
    multi-graph /search appends the pairs' rows and cuts in the order the pairs finish"""
    answer = json.loads(text)
    for record in answer:
        for field in ('results', 'cuts'):
            if field in record:
                record[field].sort(key=lambda value: json.dumps(value, sort_keys=True))
    return answer


class Server:
    """A server_query process on a port of its own choice (--port 0), ready once GET /stats
    answers 200; |threads| is its -p (the graph pool the pairs of a request run on, and its HTTP
    threads)."""

    def __init__(self, args, log_path, threads, timeout=300):
        os.environ['NO_PROXY'] = '127.0.0.1'
        self.log_path = log_path
        self.log = open(log_path, 'ab')
        start = os.path.getsize(log_path)
        self.process = subprocess.Popen(
            shlex.split(METAGRAPH) + ['server_query'] + list(args)
            + ['--port', '0', '--address', '127.0.0.1', '-p', str(threads)],
            stdout=self.log, stderr=subprocess.STDOUT)
        deadline = time.monotonic() + timeout
        while time.monotonic() < deadline:
            if self.process.poll() is not None:
                break
            m = LISTENING.search(self.text(), start)
            if m:
                self.port = int(m.group(1))
                try:
                    if requests.get(self.url('stats'), timeout=10).status_code == 200:
                        return
                except requests.exceptions.RequestException:
                    pass
            time.sleep(0.1)
        self.stop()
        raise AssertionError(f"Couldn't start the server: {args} (log: {log_path})")

    def url(self, route):
        return f'http://127.0.0.1:{self.port}/{route}'

    def post(self, route, payload):
        return requests.post(self.url(route), data=json.dumps(payload), timeout=300)

    def text(self):
        with open(self.log_path) as f:
            return f.read()

    def stop(self):
        if self.process.poll() is None:
            self.process.kill()
            self.process.wait()
        self.log.close()


@unittest.skipIf(PROTEIN_MODE, "the fixture is DNA")
class TestSearchStop(TestingBase):
    k = 31
    single_records = 100
    multi_records = 30
    names = [f't{i:02d}' for i in range(6)]
    started = 0
    # the single-graph request's answer text without a disconnect, computed once (the text does
    # not depend on the load; the times are measured by each test on its own server)
    reference = None

    @classmethod
    def setUpClass(cls):
        cls.tempdir = TemporaryDirectory()
        d = cls.tempdir.name
        rng = random.Random(23)
        flank = lambda: ''.join(rng.choice('AGT') for _ in range(40))
        cls.fasta = f'{d}/pt.fa'
        with open(cls.fasta, 'w') as f:
            for i in range(50):
                f.write(f'>t{i}\n{flank()}{"CCCTAA" * 333}{flank()}\n')
        cls.graph = f'{d}/pt' + graph_file_extension['succinct']
        anno = f'{d}/pt_anno'
        cls._build_graph(cls.fasta, f'{d}/pt', cls.k, 'succinct', 'basic')
        cls._annotate_graph(cls.fasta, cls.graph, anno, 'row_diff_brwt_coord',
                            anno_type='filename')
        res = subprocess.run(shlex.split(METAGRAPH) + [
            'annotate', '--anno-filename', '--index-header-coords', '-i', cls.graph, '-o', anno,
            cls.fasta], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        assert res.returncode == 0, res.stderr.decode()
        cls.anno = anno + ROW_DIFF_BRWT_COORD
        cls.csv = f'{d}/graphs.csv'
        with open(cls.csv, 'w') as f:
            for name in cls.names:
                f.write(f'{name},{cls.graph},{cls.anno}\n')
        cls.servers = []

    @classmethod
    def tearDownClass(cls):
        for server in cls.servers:
            server.stop()
        cls.tempdir.cleanup()

    def tearDown(self):
        for server in self.servers:
            server.stop()
        self.servers.clear()

    def server(self, extra=(), multi=False, p=1, e=2):
        TestSearchStop.started += 1
        log = os.path.join(self.tempdir.name, f'server_{TestSearchStop.started}.log')
        args = [self.csv] if multi else ['-i', self.graph, '-a', self.anno]
        # --cache-size 0 unless the test sets the cache (the default is 1 GB, with which a
        # repeated request would be a cache hit and a client gone stops nothing)
        if '--cache-size' not in extra:
            extra = ['--cache-size', '0'] + list(extra)
        server = Server(args + ['--threads-each', str(e)] + list(extra), log, threads=p)
        self.servers.append(server)
        return server

    # -------------------------------------------------------------------- requests

    def body(self, records, multi=False, name='q'):
        fasta = ''.join(f'>{name}{i}\n{"CCCTAA" * 50}\n' for i in range(records))
        body = {'FASTA': fasta, 'top_labels': 1000, 'discovery_fraction': 0.0,
                'query_coords': True}
        if multi:
            body['graphs'] = list(self.names)
        return body

    def timed(self, server, body):
        """the answer of |body| and its wall time"""
        t = time.monotonic()
        r = server.post('search', body)
        elapsed = time.monotonic() - t
        self.assertEqual(200, r.status_code, r.text[:2000])
        return r, elapsed

    def send(self, server, body, *pipelined):
        """|body| POSTed on a raw socket, and each of |pipelined| behind it on the same
        connection (in the same write); the caller closes the socket (the client leaving)"""
        def post(payload):
            data = json.dumps(payload).encode()
            return (f'POST /search HTTP/1.1\r\nHost: 127.0.0.1:{server.port}\r\n'
                    f'Content-Type: application/json\r\nContent-Length: {len(data)}\r\n\r\n'
                    ).encode() + data
        sock = socket.create_connection(('127.0.0.1', server.port))
        sock.sendall(b''.join(post(payload) for payload in (body,) + pipelined))
        return sock

    def request_ids(self, server, before):
        return [int(m.group(1)) for m in STARTED.finditer(server.text()) if m.start() >= before]

    def wait_for(self, server, before, pattern, timeout):
        """the first match of |pattern| after |before| bytes of the log, and when it was seen"""
        deadline = time.monotonic() + timeout
        while True:
            m = next((m for m in pattern.finditer(server.text()) if m.start() >= before), None)
            if m:
                return m, time.monotonic()
            if time.monotonic() > deadline:
                self.fail(f'no {pattern.pattern!r} within {timeout} s: {server.text()[before:][-3000:]}')
            time.sleep(0.02)

    def stopped_quietly(self, server, before, request_id):
        """no line of |request_id| after |before| but its start and its stop: no answer"""
        text = server.text()[before:]
        for line in text.splitlines():
            if re.search(rf'Request {request_id}\b', line) or re.search(rf'request {request_id} ', line):
                self.assertTrue(STOP.search(line + '\n') or STARTED.search(line), line)

    def close_after(self, full_s):
        """when the client closes, after its request started: CLOSE_AT of the undisturbed
        request's |full_s| (measured on the same server right before). A request faster than
        MIN_FULL_S skips the test: its stop could not be told from its end"""
        if full_s < MIN_FULL_S:
            self.skipTest(f'the undisturbed request took {full_s:.2f} s here, less than '
                          f'{MIN_FULL_S} s: too fast to stop it meaningfully')
        return CLOSE_AT * full_s

    def skip_if_answered(self, sock, after_s, full_s):
        """skips the test if the answer to |sock|'s request has begun to arrive (or the
        connection ended) within |after_s|, before its client closes: the request ran much
        faster than the undisturbed one measured right before (|full_s|)"""
        readable, _, _ = select.select([sock], [], [], 0)
        if readable:
            sock.close()
            self.skipTest(f'the request was answered within {after_s:.2f} s, before its client '
                          f'closed, although the undisturbed one took {full_s:.2f} s right '
                          f'before: the load changed, too fast here to stop it meaningfully')

    def wait_for_stop(self, server, before, request_id, at_close, timeout):
        """the first stop line after |before| bytes of the log, and when it was seen. If
        |request_id| is answered instead, the test fails (it computed to its end although its
        client had gone) — unless the answer was logged before the close (the log's length
        |at_close| then), which skips it: too fast here to stop it"""
        done = done_line(request_id)
        deadline = time.monotonic() + timeout
        while True:
            text = server.text()
            m = next((m for m in STOP.finditer(text) if m.start() >= before), None)
            if m:
                return m, time.monotonic()
            d = next((d for d in done.finditer(text) if d.start() >= before), None)
            if d and d.start() < at_close:
                self.skipTest(f'request {request_id} was answered before its client closed: '
                              f'too fast here to stop it meaningfully')
            if d:
                self.fail(f'request {request_id} computed to its end and was answered after its '
                          f'client had gone: {text[before:][-3000:]}')
            if time.monotonic() > deadline:
                self.fail(f'no {STOP.pattern!r} within {timeout} s: {text[before:][-3000:]}')
            time.sleep(0.02)

    def disconnect(self, server, body, after_s, full_s, then=None):
        """|body| sent and its client gone after |after_s| (|then| called right after the
        close; |full_s| the undisturbed request's time): (request id, the stop line's match, the
        seconds from the close to the line, the log's length before)"""
        before = len(server.text())
        sock = self.send(server, body)
        m, _ = self.wait_for(server, before, STARTED, 30)
        request_id = int(m.group(1))
        time.sleep(after_s)
        self.skip_if_answered(sock, after_s, full_s)
        sock.close()
        at_close = len(server.text())
        closed = time.monotonic()
        follower = threading.Thread(target=then, args=(closed,)) if then else None
        if follower:
            follower.start()
        try:
            m, seen = self.wait_for_stop(server, before, request_id, at_close, 120)
        finally:
            if follower:
                follower.join(timeout=300)
        self.assertEqual(request_id, int(m.group(1)))
        return request_id, m, seen - closed, before

    def reference_text(self):
        """the single-graph request's answer text without a disconnect (-p 1 --threads-each 2,
        no cache), computed once: the text does not depend on the load"""
        if TestSearchStop.reference is None:
            server = self.server(p=1, e=2)
            r, _ = self.timed(server, self.body(self.single_records))
            TestSearchStop.reference = r.text
            self.stop_server(server)
        return TestSearchStop.reference

    # -------------------------------------------------------------------- tests

    def test_single_graph_stop_frees_the_handler(self):
        """-p 1: one handler. The stopped request leaves it free: a second /search is answered
        long before the first would have ended"""
        server = self.server(p=1, e=2)
        body = self.body(self.single_records)
        # the undisturbed request, on this server right before
        reference, full_s = self.timed(server, body)
        small = self.body(1, name='s')
        small_ref, _ = self.timed(server, small)
        # a second request sent right after the close: the one handler answers it once the first
        # stopped
        second = {}

        def next_request(closed):
            second['r'] = server.post('search', small)
            second['s'] = time.monotonic() - closed

        close_s = self.close_after(full_s)
        request_id, m, stop_s, before = self.disconnect(server, body, close_s, full_s,
                                                        then=next_request)
        self.assertEqual('client gone', m.group(2))
        started, records, pairs_started, pairs = (int(m.group(i)) for i in (3, 4, 5, 6))
        self.assertEqual(self.single_records, records)
        self.assertLess(started, records)
        self.assertEqual((1, 1), (pairs_started, pairs))
        self.assertEqual(200, second['r'].status_code)
        self.assertEqual(small_ref.text, second['r'].text)
        second_s = second['s']
        note(f'single graph -p 1 --threads-each 2: full {full_s:.2f} s; closed at {close_s:.2f} '
             f's, stopped {stop_s:.2f} s after the close ({started} of {records} records '
             f'started); the next request answered {second_s:.2f} s after the close')
        # the stop comes within a record or two of the close, not at the request's end, and the
        # handler is free then: the next request is answered while the first would still run
        self.assertLess(close_s + stop_s, 0.6 * full_s)
        self.assertLess(close_s + second_s, 0.6 * full_s)
        self.stopped_quietly(server, before, request_id)
        # and the undisturbed request is answered as before, byte for byte
        r, _ = self.timed(server, body)
        self.assertEqual(reference.text, r.text)

    def test_multi_graph_stop_states_the_pairs(self):
        """a list of graphs (-p 2 --threads-each 2): the pairs not started stay so"""
        server = self.server(multi=True, p=2, e=2)
        body = self.body(self.multi_records, multi=True)
        reference, full_s = self.timed(server, body)
        close_s = self.close_after(full_s)
        request_id, m, stop_s, before = self.disconnect(server, body, close_s, full_s)
        self.assertEqual('client gone', m.group(2))
        started, records, pairs_started, pairs = (int(m.group(i)) for i in (3, 4, 5, 6))
        self.assertEqual(self.multi_records, records)
        self.assertEqual(len(self.names), pairs)
        self.assertLess(pairs_started, pairs)
        self.assertGreaterEqual(pairs_started, 1)
        self.assertLessEqual(started, records)
        note(f'multi graph -p 2 --threads-each 2, {pairs} pairs: full {full_s:.2f} s; closed at '
             f'{close_s:.2f} s, stopped {stop_s:.2f} s after the close ({started} of {records} '
             f'records, {pairs_started} of {pairs} pairs started)')
        self.assertLess(close_s + stop_s, 0.6 * full_s)
        self.stopped_quietly(server, before, request_id)
        r, _ = self.timed(server, body)
        self.assertEqual(by_pair(reference.text), by_pair(r.text))

    def test_pipelined_request_never_starts(self):
        """A request pipelined behind a /search on the same connection: once the client is gone
        (closed, or half-closed), the /search stops and the server closes the connection
        instead of reading the next request on it (close_connection_after_response), so the
        pipelined request never starts. A half-closed client reads nothing and the end of the
        connection"""
        server = self.server(p=1, e=2)
        body = self.body(self.single_records)
        # the undisturbed request, on this server right before
        _, full_s = self.timed(server, body)
        close_s = self.close_after(full_s)
        pipelined = self.body(1, name='p')
        sentinel = self.body(1, name='s')
        for how in ('close', 'half-close'):
            with self.subTest(how=how):
                before = len(server.text())
                sock = self.send(server, body, pipelined)
                m, _ = self.wait_for(server, before, STARTED, 30)
                request_id = int(m.group(1))
                time.sleep(close_s)
                self.skip_if_answered(sock, close_s, full_s)
                received = b''
                if how == 'close':
                    sock.close()
                    at_close = len(server.text())
                else:
                    sock.shutdown(socket.SHUT_WR)
                    at_close = len(server.text())
                    half_closed = time.monotonic()
                    sock.settimeout(60)
                    try:
                        while True:
                            chunk = sock.recv(65536)
                            if not chunk:
                                break
                            received += chunk
                    except ConnectionResetError:
                        pass  # closed (a reset): nothing more to read either
                    ended_s = time.monotonic() - half_closed
                    sock.close()
                m, _ = self.wait_for_stop(server, before, request_id, at_close, 120)
                self.assertEqual(request_id, int(m.group(1)))
                self.assertEqual('client gone', m.group(2))
                self.assertLess(int(m.group(3)), int(m.group(4)))
                # the one handler is free: a request on a new connection is answered. Had the
                # server kept the stopped connection, it would have read the pipelined request
                # already waiting there as soon as the stop line was written
                r, _ = self.timed(server, sentinel)
                time.sleep(0.5)
                text = server.text()[before:]
                ids = self.request_ids(server, before)
                self.assertEqual(2, len(ids), f'the pipelined request started: {text[-3000:]}')
                self.assertEqual(request_id, ids[0])
                self.assertRegex(text, rf'Request {ids[1]} processing time: ')
                self.assertEqual(1, len(STOP.findall(text)), text[-3000:])
                self.stopped_quietly(server, before, request_id)
                if how == 'half-close':
                    # nothing written, and the connection closed by the server at the stop
                    self.assertEqual(b'', received)
                    self.assertLess(ended_s, 0.6 * full_s)
                note(f'pipelined, {how}: full {full_s:.2f} s; closed at {close_s:.2f} s; '
                     f'{m.group(3)} of {m.group(4)} records started; the pipelined request '
                     f'never started' + (f'; the connection ended {ended_s:.2f} s after the '
                                         f'half-close, nothing read' if how == 'half-close'
                                         else ''))

    def attached(self, server, request_id):
        """where |request_id|'s parsed body is logged (-v): its handler acquires the cache entry
        right after, with no wait between"""
        m = re.search(rf'\[Server\] Request {request_id}: \{{', server.text())
        self.assertTrue(m, f'no parsed body of request {request_id} (is the server on -v?)')
        return m.start()

    def test_cache_waiter_gets_the_whole_answer(self):
        """--cache-size above 0: the producer computes on when its client leaves, and a duplicate
        that waits for its entry gets the answer byte for byte"""
        reference = self.reference_text()
        body = self.body(self.single_records)
        server = self.server(['--cache-size', '1', '-v'], p=2, e=2)
        # the undisturbed request's time, on this server right before: the same records under
        # other names (a cache key of their own, so that |body| is no hit)
        _, full_s = self.timed(server, self.body(self.single_records, name='m'))
        attach_s = self.close_after(full_s)
        before = len(server.text())
        sock = self.send(server, body)
        self.wait_for(server, before, STARTED, 30)
        producer = self.request_ids(server, before)[0]
        answer = {}

        def duplicate():
            answer['r'] = server.post('search', body)

        waiter = threading.Thread(target=duplicate)
        waiter.start()
        deadline = time.monotonic() + 30
        while len(self.request_ids(server, before)) < 2:
            self.assertLess(time.monotonic(), deadline)
            time.sleep(0.02)
        # the duplicate's handler parses its body and attaches to the entry within this
        time.sleep(attach_s)
        sock.close()
        at_close = len(server.text())
        waiter.join(timeout=300)
        r = answer['r']
        self.assertEqual(200, r.status_code, r.text[:2000])
        self.assertEqual(reference, r.text)
        text = server.text()[before:]
        self.assertIsNone(STOP.search(text), text[-3000:])
        # stored after the close: the producer ran on past its client's leaving
        store = re.search(rf'Request {producer}: cache STORE', server.text())
        self.assertTrue(store, text[-3000:])
        if store.start() < at_close:
            self.skipTest(f'the producer stored its answer before its client closed '
                          f'({attach_s:.2f} s after the duplicate started; the undisturbed '
                          f'request took {full_s:.2f} s right before): too fast here')
        dup = self.request_ids(server, before)[1]
        self.assertRegex(text, rf'Request {dup}: cache HIT')
        # and the duplicate had attached before the close, so before STORE: a waiter, not a hit
        # on the stored answer
        self.assertLess(self.attached(server, dup), at_close)

    def test_cache_retry_gets_the_stored_answer(self):
        """--cache-size above 0: a client that closes and sends its request again gets the
        stored answer. The first request computes to its end although its client left and
        stores it; the retry is a hit (as a waiter, or after the store), the answer byte for
        byte the undisturbed one's"""
        reference = self.reference_text()
        body = self.body(self.single_records)
        server = self.server(['--cache-size', '1'], p=2, e=2)
        # the undisturbed request's time, on this server right before (under other names: a
        # cache key of their own)
        _, full_s = self.timed(server, self.body(self.single_records, name='m'))
        close_s = self.close_after(full_s)
        before = len(server.text())
        sock = self.send(server, body)
        self.wait_for(server, before, STARTED, 30)
        first = self.request_ids(server, before)[0]
        time.sleep(close_s)
        sock.close()
        at_close = len(server.text())
        closed = time.monotonic()
        time.sleep(0.05)
        r = server.post('search', body)
        retry_s = time.monotonic() - closed
        self.assertEqual(200, r.status_code, r.text[:2000])
        self.assertEqual(reference, r.text)
        text = server.text()[before:]
        self.assertIsNone(STOP.search(text), text[-3000:])
        store = re.search(rf'Request {first}: cache STORE', server.text())
        self.assertTrue(store, text[-3000:])
        if store.start() < at_close:
            self.skipTest(f'the first request stored its answer before its client closed (at '
                          f'{close_s:.2f} s; the undisturbed request took {full_s:.2f} s right '
                          f'before): too fast here')
        retry = self.request_ids(server, before)[1]
        self.assertRegex(text, rf'Request {retry}: cache HIT')
        self.assertNotRegex(text, rf'Request {retry}: cache STORE')
        note(f'cache retry: full {full_s:.2f} s; closed at {close_s:.2f} s, the retry (sent 0.05 '
             f's after the close) answered {retry_s:.2f} s after the close')
        # the retry waited for the rest of the first request, not for a computation of its own
        self.assertLess(close_s + retry_s, 1.5 * full_s)

    def test_half_close_is_a_client_gone(self):
        """A client that half-closes (shutdown SHUT_WR) after its request reads as gone: nothing
        is written to it and the connection is closed; the stop line says client gone"""
        server = self.server(p=1, e=2)
        body = self.body(self.single_records)
        # the undisturbed request, on this server right before
        _, full_s = self.timed(server, body)
        self.close_after(full_s)
        before = len(server.text())
        sock = self.send(server, body)
        sock.shutdown(socket.SHUT_WR)
        sent = time.monotonic()
        sock.settimeout(60)
        received = b''
        try:
            while True:
                chunk = sock.recv(65536)
                if not chunk:
                    break
                received += chunk
        except ConnectionResetError:
            pass  # closed (a reset): nothing more to read either
        closed_s = time.monotonic() - sent
        sock.close()
        self.assertEqual(b'', received)
        m, _ = self.wait_for(server, before, STOP, 30)
        self.assertEqual('client gone', m.group(2))
        started, records, pairs_started, pairs = (int(m.group(i)) for i in (3, 4, 5, 6))
        self.assertLess(started, records)
        # the one pair counts as started only if one of its records did (usually none: the
        # half-close is there before the first record asks)
        self.assertEqual((1 if started else 0, 1), (pairs_started, pairs))
        self.stopped_quietly(server, before, int(m.group(1)))
        note(f'half-close: full {full_s:.2f} s; the connection closed {closed_s:.2f} s after the '
             f'half-close, nothing read ({m.group(3)} of {m.group(4)} records started)')
        self.assertLess(closed_s, 0.6 * full_s)

    def test_in_ram_wait_is_abandoned(self):
        """`in_ram` on a server on mmap whose --mem-cap-gb holds one pair: a request waiting for
        the memory another request's load holds abandons the wait once its client is gone (it
        loads nothing), while the other request runs on to its answer"""
        size = os.path.getsize(self.graph) + os.path.getsize(self.anno)
        server = self.server(['--mmap', '--mem-cap-gb', f'{1.5 * size / 1e9:.9f}', '-v'],
                             multi=True, p=2, e=2)
        holder = dict(self.body(self.single_records), graphs=['t00'], in_ram=True)
        waiting = dict(self.body(self.multi_records), graphs=['t01'], in_ram=True)
        before = len(server.text())
        answer = {}

        def hold():
            answer['r'] = server.post('search', holder)
            answer['at'] = time.monotonic()

        holding = threading.Thread(target=hold)
        holding.start()
        loading = re.compile(r'Request (\d+): Loading graph ')
        m, _ = self.wait_for(server, before, loading, 60)
        holder_id = int(m.group(1))
        after_load = len(server.text())
        sock = self.send(server, waiting)
        m, _ = self.wait_for(server, after_load, STARTED, 30)
        waiting_id = int(m.group(1))
        # its pair's task began (and waits for the memory)
        self.wait_for(server, after_load,
                      re.compile(rf'Request {waiting_id}: Started querying graph '), 30)
        time.sleep(0.3)
        too_fast = ('the holder answered before {}: the fixture runs too fast here to tell an '
                    'abandoned wait from one that ended with the holder\'s release')
        if not holding.is_alive():
            sock.close()
            self.skipTest(too_fast.format('the close'))
        sock.close()
        at_close = len(server.text())
        closed = time.monotonic()
        try:
            m, seen = self.wait_for_stop(server, after_load, waiting_id, at_close, 60)
        finally:
            holding.join(timeout=300)
        stop_s = seen - closed
        # the holder outlasted the stop line, so the memory was never freed for the waiting one
        if seen >= answer['at']:
            self.skipTest(too_fast.format('the stop line'))
        self.assertEqual(waiting_id, int(m.group(1)))
        self.assertEqual(('client gone', 0, self.multi_records, 0, 1),
                         (m.group(2), *(int(m.group(i)) for i in (3, 4, 5, 6))))
        r = answer['r']
        self.assertEqual(200, r.status_code, r.text[:2000])
        # the wait was abandoned: no load of the waiting request's
        text = server.text()[before:]
        self.assertNotRegex(text, rf'Request {waiting_id}: Loading graph ')
        self.assertRegex(text, rf'Request {holder_id}: Loaded and searched graph ')
        note(f'in_ram wait: stopped {stop_s:.2f} s after the close, the holder answered '
             f'{answer["at"] - seen:.2f} s later')
        self.assertLess(stop_s, 1.0)

    def stop_server(self, server):
        server.stop()
        self.servers.remove(server)


if __name__ == '__main__':
    unittest.main()
