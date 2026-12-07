"""A /search whose client is gone: once the client's close, reset or half-close of its connection
has reached the server, the request starts no further record, batch or pair (a record in progress
finishes), writes nothing, closes the connection and logs one line:

  [Server] Request <id>: client gone, /search stopped: <r> of <n> records started, <p> of <P>
  pairs started; no response written

so that its handler and its threads are free for the next request long before the request would
have ended. With the result cache on, a client gone stops nothing: the request computes to its
end and stores its answer, so that the client's retry is a hit.

The server's shutdown (SIGTERM) stops a /search the same way, with `shutdown` in place of
`client gone`, also with the result cache on; an identical request waiting for the stopped one
logs

  [Server] Request <id>: shutdown, /search stopped while waiting for request <producer>; no
  response written

A stop also wins over the answer budget's refusal (--search-max-answer-memory-mb).

The fixture is slow by construction: a telomere-like pair (50 records each holding (CCCTAA)n, so
that each repeat k-mer has about 330 coordinates in every record) searched with many records of
the repeat, query_coords. Tests that schedule a disconnect by time use a fraction of the
uninterrupted search time on the same server. If the search finishes too quickly, they skip.
"""

import json
import os
import random
import re
import select
import shlex
import signal
import socket
import subprocess
import sys
import threading
import time
import unittest
from contextlib import ExitStack
from tempfile import TemporaryDirectory

from base import PROTEIN_MODE, TestingBase, METAGRAPH, graph_file_extension
from query_server import running_server

ROW_DIFF_BRWT_COORD = '.row_diff_brwt_coord.annodbg'
STOP = re.compile(r'Request (\d+): (client gone|shutdown), /search stopped: (\d+) of (\d+) '
                  r'records started, (\d+) of (\d+) pairs started; no response written\n')
STARTED = re.compile(r'\[Server\] /search request (\d+) from ')
# a request that waited for an identical request stopped by a shutdown (the result cache on)
WAITED = re.compile(r'Request (\d+): shutdown, /search stopped while waiting for request (\d+); no '
                    r'response written\n')
BUDGET = re.compile(r'answer budget: values at most (\d+) B a unit, answer (\d+) B')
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


@unittest.skipIf(PROTEIN_MODE, "the fixture is DNA")
class TestSearchStop(TestingBase):
    k = 31
    single_records = 100
    multi_records = 30
    names = [f't{i:02d}' for i in range(6)]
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

    @classmethod
    def tearDownClass(cls):
        cls.tempdir.cleanup()

    def setUp(self):
        self.servers = ExitStack()
        self.addCleanup(self.servers.close)

    def server(self, extra=(), multi=False, p=1, e=2):
        args = [self.csv] if multi else ['-i', self.graph, '-a', self.anno]
        # --cache-size 0 unless the test sets the cache (the default is 1 GB, with which a
        # repeated request would be a cache hit and a client gone stops nothing)
        if '--cache-size' not in extra:
            extra = ['--cache-size', '0'] + list(extra)
        return running_server(*args, '--threads-each', e, '-p', p, *extra, timeout=300)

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
        r = server.client.post(server.search_url, json=body, timeout=300)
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

    def assert_empty_response(self, sock):
        sock.settimeout(60)
        try:
            self.assertEqual(b'', sock.recv(1))
        except ConnectionResetError:
            pass  # A reset also ends the connection without a response.

    def request_ids(self, server, before):
        return [int(m.group(1)) for m in STARTED.finditer(server.log.read_text()) if m.start() >= before]

    def wait_for(self, server, before, pattern, timeout):
        """the first match of |pattern| after |before| bytes of the log, and when it was seen"""
        deadline = time.monotonic() + timeout
        while True:
            m = next((m for m in pattern.finditer(server.log.read_text()) if m.start() >= before), None)
            if m:
                return m, time.monotonic()
            if time.monotonic() > deadline:
                self.fail(f'no {pattern.pattern!r} within {timeout} s: {server.log.read_text()[before:][-3000:]}')
            time.sleep(0.02)

    def stopped_quietly(self, server, before, request_id):
        """no line of |request_id| after |before| but its start and its stop: no answer"""
        text = server.log.read_text()[before:]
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
            text = server.log.read_text()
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
        before = len(server.log.read_text())
        sock = self.send(server, body)
        m, _ = self.wait_for(server, before, STARTED, 30)
        request_id = int(m.group(1))
        time.sleep(after_s)
        self.skip_if_answered(sock, after_s, full_s)
        sock.close()
        at_close = len(server.log.read_text())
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
            with self.server(p=1, e=2) as server:
                r, _ = self.timed(server, self.body(self.single_records))
                TestSearchStop.reference = r.text
        return TestSearchStop.reference

    # -------------------------------------------------------------------- tests

    def test_single_graph_stop_frees_the_handler(self):
        """-p 1: one handler. The stopped request leaves it free: a second /search is answered
        long before the first would have ended"""
        server = self.servers.enter_context(self.server(p=1, e=2))
        body = self.body(self.single_records)
        # the undisturbed request, on this server right before
        reference, full_s = self.timed(server, body)
        small = self.body(1, name='s')
        small_ref, _ = self.timed(server, small)
        # a second request sent right after the close: the one handler answers it once the first
        # stopped
        second = {}

        def next_request(closed):
            second['r'] = server.client.post(server.search_url, json=small, timeout=300)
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
        workers = 2
        server = self.servers.enter_context(self.server(['-v'], multi=True, p=workers, e=2))
        body = self.body(self.multi_records, multi=True)
        reference, _ = self.timed(server, body)
        before = len(server.log.read_text())
        pair_start = re.compile(r'Request (\d+): Started querying graph ')
        with self.send(server, body):
            first, _ = self.wait_for(server, before, pair_start, 30)
            request_id = int(first.group(1))
        at_close = server.log.read_text()
        if f'Request {request_id}: Searched graph ' in at_close:
            self.skipTest('a graph finished before the disconnect')
        m, _ = self.wait_for_stop(server, before, request_id, len(at_close), 120)
        self.assertEqual(request_id, int(m.group(1)))
        self.assertEqual('client gone', m.group(2))
        started, records, pairs_started, pairs = (int(m.group(i)) for i in (3, 4, 5, 6))
        self.assertEqual(self.multi_records, records)
        self.assertEqual(len(self.names), pairs)
        self.assertLessEqual(started, records)
        text = server.log.read_text()[before:]
        entered = len(pair_start.findall(text))
        self.assertLessEqual(pairs_started, entered)
        self.assertLessEqual(entered, workers)
        self.assertEqual(1, len(STOP.findall(text)))
        self.assertNotRegex(text, done_line(request_id))
        r, _ = self.timed(server, body)
        self.assertEqual(by_pair(reference.text), by_pair(r.text))

    def test_pipelined_request_never_starts(self):
        """A request pipelined behind a /search on the same connection: once the client is gone
        (closed, or half-closed), the /search stops and the server closes the connection
        instead of reading the next request on it (close_connection_after_response), so the
        pipelined request never starts. A half-closed client reads nothing and the end of the
        connection"""
        server = self.servers.enter_context(self.server(p=1, e=2))
        body = self.body(self.single_records)
        # the undisturbed request, on this server right before
        _, full_s = self.timed(server, body)
        close_s = self.close_after(full_s)
        pipelined = self.body(1, name='p')
        sentinel = self.body(1, name='s')
        for how in ('close', 'half-close'):
            with self.subTest(how=how):
                before = len(server.log.read_text())
                sock = self.send(server, body, pipelined)
                m, _ = self.wait_for(server, before, STARTED, 30)
                request_id = int(m.group(1))
                time.sleep(close_s)
                self.skip_if_answered(sock, close_s, full_s)
                if how == 'close':
                    sock.close()
                    at_close = len(server.log.read_text())
                else:
                    with sock:
                        sock.shutdown(socket.SHUT_WR)
                        at_close = len(server.log.read_text())
                        self.assert_empty_response(sock)
                m, _ = self.wait_for_stop(server, before, request_id, at_close, 120)
                self.assertEqual(request_id, int(m.group(1)))
                self.assertEqual('client gone', m.group(2))
                self.assertLess(int(m.group(3)), int(m.group(4)))
                # the one handler is free: a request on a new connection is answered. Had the
                # server kept the stopped connection, it would have read the pipelined request
                # already waiting there as soon as the stop line was written
                r, _ = self.timed(server, sentinel)
                time.sleep(0.5)
                text = server.log.read_text()[before:]
                ids = self.request_ids(server, before)
                self.assertEqual(2, len(ids), f'the pipelined request started: {text[-3000:]}')
                self.assertEqual(request_id, ids[0])
                self.assertRegex(text, rf'Request {ids[1]} processing time: ')
                self.assertEqual(1, len(STOP.findall(text)), text[-3000:])
                self.stopped_quietly(server, before, request_id)

    def attached(self, server, request_id):
        """where |request_id|'s parsed body is logged (-v): its handler acquires the cache entry
        right after, with no wait between"""
        m = re.search(rf'\[Server\] Request {request_id}: \{{', server.log.read_text())
        self.assertTrue(m, f'no parsed body of request {request_id} (is the server on -v?)')
        return m.start()

    def test_cache_waiter_gets_the_whole_answer(self):
        """--cache-size above 0: the producer computes on when its client leaves, and a duplicate
        that waits for its entry gets the answer byte for byte"""
        reference = self.reference_text()
        body = self.body(self.single_records)
        server = self.servers.enter_context(self.server(['--cache-size', '1', '-v'], p=2, e=2))
        # the undisturbed request's time, on this server right before: the same records under
        # other names (a cache key of their own, so that |body| is no hit)
        _, full_s = self.timed(server, self.body(self.single_records, name='m'))
        attach_s = self.close_after(full_s)
        before = len(server.log.read_text())
        sock = self.send(server, body)
        self.wait_for(server, before, STARTED, 30)
        producer = self.request_ids(server, before)[0]
        answer = {}

        def duplicate():
            answer['r'] = server.client.post(server.search_url, json=body, timeout=300)

        waiter = threading.Thread(target=duplicate)
        waiter.start()
        deadline = time.monotonic() + 30
        while len(self.request_ids(server, before)) < 2:
            self.assertLess(time.monotonic(), deadline)
            time.sleep(0.02)
        # the duplicate's handler parses its body and attaches to the entry within this
        time.sleep(attach_s)
        sock.close()
        at_close = len(server.log.read_text())
        waiter.join(timeout=300)
        r = answer['r']
        self.assertEqual(200, r.status_code, r.text[:2000])
        self.assertEqual(reference, r.text)
        text = server.log.read_text()[before:]
        self.assertIsNone(STOP.search(text), text[-3000:])
        # stored after the close: the producer ran on past its client's leaving
        store = re.search(rf'Request {producer}: cache STORE', server.log.read_text())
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
        """The producer finishes after its client leaves. A later retry gets the stored answer."""
        reference = self.reference_text()
        body = self.body(self.single_records)
        server = self.servers.enter_context(self.server(['--cache-size', '1'], p=2, e=2))
        # the undisturbed request's time, on this server right before (under other names: a
        # cache key of their own)
        _, full_s = self.timed(server, self.body(self.single_records, name='m'))
        close_s = self.close_after(full_s)
        before = len(server.log.read_text())
        sock = self.send(server, body)
        first, _ = self.wait_for(server, before, STARTED, 30)
        stored = re.compile(rf'Request {first.group(1)}: cache STORE')
        time.sleep(close_s)
        sock.close()
        at_close = len(server.log.read_text())
        store, _ = self.wait_for(server, before, stored, 300)
        if store.start() < at_close:
            self.skipTest('the producer stored its answer before the disconnect')
        r = server.client.post(server.search_url, json=body, timeout=300)
        self.assertEqual(200, r.status_code, r.text[:2000])
        self.assertEqual(reference, r.text)
        text = server.log.read_text()[before:]
        self.assertIsNone(STOP.search(text), text[-3000:])
        retry = self.request_ids(server, before)[1]
        self.assertRegex(text, rf'Request {retry}: cache HIT')
        self.assertNotRegex(text, rf'Request {retry}: cache STORE')

    def test_half_close_is_a_client_gone(self):
        server = self.servers.enter_context(self.server(p=1, e=2))
        before = len(server.log.read_text())
        # Queue the half-closed connection behind a busy handler so even a tiny query
        # reaches its first stop check after the FIN has arrived.
        with self.send(server, self.body(self.single_records)) as holder:
            start, _ = self.wait_for(server, before, STARTED, 30)
            holder_id = int(start.group(1))
            with self.send(server, self.body(1)) as sock:
                sock.shutdown(socket.SHUT_WR)
                if done_line(holder_id).search(server.log.read_text(), before):
                    self.skipTest('the holder finished before the half-close was confirmed')
                holder.close()
                self.assert_empty_response(sock)

        ids = self.request_ids(server, before)
        self.assertEqual(2, len(ids))
        self.assertEqual(holder_id, ids[0])
        stops = {int(m.group(1)): m for m in STOP.finditer(server.log.read_text(), before)}
        self.assertIn(ids[1], stops)
        self.assertEqual(('client gone', '0', '1', '0', '1'), stops[ids[1]].groups()[1:])
        self.stopped_quietly(server, before, ids[1])

    def test_in_ram_wait_is_abandoned(self):
        """`in_ram` on a server on mmap whose --mem-cap-gb holds one pair: a request waiting for
        the memory another request's load holds abandons the wait once its client is gone (it
        loads nothing), while the other request runs on to its answer"""
        size = os.path.getsize(self.graph) + os.path.getsize(self.anno)
        server = self.servers.enter_context(self.server(['--mmap', '--mem-cap-gb', f'{1.5 * size / 1e9:.9f}', '-v'],
                             multi=True, p=2, e=2))
        holder = dict(self.body(self.single_records), graphs=['t00'], in_ram=True)
        waiting = dict(self.body(self.multi_records), graphs=['t01'], in_ram=True)
        before = len(server.log.read_text())
        answer = {}

        def hold():
            answer['r'] = server.client.post(server.search_url, json=holder, timeout=300)

        holding = threading.Thread(target=hold)
        holding.start()
        loading = re.compile(r'Request (\d+): Loading graph ')
        m, _ = self.wait_for(server, before, loading, 60)
        holder_id = int(m.group(1))
        after_load = len(server.log.read_text())
        sock = self.send(server, waiting)
        m, _ = self.wait_for(server, after_load, STARTED, 30)
        waiting_id = int(m.group(1))
        # its pair's task began (and waits for the memory)
        self.wait_for(server, after_load,
                      re.compile(rf'Request {waiting_id}: Started querying graph '), 30)
        time.sleep(0.3)
        sock.close()
        at_close = server.log.read_text()
        holder_done = f'Request {holder_id}: Loaded and searched graph '
        try:
            if holder_done in at_close:
                self.skipTest('the holder finished before the waiter disconnected')
            m, _ = self.wait_for_stop(server, after_load, waiting_id, len(at_close), 60)
        finally:
            holding.join(timeout=300)
        self.assertEqual(waiting_id, int(m.group(1)))
        self.assertEqual(('client gone', 0, self.multi_records, 0, 1),
                         (m.group(2), *(int(m.group(i)) for i in (3, 4, 5, 6))))
        r = answer['r']
        self.assertEqual(200, r.status_code, r.text[:2000])
        text = server.log.read_text()
        self.assertNotRegex(text, rf'Request {waiting_id}: Loading graph ')
        # The holder logs completion just before releasing its RAM reservation.
        self.assertLess(m.start(), text.index(holder_done))

    def shut_down(self, server):
        """SIGTERM, and the seconds until the server exited (with 0)"""
        signalled = time.monotonic()
        server.process.send_signal(signal.SIGTERM)
        self.assertEqual(0, server.process.wait(timeout=60))
        return time.monotonic() - signalled

    def test_shutdown_stops_a_search(self):
        """SIGTERM during a /search: it stops at its next record, nothing is written, and the
        handler returns, so the process exits without the 'did not return' warning"""
        server = self.servers.enter_context(self.server(p=1, e=2))
        body = self.body(self.single_records)
        _, full_s = self.timed(server, body)
        close_s = self.close_after(full_s)
        before = len(server.log.read_text())
        with self.send(server, body) as sock:
            self.wait_for(server, before, STARTED, 30)
            time.sleep(close_s)
            self.skip_if_answered(sock, close_s, full_s)
            exit_s = self.shut_down(server)
            self.assert_empty_response(sock)
        text = server.log.read_text()[before:]
        m = STOP.search(text)
        self.assertTrue(m, text[-3000:])
        self.assertEqual('shutdown', m.group(2))
        self.assertLess(int(m.group(3)), int(m.group(4)))
        self.assertNotIn('did not return within', text)
        self.assertIn('[Server] Stopped', text)
        note(f'shutdown: full {full_s:.2f} s; exited {exit_s:.2f} s after SIGTERM '
             f'({m.group(3)} of {m.group(4)} records started)')

    def test_shutdown_with_a_waiter(self):
        """--cache-size above 0, SIGTERM while a duplicate waits for the producer: both are
        written nothing; the producer's line has the counts, the waiter's names the producer"""
        server = self.servers.enter_context(self.server(['--cache-size', '1', '-v'], p=2, e=2))
        # the undisturbed request's time, on this server right before (under other names: a
        # cache key of their own)
        _, full_s = self.timed(server, self.body(self.single_records, name='m'))
        self.close_after(full_s)
        body = self.body(self.single_records)
        before = len(server.log.read_text())
        with ExitStack() as stack:
            socks = [stack.enter_context(self.send(server, body))]
            self.wait_for(server, before, STARTED, 30)
            socks.append(stack.enter_context(self.send(server, body)))
            deadline = time.monotonic() + 30
            while len(self.request_ids(server, before)) < 2:
                self.assertLess(time.monotonic(), deadline)
                time.sleep(0.02)
            producer, dup = self.request_ids(server, before)[:2]
            # the duplicate logs its attachment to the producer's entry before it waits
            attached = re.compile(rf'Request {dup}: cache WAIT for an identical request still '
                                  r'computing')
            while not attached.search(server.log.read_text(), before):
                if re.search(rf'Request {producer}: cache STORE', server.log.read_text()):
                    self.skipTest('the producer stored its answer before the duplicate attached')
                self.assertLess(time.monotonic(), deadline)
                time.sleep(0.02)
            self.shut_down(server)
            for sock in socks:
                self.assert_empty_response(sock)
        text = server.log.read_text()[before:]
        stops = list(STOP.finditer(text))
        self.assertEqual([(producer, 'shutdown')], [(int(m.group(1)), m.group(2)) for m in stops],
                         text[-3000:])
        self.assertLess(int(stops[0].group(3)), int(stops[0].group(4)))
        waited = list(WAITED.finditer(text))
        self.assertEqual([(dup, producer)], [(int(m.group(1)), int(m.group(2))) for m in waited],
                         text[-3000:])
        self.assertNotIn('cache STORE', text)
        self.assertNotIn('cache HIT', text)

    def test_stop_wins_over_a_refusal(self):
        """A request refused on the answer side (no partial_refusal: once its answer account
        passed, its units' searches run on, building nothing, and it is refused 400
        search_answer_too_large at its end) whose client leaves after the pass and before the end
        is stopped silently: the stop line, no refusal or budget line"""
        # an unbounded run's budget line: the most one unit's values held, and the answer's
        # bytes a record
        with self.server(['--search-max-answer-memory-mb', '100000'], p=1, e=2) as server:
            before = len(server.log.read_text())
            self.timed(server, self.body(self.single_records))
            m = BUDGET.search(server.log.read_text(), before)
            self.assertTrue(m, server.log.read_text()[before:][-3000:])
            values, answer = int(m.group(1)), int(m.group(2))
        # enough records for an answer of 2.5 times a unit's values, and a bound of 1.2 times
        # them: every unit's values fit, the answer passes at about half the records
        records = -(-int(2.5 * values) * self.single_records // answer)
        bound_mb = -(-int(1.2 * values) >> 20)
        # the records answered when the answer account passes the bound (its bytes a record as
        # measured), and the most that can be in progress beside them (--threads-each)
        passed_at = -(-(bound_mb << 20) * self.single_records // answer)
        in_progress = 2
        body = self.body(records)
        server = self.servers.enter_context(
                self.server(['--search-max-answer-memory-mb', str(bound_mb)], p=1, e=2))
        t = time.monotonic()
        r = server.client.post(server.search_url, json=body, timeout=300)
        refused_s = time.monotonic() - t
        self.assertEqual(400, r.status_code, r.text[:2000])
        self.assertIn('search_answer_too_large', r.text)
        if refused_s < 4 * MIN_FULL_S:
            self.skipTest(f'the refused request took {refused_s:.2f} s here: too fast to close '
                          f'between the pass and the end')
        # closed at three quarters of the refused request's time: after the pass, before the end
        close_s = 0.75 * refused_s
        request_id, m, stop_s, before = self.disconnect(server, body, close_s, refused_s)
        self.assertEqual('client gone', m.group(2))
        self.assertEqual(records, int(m.group(4)))
        self.assertLess(int(m.group(3)), records)
        # the bound had passed at the stop: more records had started than the pass needs
        # answered and the threads can hold in progress
        self.assertGreater(int(m.group(3)), passed_at + in_progress,
                           f'the close came before the answer passed the bound (at about '
                           f'{passed_at} of {records} records)')
        self.stopped_quietly(server, before, request_id)
        text = server.log.read_text()[before:]
        self.assertNotIn('search_answer_too_large', text)
        self.assertNotIn('answer budget', text)
        self.assertNotIn('unit refused', text)
        note(f'stop over a refusal: values at most {values} B a unit, {records} records, bound '
             f'{bound_mb} MiB (passed at about {passed_at} records); refused after '
             f'{refused_s:.2f} s; closed at {close_s:.2f} s, stopped {stop_s:.2f} s after the '
             f'close ({m.group(3)} of {m.group(4)} records)')
        self.assertLess(stop_s, 0.15 * refused_s)


if __name__ == '__main__':
    unittest.main()
