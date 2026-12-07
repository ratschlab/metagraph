"""Loopback server fixture for HTTP search tests."""

from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
import re
import shlex
import subprocess
import tempfile
import time

import requests

from base import METAGRAPH


@dataclass
class QueryServer:
    client: requests.Session
    port: int
    log: Path
    # the server's process (a test that signals it; the fixture ends it otherwise)
    process: subprocess.Popen = None

    @property
    def search_url(self):
        return f'http://127.0.0.1:{self.port}/search'


@contextmanager
def running_server(*args, timeout=30):
    with tempfile.NamedTemporaryFile() as logfile, requests.Session() as client:
        client.trust_env = False
        log = Path(logfile.name)
        process = subprocess.Popen(
            shlex.split(METAGRAPH) + ['server_query', *map(str, args), '--address', '127.0.0.1', '--port', '0'],
            stdout=logfile, stderr=subprocess.STDOUT)
        try:
            deadline = time.monotonic() + timeout
            while time.monotonic() < deadline:
                if process.poll() is not None:
                    raise AssertionError(f'Server exited during startup: {log.read_text()[-3000:]}')
                match = re.search(r'\[Server\] Listening on port (\d+)', log.read_text())
                if match:
                    port = int(match.group(1))
                    try:
                        if client.get(f'http://127.0.0.1:{port}/stats', timeout=5).status_code == 200:
                            break
                    except requests.RequestException:
                        pass
                time.sleep(0.05)
            else:
                raise AssertionError(f'Server did not become ready: {log.read_text()[-3000:]}')
            yield QueryServer(client, port, log, process)
        finally:
            if process.poll() is None:
                process.terminate()
            try:
                process.wait(timeout=30)
            except subprocess.TimeoutExpired:
                process.kill()
                process.wait(timeout=10)
                raise
