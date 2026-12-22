"""Downloads, against a local server that answers with fixed bytes and hangs up."""

from __future__ import annotations

import hashlib
import socketserver
import threading
from collections.abc import Callable, Iterator
from http.client import HTTPException
from pathlib import Path

import pytest
import yaml

from gemgo.fetch import Cache, sidecar

LINES = b"keep\t1\ndrop\t2\n"
BODY = LINES + b"keep\t3"
LENGTH = b"HTTP/1.1 200 OK\r\nContent-Length: %d\r\n\r\n"
CHUNKED = b"HTTP/1.1 200 OK\r\nTransfer-Encoding: chunked\r\n\r\n%x\r\n"


@pytest.fixture
def serve() -> Iterator[Callable[[bytes], str]]:
    """Start a server for one raw HTTP response; returns its URL."""
    servers = []

    def start(response: bytes) -> str:
        class Handler(socketserver.StreamRequestHandler):
            def handle(self) -> None:
                while self.rfile.readline().strip():
                    pass
                self.wfile.write(response)

        server = socketserver.TCPServer(("127.0.0.1", 0), Handler)
        threading.Thread(target=server.serve_forever, args=(0.01,), daemon=True).start()
        servers.append(server)
        return f"http://127.0.0.1:{server.server_address[1]}/table.tsv"

    yield start
    for server in servers:
        server.shutdown()
        server.server_close()


def keep(line: str) -> str | None:
    return line if line.startswith("keep") else None


@pytest.mark.parametrize("keep_line", [None, keep], ids=["plain", "filtered"])
@pytest.mark.parametrize(
    "response",
    [
        LENGTH % 1000 + LINES,
        # cut off between two chunks: the closing empty chunk never comes
        CHUNKED % len(LINES) + LINES + b"\r\n",
    ],
    ids=["length", "chunked"],
)
def test_truncated_download_is_not_cached(
    tmp_path: Path, serve: Callable[[bytes], str], response: bytes, keep_line: Callable
) -> None:
    dest = tmp_path / "table.tsv"
    with pytest.raises((OSError, HTTPException)):
        Cache(tmp_path).download(serve(response), dest, keep_line=keep_line)
    assert not dest.exists() and not sidecar(dest).exists()


@pytest.mark.parametrize(
    "keep_line,expected",
    [(None, BODY), (keep, b"keep\t1\nkeep\t3")],
    ids=["plain", "filtered"],
)
@pytest.mark.parametrize(
    "response",
    [LENGTH % len(BODY) + BODY, CHUNKED % len(BODY) + BODY + b"\r\n0\r\n\r\n"],
    ids=["length", "chunked"],
)
def test_complete_download_is_cached(
    tmp_path: Path,
    serve: Callable[[bytes], str],
    response: bytes,
    keep_line: Callable,
    expected: bytes,
) -> None:
    dest = tmp_path / "table.tsv"
    Cache(tmp_path).download(serve(response), dest, keep_line=keep_line)
    assert dest.read_bytes() == expected
    record = yaml.safe_load(sidecar(dest).read_text())
    assert record["bytes"] == len(expected)
    assert record["sha256"] == hashlib.sha256(expected).hexdigest()
