"""Minimal FASTA reading and writing (plain or gzipped)."""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import Iterable, Iterator, TextIO


def _open(path: str | Path, mode: str = "rt") -> TextIO:
    path = str(path)
    if path.endswith(".gz"):
        return gzip.open(path, mode)
    return open(path, mode)


_WHITESPACE = b" \t\r\n\v\f"
BLOCK = 1 << 26  # 64 MiB read at a time


def read_fasta_bytes(path: str | Path, block: int = BLOCK) -> Iterator[tuple[str, bytes]]:
    """Yield (sequence id, sequence as bytes). Reads large blocks; each record's
    pieces are kept in a list and joined once, and line breaks are removed with
    one C-level call per record, instead of a Python step per line (a human
    genome has ~40 million lines) or a buffer that is copied as it grows. The id
    is the header up to the first whitespace; whitespace inside the sequence is
    dropped."""
    opener = gzip.open if str(path).endswith(".gz") else open
    header: bytes | None = None   # current record's header line (without '>')
    pieces: list[bytes] = []      # its sequence so far, line breaks included
    tail = b""                    # end of the previous block if it may hold a cut header
    with opener(path, "rb") as fh:
        while True:
            chunk = fh.read(block)
            data = tail + chunk if tail else chunk
            tail = b""
            if not data:
                break
            pos = 0
            if header is None and pieces == []:
                # file start: skip anything before the first '>'
                first = data.find(b">")
                if first < 0:
                    continue
                pos = first
            while True:
                if data.startswith(b">", pos) and (pos == 0 or data[pos - 1:pos] == b"\n"):
                    nl = data.find(b"\n", pos)
                    if nl < 0:              # header cut by the block end
                        if not chunk:
                            if header is not None:
                                yield _finish(header, pieces)
                            yield _finish(data[pos + 1:], [])
                            header = None
                            pieces = []
                            break
                        tail = data[pos:]
                        break
                    if header is not None:
                        yield _finish(header, pieces)
                    header, pieces = data[pos + 1:nl], []
                    pos = nl + 1
                    continue
                nxt = data.find(b"\n>", pos)
                if nxt < 0:
                    if chunk and data.endswith(b"\n") is False and data.rfind(b"\n") < len(data) - 1:
                        # keep the last partial line so a '>' at its start is not missed
                        cut = data.rfind(b"\n") + 1
                        if cut > pos:
                            pieces.append(data[pos:cut])
                        tail = data[max(cut, pos):]
                    else:
                        pieces.append(data[pos:])
                    break
                pieces.append(data[pos:nxt + 1])
                pos = nxt + 1
            if not chunk:
                break
    if header is not None:
        yield _finish(header, pieces)


def _finish(header: bytes, pieces: list[bytes]) -> tuple[str, bytes]:
    fields = header.split()
    name = fields[0].decode() if fields else ""
    return name, b"".join(pieces).translate(None, _WHITESPACE)


def read_fasta(path: str | Path) -> Iterator[tuple[str, str]]:
    """Yield (sequence id, sequence) pairs. The id is the header up to the first whitespace."""
    for name, seq in read_fasta_bytes(path):
        yield name, seq.decode("ascii", errors="replace")


def write_fasta(records: Iterable[tuple[str, str]], path: str | Path, width: int = 80) -> None:
    with _open(path, "wt") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i : i + width] + "\n")
