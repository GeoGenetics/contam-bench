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
    """Yield (sequence id, sequence as bytes). Reads large blocks and removes line
    breaks with one C-level call per record, instead of a Python step per line
    (a human genome has ~40 million lines). The id is the header up to the first
    whitespace; all whitespace inside the sequence is dropped."""
    opener = gzip.open if str(path).endswith(".gz") else open
    buf = b""
    with opener(path, "rb") as fh:
        while True:
            chunk = fh.read(block)
            if chunk:
                buf += chunk
            # complete records: from a '>' at a line start up to the next one
            start = 0 if buf.startswith(b">") else buf.find(b"\n>") + 1
            if start == 0 and not buf.startswith(b">"):
                if not chunk:
                    return
                continue
            while True:
                nxt = buf.find(b"\n>", start + 1)
                if nxt < 0:
                    break
                yield _record(buf[start:nxt])
                start = nxt + 1
            buf = buf[start:]
            if not chunk:
                if buf.strip():
                    yield _record(buf)
                return


def _record(raw: bytes) -> tuple[str, bytes]:
    nl = raw.find(b"\n")
    header, body = (raw, b"") if nl < 0 else (raw[:nl], raw[nl + 1:])
    fields = header[1:].split()
    name = fields[0].decode() if fields else ""
    return name, body.translate(None, _WHITESPACE)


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
