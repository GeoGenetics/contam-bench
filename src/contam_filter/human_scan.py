"""Human DNA screen.

Human DNA is the most common contaminant of non-human genome assemblies
(Breitwieser et al. 2019, doi:10.1101/gr.245373.118): it is present in nearly
every laboratory and sample, and it ends up mostly on small contigs, often
from high-copy repeats. Because the contaminant is a single known genome, a
database is not needed: contigs are aligned to the human T2T genome (CHM13),
which includes the repeat-rich regions missing from GRCh38.

Alignment uses minimap2 through its Python binding mappy. A contig is flagged
when at least `min_coverage` of its length is covered by alignments with at
least `min_identity`. Do not run this on primate genomes: they match human
because they are related, not because they are contaminated.
"""

from __future__ import annotations

import csv
import threading
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import mappy

from .fasta import read_fasta

HIT_COLUMNS = ["contig", "qstart", "qend", "target", "tstart", "tend", "identity", "primary"]


@dataclass
class ContigResult:
    contig: str
    length: int
    status: str  # scanned | too_long
    aligned_bp: int = 0
    identity: float = 0.0  # length-weighted identity of the counted alignments

    @property
    def coverage(self) -> float:
        return self.aligned_bp / self.length if self.length else 0.0


def build_index(reference: str | Path, out: str | Path, preset: str = "asm10", cpus: int = 3) -> None:
    """Write a minimap2 index (.mmi) of the reference, so it is built only once."""
    aligner = mappy.Aligner(str(reference), preset=preset, fn_idx_out=str(out), n_threads=cpus)
    if not aligner:
        raise RuntimeError(f"could not index {reference}")


def _merge(intervals: list[tuple[int, int]]) -> int:
    """Total length covered by a set of half-open intervals."""
    total, end = 0, -1
    start = None
    for s, e in sorted(intervals):
        if start is None or s > end:
            if start is not None:
                total += end - start
            start, end = s, e
        else:
            end = max(end, e)
    if start is not None:
        total += end - start
    return total


def scan(
    fasta: str | Path,
    reference: str | Path,
    preset: str = "asm10",
    min_identity: float = 0.95,
    max_contig_len: int = 0,
    cpus: int = 1,
) -> tuple[dict[str, ContigResult], list[dict]]:
    """Align every contig (or only contigs up to max_contig_len, if > 0) to the
    reference. Returns per-contig results and all alignments."""
    aligner = mappy.Aligner(str(reference), preset=preset)
    if not aligner:
        raise RuntimeError(f"could not load reference {reference}")
    local = threading.local()

    def align(rec):
        name, seq = rec
        if not hasattr(local, "buf"):
            local.buf = mappy.ThreadBuffer()
        return name, list(aligner.map(seq, buf=local.buf))

    contigs: dict[str, ContigResult] = {}
    hits: list[dict] = []
    todo = []
    for name, seq in read_fasta(fasta):
        res = ContigResult(contig=name, length=len(seq), status="scanned")
        contigs[name] = res
        if max_contig_len and len(seq) > max_contig_len:
            res.status = "too_long"
        else:
            todo.append((name, seq))

    with ThreadPoolExecutor(max_workers=max(1, cpus)) as pool:
        for name, alns in pool.map(align, todo):
            res = contigs[name]
            kept, matches, block = [], 0, 0
            for a in alns:
                ident = a.mlen / a.blen if a.blen else 0.0
                hits.append({"contig": name, "qstart": a.q_st, "qend": a.q_en, "target": a.ctg,
                             "tstart": a.r_st, "tend": a.r_en, "identity": round(ident, 4),
                             "primary": int(a.is_primary)})
                if ident >= min_identity:
                    kept.append((a.q_st, a.q_en))
                    matches += a.mlen
                    block += a.blen
            res.aligned_bp = _merge(kept)
            res.identity = matches / block if block else 0.0
    return contigs, hits


def write_outputs(prefix: str | Path, genome: str, contigs: dict[str, ContigResult], hits: list[dict],
                  min_coverage: float) -> None:
    prefix = Path(prefix)
    prefix.mkdir(parents=True, exist_ok=True)
    flagged = []
    with open(prefix / "contigs.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["contig", "length", "status", "aligned_bp", "coverage", "identity", "flagged"])
        for c in contigs.values():
            flag = c.status == "scanned" and c.coverage >= min_coverage
            if flag:
                flagged.append(c)
            w.writerow([c.contig, c.length, c.status, c.aligned_bp, f"{c.coverage:.3f}",
                        f"{c.identity:.4f}", int(flag)])
    with open(prefix / "hits.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=HIT_COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(hits, key=lambda h: (h["contig"], h["qstart"])))
    with open(prefix / "genome.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genome", "n_contigs", "n_scanned", "n_flagged_contigs", "flagged_bp"])
        w.writerow([genome, len(contigs), sum(c.status == "scanned" for c in contigs.values()),
                    len(flagged), sum(c.length for c in flagged)])
