"""Per-contig report for reviewing gate hits: free contaminant or possible integrant?

For chosen contigs of one assembly (by default those where the gate finds
strict markers) it reports length, GC, the assembly's median GC, coding
density along the contig in windows, and a class:

- bacterial: every full window is gene-dense (>= DENSE), as a free bacterial
  genome is: the contig is contamination and can be removed;
- possible_integrant: gene-dense bacterial windows next to sparse, host-like
  windows (< SPARSE) on the same contig, as where an endosymbiont genome
  (e.g. Wolbachia in Drosophila ananassae) sits inside a host chromosome: flag
  for review rather than remove;
- host_like: sparse overall (a marker hit inside host DNA; check it);
- unclear: anything else.

Windows shorter than half the window size (contig ends) are left out of the
class, since a short stretch at an end says little. The assembly's median GC is
length-weighted over contigs >= min_contig_len, i.e. mostly the host.
"""

from __future__ import annotations

import csv
from pathlib import Path

import pyrodigal

from .fasta import read_fasta

WINDOW = 5000
DENSE = 0.7
SPARSE = 0.5
REPORT_COLUMNS = ["contig", "length", "gc", "assembly_median_gc", "gc_difference",
                  "coding_density", "n_genes", "min_window", "n_sparse_windows",
                  "markers", "class", "windows"]


def _weighted_median(values: list[tuple[float, int]]) -> float:
    vals = sorted(values)
    total = sum(w for _, w in vals)
    acc = 0
    for v, w in vals:
        acc += w
        if acc >= total / 2:
            return v
    return 0.0


def classify(windows: list[float], lengths: list[int], window: int = WINDOW,
             dense: float = DENSE, sparse: float = SPARSE) -> str:
    full = [d for d, n in zip(windows, lengths) if n >= window // 2] or windows
    if not full:
        return "unclear"
    if all(d >= dense for d in full):
        return "bacterial"
    if any(d >= dense for d in full) and any(d < sparse for d in full):
        return "possible_integrant"
    if sum(full) / len(full) < sparse:
        return "host_like"
    return "unclear"


def contig_report(fasta: str | Path, contigs: dict[str, list[str]], out: str | Path,
                  window: int = WINDOW, min_contig_len: int = 1000) -> list[dict]:
    """contigs: contig name -> its markers (may be empty lists)."""
    finder = pyrodigal.GeneFinder(meta=True)
    gcs: list[tuple[float, int]] = []
    rows = []
    for name, seq in read_fasta(fasta):
        s = seq.upper()
        acgt = sum(s.count(b) for b in "ACGT")
        gc = (s.count("G") + s.count("C")) / acgt if acgt else 0.0
        if len(seq) >= min_contig_len:
            gcs.append((gc, len(seq)))
        if name not in contigs:
            continue
        genes = finder.find_genes(seq.encode())
        cov = bytearray(len(seq))
        for g in genes:
            cov[g.begin - 1:g.end] = b"\x01" * (g.end - g.begin + 1)
        spans = [(i, min(i + window, len(seq))) for i in range(0, len(seq), window)]
        wins = [sum(cov[a:b]) / (b - a) for a, b in spans]
        lens = [b - a for a, b in spans]
        full = [d for d, n in zip(wins, lens) if n >= window // 2] or wins
        rows.append({"contig": name, "length": len(seq), "gc": round(gc, 3),
                     "coding_density": round(sum(cov) / len(seq), 3) if seq else 0.0,
                     "n_genes": len(genes), "min_window": round(min(full), 2) if full else "",
                     "n_sparse_windows": sum(d < SPARSE for d in full),
                     "markers": ",".join(sorted(contigs[name])),
                     "class": classify(wins, lens, window),
                     "windows": " ".join(f"{d:.2f}" for d in wins)})
    median = _weighted_median(gcs)
    for r in rows:
        r["assembly_median_gc"] = round(median, 3)
        r["gc_difference"] = round(r["gc"] - median, 3)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=REPORT_COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(rows, key=lambda r: r["contig"]))
    return rows
