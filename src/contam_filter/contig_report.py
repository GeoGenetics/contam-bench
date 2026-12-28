"""Per-contig report for reviewing gate hits: free contaminant or possible integrant?

For chosen contigs of one assembly (by default those where the gate finds
strict markers) it reports length, GC, the assembly's median GC, coding
density along the contig in windows, and a class:

- bacterial: every full window is gene-dense (>= DENSE), as a free bacterial
  genome is: the contig is contamination and can be removed;
- possible_integrant: the marker sits in a block of at least MIN_BLOCK
  consecutive gene-dense windows, and the same contig also has sparse,
  host-like windows (< SPARSE): bacterial DNA inside a host contig, as where an
  endosymbiont genome (e.g. Wolbachia in Drosophila ananassae) is inserted in a
  chromosome: flag for review rather than remove;
- host_context: the marker sits in a short gene-dense stretch (fewer than
  MIN_BLOCK windows) inside a mostly host-like contig: a single gene in host
  sequence (a chance hit, or one transferred gene), not a contaminant contig;
- host_like: sparse overall, with no marker position known;
- unclear: anything else.

The marker's position is needed for possible_integrant and host_context: it
comes from the gate's hits (hmms given) or is looked up on the reported contigs.
Without it, a contig with both dense and sparse windows is "unclear". For
contigs longer than MAX_WINDOWS windows only the windows around the markers are
written (as "start_kb:density ...") to keep fields small.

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
MIN_BLOCK = 3          # windows: >= 15 kb of bacteria-like sequence around a marker
MAX_WINDOWS = 200      # longer contigs: write only the windows near the markers
NEAR = 10              # windows on each side of a marker written for long contigs
REPORT_COLUMNS = ["contig", "length", "gc", "assembly_median_gc", "gc_difference",
                  "coding_density", "n_genes", "min_window", "n_sparse_windows",
                  "markers", "class", "marker_positions", "marker_block_kb", "windows"]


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
             dense: float = DENSE, sparse: float = SPARSE,
             marker_windows: list[int] | None = None, min_block: int = MIN_BLOCK) -> tuple[str, int]:
    """Class of a contig and the length (in windows) of the longest gene-dense
    block that contains a marker (0 if no marker position is known)."""
    full_idx = [i for i, n in enumerate(lengths) if n >= window // 2] or list(range(len(windows)))
    full = [windows[i] for i in full_idx]
    if not full:
        return "unclear", 0
    block = 0
    for m in marker_windows or []:
        if not 0 <= m < len(windows) or windows[m] < dense:
            continue
        a = b = m
        while a > 0 and windows[a - 1] >= dense:
            a -= 1
        while b < len(windows) - 1 and windows[b + 1] >= dense:
            b += 1
        block = max(block, b - a + 1)
    if all(d >= dense for d in full):
        return "bacterial", block
    has_sparse = any(d < sparse for d in full)
    if marker_windows:
        if block >= min_block and has_sparse:
            return "possible_integrant", block
        if block < min_block and sum(full) / len(full) < dense:
            return "host_context", block
        return "unclear", block
    # no marker position: host-like only if no block of dense windows could hold bacteria
    longest = run = 0
    for d in windows:
        run = run + 1 if d >= dense else 0
        longest = max(longest, run)
    if sum(full) / len(full) < sparse and longest < min_block:
        return "host_like", block
    return "unclear", block


def _marker_positions(seqs: dict[str, str], hmms: list) -> dict[str, list[tuple[str, int, int]]]:
    """(marker, start, end) on each contig, from long ORFs searched with the HMMs."""
    import pyhmmer
    from .marker_scan import ALPHABET, _marker_id
    from .orf_gate import MAX_ORF_AA, long_orfs
    batch, meta = [], {}
    for name, seq in seqs.items():
        for i, (strand, a, b, prot) in enumerate(long_orfs(seq), 1):
            if len(prot) > MAX_ORF_AA:
                continue
            oid = f"{name}|{i}"
            meta[oid] = (name, a, b)
            batch.append(pyhmmer.easel.TextSequence(name=oid.encode(), sequence=prot).digitize(ALPHABET))
    out: dict[str, list[tuple[str, int, int]]] = {n: [] for n in seqs}
    if not batch:
        return out
    for top in pyhmmer.hmmer.hmmsearch(hmms, batch, cpus=1, bit_cutoffs="trusted"):
        for hit in top:
            if hit.included:
                oid = hit.name if isinstance(hit.name, str) else hit.name.decode()
                n, a, b = meta[oid]
                out[n].append((_marker_id(top.query), a, b))
    return out


def contig_report(fasta: str | Path, contigs: dict[str, list[str]], out: str | Path,
                  window: int = WINDOW, min_contig_len: int = 1000,
                  hmms: list | None = None) -> list[dict]:
    """contigs: contig name -> its markers (may be empty lists). With hmms, the
    markers' positions on the reported contigs are looked up, which the
    possible_integrant and host_context classes need."""
    finder = pyrodigal.GeneFinder(meta=True)
    gcs: list[tuple[float, int]] = []
    seqs: dict[str, str] = {}
    for name, seq in read_fasta(fasta):
        s = seq.upper()
        acgt = sum(s.count(b) for b in "ACGT")
        gc = (s.count("G") + s.count("C")) / acgt if acgt else 0.0
        if len(seq) >= min_contig_len:
            gcs.append((gc, len(seq)))
        if name in contigs:
            seqs[name] = seq
    positions = _marker_positions(seqs, hmms) if hmms else {}
    rows = []
    for name, seq in seqs.items():
        s = seq.upper()
        acgt = sum(s.count(b) for b in "ACGT")
        gc = (s.count("G") + s.count("C")) / acgt if acgt else 0.0
        genes = finder.find_genes(seq.encode())
        cov = bytearray(len(seq))
        for g in genes:
            cov[g.begin - 1:g.end] = b"\x01" * (g.end - g.begin + 1)
        spans = [(i, min(i + window, len(seq))) for i in range(0, len(seq), window)]
        wins = [sum(cov[a:b]) / (b - a) for a, b in spans]
        lens = [b - a for a, b in spans]
        full = [d for d, n in zip(wins, lens) if n >= window // 2] or wins
        pos = positions.get(name, [])
        mwin = sorted({((a + b) // 2 - 1) // window for _, a, b in pos}) if pos else None
        cls, block = classify(wins, lens, window, marker_windows=mwin)
        if len(wins) <= MAX_WINDOWS:
            wtxt = " ".join(f"{d:.2f}" for d in wins)
        else:
            keep = sorted({j for m in (mwin or []) for j in range(max(0, m - NEAR), min(len(wins), m + NEAR + 1))})
            wtxt = " ".join(f"{j * window // 1000}:{wins[j]:.2f}" for j in keep)
        rows.append({"contig": name, "length": len(seq), "gc": round(gc, 3),
                     "coding_density": round(sum(cov) / len(seq), 3) if seq else 0.0,
                     "n_genes": len(genes), "min_window": round(min(full), 2) if full else "",
                     "n_sparse_windows": sum(d < SPARSE for d in full),
                     "markers": ",".join(sorted(contigs[name])) or ",".join(sorted({m for m, _, _ in pos})),
                     "class": cls,
                     "marker_positions": ",".join(f"{m}@{a}-{b}" for m, a, b in sorted(pos, key=lambda x: x[1])),
                     "marker_block_kb": block * window // 1000 if mwin else "",
                     "windows": wtxt})
    median = _weighted_median(gcs)
    for r in rows:
        r["assembly_median_gc"] = round(median, 3)
        r["gc_difference"] = round(r["gc"] - median, 3)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=REPORT_COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(rows, key=lambda r: r["contig"]))
    return rows
