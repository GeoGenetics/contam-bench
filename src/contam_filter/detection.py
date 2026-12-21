"""Detection curve of the ORF gate: how short may contaminant contigs be?

The gate finds a strict core marker when most of the marker gene (0.55-1.8 kb)
lies in one contig, so its sensitivity falls with contig length. This module
spikes bacterial fragments of a chosen median length into a clean host
assembly, at several contamination levels and random seeds, runs the gate, and
records what it finds on the added contigs. The result gives L, the contig
length at which the gate reliably detects a given contamination level, for a
catalogue filter on the fraction of bases in contigs >= L.
"""

from __future__ import annotations

import csv
import random
import tempfile
from pathlib import Path

from .orf_gate import orf_gate
from .spikein import spike_in

CURVE_COLUMNS = ["median_len", "fraction", "seed", "bacteria", "added_bp", "added_contigs",
                 "n_markers", "markers", "n_marker_contigs", "host_markers", "gate_open"]
SUMMARY_COLUMNS = ["median_len", "fraction", "n_runs", "gate_open_rate", "mean_markers",
                   "min_markers", "max_markers"]


def detection_curve(host_fasta: str | Path, bacteria: list[str | Path], hmms: list,
                    outdir: str | Path, lengths: list[int], fractions: list[float],
                    seeds: list[int], per_replicate: int = 5, sigma: float = 0.5,
                    min_len: int = 300, min_contig_len: int = 300,
                    host_report: str | Path | None = None, cpus: int = 1) -> None:
    """For every seed, `per_replicate` bacteria are drawn from `bacteria`; for every
    median contig length and contamination fraction, their fragments are added to
    the host and the gate is run. curve.tsv has one row per run (written as it
    goes); summary.tsv per length and fraction. host_markers counts markers on
    host contigs (should be 0 for a clean host)."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rows = []
    with open(outdir / "curve.tsv", "w", newline="") as fh, \
            tempfile.TemporaryDirectory(dir=outdir) as tmp:
        w = csv.DictWriter(fh, fieldnames=CURVE_COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for seed in seeds:
            pick = random.Random(f"bacteria:{seed}").sample(list(bacteria),
                                                             min(per_replicate, len(bacteria)))
            for L in lengths:
                for f in fractions:
                    fa, truth = Path(tmp) / "spiked.fa", Path(tmp) / "truth.tsv"
                    spike_in(host_fasta, pick, fa, truth, fraction=f, seed=seed,
                             median_len=L, sigma=sigma, min_len=min_len)
                    added = {}
                    with open(truth) as th:
                        for r in csv.DictReader(th, delimiter="\t"):
                            if r["origin"] == "contaminant":
                                added[r["contig"]] = int(r["length"])
                    per_contig, _, _ = orf_gate(fa, hmms, host_report, min_contig_len, cpus=cpus)
                    on_added = {c: m for c, m in per_contig.items() if c in added and m}
                    on_host = {c: m for c, m in per_contig.items() if c not in added and m}
                    distinct = set().union(*on_added.values()) if on_added else set()
                    host_m = set().union(*on_host.values()) if on_host else set()
                    row = {"median_len": L, "fraction": f, "seed": seed,
                           "bacteria": ",".join(Path(p).parent.name or Path(p).name for p in pick),
                           "added_bp": sum(added.values()), "added_contigs": len(added),
                           "n_markers": len(distinct), "markers": ",".join(sorted(distinct)),
                           "n_marker_contigs": len(on_added), "host_markers": len(host_m),
                           "gate_open": int(bool(distinct | host_m))}
                    w.writerow(row)
                    fh.flush()
                    rows.append(row)
                    fa.unlink(missing_ok=True)
    with open(outdir / "summary.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=SUMMARY_COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for L in lengths:
            for f in fractions:
                rs = [r for r in rows if r["median_len"] == L and r["fraction"] == f]
                if not rs:
                    continue
                m = [r["n_markers"] for r in rs]
                w.writerow({"median_len": L, "fraction": f, "n_runs": len(rs),
                            "gate_open_rate": round(sum(r["gate_open"] for r in rs) / len(rs), 2),
                            "mean_markers": round(sum(m) / len(m), 1),
                            "min_markers": min(m), "max_markers": max(m)})


def length_profile(lengths: list[int], cutoffs: list[int]) -> dict:
    """Total bp, contig count, N50, N90 and the fraction of bases in contigs >= each
    cutoff (column frac_ge_<cutoff>), from contig lengths."""
    ls = sorted(lengths, reverse=True)
    total = sum(ls)
    out = {"total_bp": total, "n_contigs": len(ls)}
    for q in (50, 90):
        acc, nx = 0, 0
        for x in ls:
            acc += x
            if acc >= total * q / 100:
                nx = x
                break
        out[f"n{q}"] = nx
    for c in cutoffs:
        out[f"frac_ge_{c}"] = round(sum(x for x in ls if x >= c) / total, 4) if total else 0.0
    return out


def length_profiles(manifest: str | Path, out: str | Path, cutoffs: list[int]) -> None:
    """length_profile for every assembly of a gate manifest (genome, fasta)."""
    from .fasta import read_fasta_bytes
    from .orf_gate import read_manifest
    cols = ["genome", "total_bp", "n_contigs", "n50", "n90"] + [f"frac_ge_{c}" for c in cutoffs]
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in read_manifest(manifest):
            lens = [len(s) for _, s in read_fasta_bytes(r["fasta"])]
            w.writerow({"genome": r["genome"], **length_profile(lens, cutoffs)})
            fh.flush()
