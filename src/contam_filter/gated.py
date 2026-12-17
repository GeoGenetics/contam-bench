"""Gated family method: markers decide the genome, families pick the contigs.

Two parts with complementary strengths (benchmark, December 2026):

- strict core markers (11 bac120 markers that pass in no clean eukaryote
  protein: dnaA, dnaN, dnaG, holA, trmD, ruvA, ruvB, recR, nusA, nusG, tsaB)
  give a genome-level verdict with no false positives, but sit on only ~3% of
  bacterial contigs;
- bacteria-only Pfam families find ~49% of bacterial contigs, but rare false
  hits on host DNA add up over a clean genome (22 of 24 human chromosomes carry
  one).

So: a genome is called contaminated only when at least `gate_min_markers`
distinct strict markers pass in it (read from a marker scan's hits.tsv). In a
clean genome no contig is flagged. In a contaminated genome a contig is flagged
when the share of its genes carrying a bacteria-only family (from a family
scan's hits.tsv) is at least `min_density`, so a long host contig with a
stray hit among thousands of genes stays.
"""

from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path


def _read(path) -> list[dict]:
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _passing(row: dict) -> bool:
    return row.get("above_cutoff", "1") in ("1", "True", "true")


def strict_markers(table) -> set[str]:
    """Accessions with recommendation 'qc' (resources/markers/panel_qc_markers.tsv)."""
    return {r["marker_id"].split(".")[0] for r in _read(table) if r.get("recommendation") == "qc"}


def gated(genome: str, gate_hits, gate_markers: set[str], family_contigs, family_hits, outdir,
          gate_min_markers: int = 3, min_density: float = 0.05, min_family_genes: int = 1) -> dict:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    found = sorted({h["marker"].split(".")[0] for h in _read(gate_hits)
                    if _passing(h) and h["marker"].split(".")[0] in gate_markers})
    contaminated = len(found) >= gate_min_markers

    fam_genes: dict[str, set] = defaultdict(set)
    for h in _read(family_hits):
        if _passing(h):
            fam_genes[h["contig"]].add(h["gene"])

    n_flagged = flagged_bp = 0
    rows = _read(family_contigs)
    with open(outdir / "contigs.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["contig", "length", "status", "n_genes", "n_family_genes", "family_density", "flagged"])
        for r in rows:
            n = int(r["n_genes"] or 0)
            k = len(fam_genes.get(r["contig"], ()))
            dens = k / n if n else 0.0
            f = (contaminated and r["status"] == "scanned" and k >= min_family_genes
                 and dens >= min_density)
            if f:
                n_flagged += 1
                flagged_bp += int(r["length"])
            w.writerow([r["contig"], r["length"], r["status"], n, k, f"{dens:.4f}", int(f)])
    summary = {"genome": genome, "strict_markers": len(found), "markers": ",".join(found),
               "genome_flagged": int(contaminated), "n_flagged_contigs": n_flagged,
               "flagged_bp": flagged_bp}
    with open(outdir / "genome.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerow(summary)
    return summary
