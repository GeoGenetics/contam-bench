"""Real-data test: PhyloNorway assemblies with GENEX coordinates as reference.

GENEX (Oskolkov et al. 2025, GigaScience, doi:10.1093/gigascience/giaf108;
data doi:10.17044/scilifelab.28380476) aligned microbial pseudo-reads (GTDB
214) to the 1,323 PhyloNorway contig-level assemblies and reports covered
regions as BED (CONTIG START END LENGTH IDS; IDS = the assembly,
genome_<n>.fna.gz).

GENEX used the 20250127 PhyloNorway snapshot, one bgzipped FASTA of ~311
million contigs with made-up accessions AP_<number><8-digit contig>.1. The
<number> part identifies the assembly: in GENEX every number belongs to one
assembly (some assemblies use several), so all contigs of an assembly,
including clean ones, are found in the snapshot's index.

Truth per contig (>= min_len) from the fraction of its length GENEX covers:
>= contaminant_fraction -> "contaminant", 0 -> "eukaryote", otherwise
"ambiguous" (left out of the scores). GENEX marks microbial-LIKE sequence, so
it is a reference, not ground truth: plant genes of bacterial origin can be
covered, and bacteria missing from GTDB 214 can be missed.
"""

from __future__ import annotations

import csv
import gzip
import random
import re
import subprocess
from collections import defaultdict
from pathlib import Path

_PREFIX = re.compile(r"^AP_(\d+)\d{8}\.\d+$")


def prefix(contig: str) -> str | None:
    m = _PREFIX.match(contig)
    return m.group(1) if m else None


def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_bed(bed) -> tuple[dict[str, int], dict[str, str]]:
    """Covered bp per contig (overlapping regions merged) and prefix -> assembly.
    Regions of one contig must be consecutive in the file (as GENEX writes them)."""
    cov: dict[str, int] = {}
    genome_of: dict[str, str] = {}
    cur, intervals = None, []

    def close():
        if cur is None:
            return
        if cur in cov:
            raise ValueError(f"regions of {cur} are not consecutive in the BED file")
        intervals.sort()
        total, s0, e0 = 0, None, None
        for s, e in intervals:
            if s0 is None or s > e0:
                if s0 is not None:
                    total += e0 - s0
                s0, e0 = s, e
            else:
                e0 = max(e0, e)
        if s0 is not None:
            total += e0 - s0
        cov[cur] = total

    with _open(bed) as fh:
        for line in fh:
            if line.startswith("CONTIG") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            contig, start, end, genome = f[0], int(f[1]), int(f[2]), f[4]
            if contig != cur:
                close()
                cur, intervals = contig, []
            intervals.append((start, end))
            p = prefix(contig)
            if p is not None:
                old = genome_of.setdefault(p, genome)
                if old != genome:
                    raise ValueError(f"prefix {p} belongs to {old} and {genome}")
    close()
    return cov, genome_of


def label(covered: int, length: int, contaminant_fraction: float = 0.9) -> str:
    if covered <= 0:
        return "eukaryote"
    return "contaminant" if covered / length >= contaminant_fraction else "ambiguous"


INDEX_COLUMNS = ["genome", "n_contigs", "bp", "n_ge_min", "bp_ge_min", "n_contaminant", "contaminant_bp",
                 "n_ambiguous", "ambiguous_bp", "contaminant_fraction_bp", "first_contig"]


def index(bed, fai, out, min_len: int = 1000, contaminant_fraction: float = 0.9) -> dict:
    """One pass over the snapshot's .fai: per-assembly sizes and GENEX labels."""
    cov, genome_of = read_bed(bed)
    stats: dict[str, dict] = defaultdict(lambda: {k: 0 for k in INDEX_COLUMNS[1:-2]})
    first: dict[str, str] = {}
    unassigned = 0
    with _open(fai) as fh:
        for line in fh:
            name, length = line.split("\t", 2)[:2]
            length = int(length)
            g = genome_of.get(prefix(name) or "")
            if g is None:
                unassigned += 1
                continue
            s = stats[g]
            first.setdefault(g, name)
            s["n_contigs"] += 1
            s["bp"] += length
            if length < min_len:
                continue
            s["n_ge_min"] += 1
            s["bp_ge_min"] += length
            lab = label(cov.get(name, 0), length, contaminant_fraction)
            if lab == "contaminant":
                s["n_contaminant"] += 1
                s["contaminant_bp"] += length
            elif lab == "ambiguous":
                s["n_ambiguous"] += 1
                s["ambiguous_bp"] += length
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(INDEX_COLUMNS)
        for g in sorted(stats):
            s = stats[g]
            frac = s["contaminant_bp"] / s["bp_ge_min"] if s["bp_ge_min"] else 0.0
            w.writerow([g, *(s[k] for k in INDEX_COLUMNS[1:-2]), f"{frac:.4f}", first[g]])
    return {"assemblies": len(stats), "unassigned_contigs": unassigned}


BINS = ((0.0, 0.005), (0.005, 0.02), (0.02, 0.1), (0.1, 1.01))


def select(index_tsv, out, top: int = 3, per_bin: int = 5, seed: int = 1,
           experiment: str = "phylonorway") -> list[dict]:
    """The `top` most contaminated assemblies (by GENEX contaminant bp share of
    contigs >= min_len) plus `per_bin` random ones from each contamination bin."""
    with open(index_tsv) as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if int(r["n_ge_min"]) > 0]
    rows.sort(key=lambda r: -float(r["contaminant_fraction_bp"]))
    chosen = {r["genome"]: ("top", r) for r in rows[:top]}
    rng = random.Random(seed)
    for lo, hi in BINS:
        pool = [r for r in rows if lo <= float(r["contaminant_fraction_bp"]) < hi and r["genome"] not in chosen]
        for r in rng.sample(pool, min(per_bin, len(pool))):
            chosen[r["genome"]] = (f"{lo}-{min(hi, 1.0)}", r)
    out_rows = []
    for g, (why, r) in chosen.items():
        stem = g.split(".")[0]
        out_rows.append({"testset": f"{experiment}__{stem}", "genome": g, "chosen_as": why,
                         "first_contig": r["first_contig"], "n_ge_min": r["n_ge_min"],
                         "bp_ge_min": r["bp_ge_min"], "contaminant_fraction_bp": r["contaminant_fraction_bp"]})
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out_rows)
    return out_rows


def prepare(bed, fai, fasta, selection, outdir, min_len: int = 1000,
            contaminant_fraction: float = 0.9, samtools: str = "samtools") -> None:
    """FASTA (contigs >= min_len, via samtools faidx) and truth table for each
    selected assembly, named <outdir>/<testset>.fa and .truth.tsv."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    with open(selection) as fh:
        sel = {r["genome"]: r["testset"] for r in csv.DictReader(fh, delimiter="\t")}
    cov, genome_of = read_bed(bed)
    wanted = {p for p, g in genome_of.items() if g in sel}
    names: dict[str, list[tuple[str, int]]] = defaultdict(list)
    with _open(fai) as fh:
        for line in fh:
            name, length = line.split("\t", 2)[:2]
            p = prefix(name)
            if p in wanted and int(length) >= min_len:
                names[genome_of[p]].append((name, int(length)))
    for g, testset in sel.items():
        contigs = names.get(g, [])
        regions = outdir / f"{testset}.contigs.txt"
        regions.write_text("".join(f"{n}\n" for n, _ in contigs))
        with open(outdir / f"{testset}.fa", "w") as out:
            subprocess.run([samtools, "faidx", str(fasta), "-r", str(regions)], stdout=out, check=True)
        with open(outdir / f"{testset}.truth.tsv", "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["contig", "length", "origin", "source", "genex_fraction"])
            for n, length in contigs:
                c = cov.get(n, 0)
                w.writerow([n, length, label(c, length, contaminant_fraction), g, f"{c / length:.4f}"])
        regions.unlink()
