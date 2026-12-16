"""Gene-structure method: does a contig look like a bacterial genome?

Principle. Bacterial genomes are packed with genes: about 85-90% of the DNA
codes for protein, genes have no introns, and most genes start a little after
a Shine-Dalgarno motif (AGGAGG and variants) where the ribosome binds the mRNA.
Plant and animal DNA is mostly non-coding, genes are broken by introns, and
eukaryotic ribosomes find the start codon by scanning from the mRNA cap, so
there is no Shine-Dalgarno signal. A prokaryotic gene caller (Prodigal) run on
eukaryotic DNA therefore finds few, short, low-scoring genes, few with a
ribosome-binding motif.

The features come from the gene calls the marker scan already makes (its
contigs.tsv). Unlike the markers, they apply to every bacterial contig with a
few genes on it, not only to the ~1 in 250 kb of a genome that carries a marker.

Known edge cases (see the edge-case document): compact eukaryotic genomes
(yeast is ~70% coding with few introns); bacteria that rarely use
Shine-Dalgarno motifs (e.g. Bacteroidota, Cyanobacteria, CPR); short contigs
with one or two genes; organelle DNA (skipped when labelled).

Two parts:
- classify(): flag contigs with thresholds (method gene_structure), optionally
  together with the marker flags (mode "either": marker OR structure);
- feature_report(): feature distributions of host and contaminant contigs in
  test assemblies, and recall / false-positive rate over a threshold grid, used
  to choose the thresholds on a calibration set.
"""

from __future__ import annotations

import csv
import gzip
from collections import defaultdict
from pathlib import Path

from .evaluate import LENGTH_BINS, _length_bin

FEATURES = ("gc", "n_genes", "coding_density", "rbs_fraction", "mean_gene_score",
            "n_te_genes", "coding_density_no_te", "strong_rbs_fraction",
            "same_strand_fraction", "tight_fraction", "longest_strand_run", "kmer_uniqueness")

# Features scored for separation (higher = more bacterial expected), plus the
# derived coding_density_excess: coding density without transposons minus the
# median of the contig's own assembly, so a gene-dense or GC-rich genome is not
# judged on the human scale.
SCORED = ("coding_density", "coding_density_no_te", "coding_density_excess", "rbs_fraction",
          "strong_rbs_fraction", "same_strand_fraction", "tight_fraction",
          "longest_strand_run", "kmer_uniqueness", "mean_gene_score")


def auc(pos: list[float], neg: list[float]) -> float:
    """Probability that a random positive scores above a random negative (ties count
    half): 1 = perfect separation, 0.5 = none, below 0.5 = reversed."""
    import numpy as np

    if not pos or not neg:
        return float("nan")
    allv = np.concatenate([np.asarray(pos, float), np.asarray(neg, float)])
    order = allv.argsort(kind="mergesort")
    ranks = np.empty(len(allv))
    sv = allv[order]
    i = 0
    while i < len(sv):  # average ranks over ties
        j = i
        while j + 1 < len(sv) and sv[j + 1] == sv[i]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2 + 1
        i = j + 1
    r_pos = ranks[: len(pos)].sum()
    return (r_pos - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))


def _read(path: str | Path) -> list[dict]:
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def structure_flag(row: dict, min_genes: int, min_coding_density: float,
                   min_rbs_fraction: float) -> bool:
    if row["status"] != "scanned":
        return False
    return (int(row["n_genes"]) >= min_genes
            and float(row["coding_density"]) >= min_coding_density
            and float(row["rbs_fraction"]) >= min_rbs_fraction)


def classify(contigs_tsv: str | Path, outdir: str | Path, genome: str,
             min_genes: int = 3, min_coding_density: float = 0.7,
             min_rbs_fraction: float = 0.3, mode: str = "structure") -> None:
    """mode: "structure" (gene structure alone) or "either" (marker OR structure)."""
    if mode not in ("structure", "either"):
        raise ValueError(f"unknown mode {mode}")
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rows = _read(contigs_tsv)
    cols = ["contig", "length", "status", "n_genes", "coding_density", "rbs_fraction",
            "marker_flag", "structure_flag", "flagged"]
    n_flagged = flagged_bp = total_bp = 0
    with open(outdir / "contigs.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            m = r["flagged"] in ("1", "True", "true")
            s = structure_flag(r, min_genes, min_coding_density, min_rbs_fraction)
            f = s or (m and mode == "either")
            w.writerow([r["contig"], r["length"], r["status"], r["n_genes"], r["coding_density"],
                        r["rbs_fraction"], int(m), int(s), int(f)])
            total_bp += int(r["length"])
            if f:
                n_flagged += 1
                flagged_bp += int(r["length"])
    with open(outdir / "genome.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genome", "n_contigs", "n_flagged_contigs", "flagged_bp", "flagged_fraction_bp"])
        w.writerow([genome, len(rows), n_flagged, flagged_bp,
                    f"{flagged_bp / total_bp:.5f}" if total_bp else "NA"])


# Threshold grid for calibration.
GRID_MIN_GENES = (1, 2, 3, 5)
GRID_CODING = tuple(round(0.40 + 0.05 * i, 2) for i in range(11))   # 0.40 .. 0.90
GRID_RBS = tuple(round(0.1 * i, 1) for i in range(8))                # 0.0 .. 0.7
QUANTILES = (0.05, 0.25, 0.5, 0.75, 0.95)


def _quantile(sorted_vals: list[float], q: float) -> float:
    if not sorted_vals:
        return float("nan")
    i = min(len(sorted_vals) - 1, max(0, round(q * (len(sorted_vals) - 1))))
    return sorted_vals[i]


def feature_report(pairs: list[tuple[str, str | Path, str | Path]], outdir: str | Path) -> None:
    """pairs: (testset, truth.tsv, scan contigs.tsv). Writes features.tsv.gz,
    quantiles.tsv (per host, origin and length bin), grid.tsv, and, for the scored
    features: medians.tsv (per host and origin) and auc.tsv (per host, contigs with
    at least 3 genes: how well each feature separates bacterial from host contigs)."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    recs = []  # (host, origin, length, bin, row)
    full = []  # (host, origin, n_genes, {feature: value})
    with gzip.open(outdir / "features.tsv.gz", "wt", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["testset", "host", "contig", "origin", "length", "length_bin", "status", *FEATURES])
        for testset, truth, contigs in pairs:
            host = testset.split("__")[1] if "__" in testset else testset
            feats = {r["contig"]: r for r in _read(contigs)}
            cds = sorted(float(r.get("coding_density_no_te", r["coding_density"]))
                         for r in feats.values() if r["status"] == "scanned")
            median_cd = _quantile(cds, 0.5) if cds else 0.0
            for t in _read(truth):
                r = feats.get(t["contig"])
                if r is None or r["status"] != "scanned":
                    continue
                origin = "contaminant" if t["origin"] == "contaminant" else "host"
                length = int(t["length"])
                b = _length_bin(length)
                w.writerow([testset, host, t["contig"], origin, length, b, r["status"],
                            *(r.get(f, "") for f in FEATURES)])
                vals = {f: float(r[f]) for f in SCORED if r.get(f, "") != ""}
                if "coding_density_no_te" in vals:
                    vals["coding_density_excess"] = vals["coding_density_no_te"] - median_cd
                full.append((host, origin, int(r["n_genes"]), vals))
                recs.append((host, origin, length, b,
                             int(r["n_genes"]), float(r["coding_density"]), float(r["rbs_fraction"]),
                             float(r["mean_gene_score"])))

    # quantiles of the two main features per host x origin x length bin
    groups: dict[tuple, list] = defaultdict(list)
    for host, origin, length, b, ng, cd, rbs, sc in recs:
        groups[(host, origin, b)].append((cd, rbs, ng))
    with open(outdir / "quantiles.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        qn = [f"q{int(q * 100):02d}" for q in QUANTILES]
        w.writerow(["host", "origin", "length_bin", "n",
                    *[f"cd_{q}" for q in qn], *[f"rbs_{q}" for q in qn], "median_n_genes"])
        for key in sorted(groups):
            vals = groups[key]
            cds = sorted(v[0] for v in vals)
            rbs = sorted(v[1] for v in vals)
            ngs = sorted(v[2] for v in vals)
            w.writerow([*key, len(vals), *[f"{_quantile(cds, q):.2f}" for q in QUANTILES],
                        *[f"{_quantile(rbs, q):.2f}" for q in QUANTILES], _quantile(ngs, 0.5)])

    # medians and AUC of the scored features
    hosts_all = sorted({f[0] for f in full})
    present = [f for f in SCORED if any(f in v[3] for v in full)]
    with open(outdir / "medians.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["host", "origin", "n", *present])
        for h in hosts_all:
            for o in ("contaminant", "host"):
                sel = [v for hh, oo, ng_, v in full if hh == h and oo == o]
                w.writerow([h, o, len(sel), *[f"{_quantile(sorted(v[f] for v in sel), 0.5):.3f}"
                                              if sel else "NA" for f in present]])
    with open(outdir / "auc.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["host", "n_bacterial", "n_host", *present])
        for h in hosts_all:
            pos = [v for hh, oo, ng_, v in full if hh == h and oo == "contaminant" and ng_ >= 3]
            neg = [v for hh, oo, ng_, v in full if hh == h and oo == "host" and ng_ >= 3]
            w.writerow([h, len(pos), len(neg),
                        *[f"{auc([v[f] for v in pos], [v[f] for v in neg]):.3f}" for f in present]])

    # threshold grid: recall on contaminant contigs, false positives on host contigs;
    # worst host = highest host false-positive rate among host genomes
    import numpy as np  # only needed for the grid

    hosts = sorted({r[0] for r in recs})
    host_idx = np.array([hosts.index(r[0]) for r in recs], dtype=int)
    contam = np.array([r[1] == "contaminant" for r in recs], dtype=bool)
    length = np.array([r[2] for r in recs], dtype=float)
    bins = np.array([LENGTH_BINS.index(r[3]) for r in recs], dtype=int)
    ng = np.array([r[4] for r in recs], dtype=int)
    fcd = np.array([r[5] for r in recs], dtype=float)
    frb = np.array([r[6] for r in recs], dtype=float)
    host = ~contam
    n_c, c_bp = int(contam.sum()), float(length[contam].sum())
    n_bin = [int((contam & (bins == i)).sum()) for i in range(len(LENGTH_BINS))]
    n_host = np.bincount(host_idx[host], minlength=len(hosts))

    def rate(a, n, digits=4):
        return f"{a / n:.{digits}f}" if n else "NA"

    with open(outdir / "grid.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["min_genes", "min_coding_density", "min_rbs_fraction",
                    "recall", "recall_bp", *[f"recall_{b}" for b in LENGTH_BINS],
                    "fp", "fpr", "fp_bp", "worst_host", "worst_host_fpr"])
        for mg in GRID_MIN_GENES:
            for cd in GRID_CODING:
                for rb in GRID_RBS:
                    hit = (ng >= mg) & (fcd >= cd - 1e-9) & (frb >= rb - 1e-9)
                    tp = hit & contam
                    fp = hit & host
                    fp_host = np.bincount(host_idx[fp], minlength=len(hosts))
                    with np.errstate(divide="ignore", invalid="ignore"):
                        host_rate = np.where(n_host > 0, fp_host / np.maximum(n_host, 1), 0.0)
                    worst = int(host_rate.argmax()) if hosts else None
                    w.writerow([mg, cd, rb,
                                rate(int(tp.sum()), n_c), rate(float(length[tp].sum()), c_bp),
                                *[rate(int((tp & (bins == i)).sum()), n_bin[i]) for i in range(len(LENGTH_BINS))],
                                int(fp.sum()), rate(int(fp.sum()), int(host.sum()), 5),
                                int(length[fp].sum()),
                                hosts[worst] if worst is not None else "NA",
                                f"{host_rate[worst]:.5f}" if worst is not None else "NA"])
