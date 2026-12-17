"""Compare a method's per-contig flags with the truth table of a test assembly."""

from __future__ import annotations

import csv
from pathlib import Path


# Contaminant contigs are binned by length: marker genes need room for a whole gene.
LENGTH_BINS = ("lt3kb", "3to10kb", "ge10kb")


def _length_bin(length: int) -> str:
    return "lt3kb" if length < 3000 else "3to10kb" if length < 10000 else "ge10kb"


def _read(path: str | Path) -> list[dict]:
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def evaluate(truth_tsv: str | Path, contigs_tsv: str | Path, testset: str, method: str) -> dict:
    """Count-based and length-based (bp) confusion metrics.

    Contigs a method did not report are treated as not flagged. Contigs whose
    origin is "ambiguous" (real data: partly microbial-like by GENEX) are left
    out of every count and reported as n_ambiguous.
    """
    flags = {r["contig"]: r["flagged"] in ("1", "True", "true") for r in _read(contigs_tsv)}
    m = {k: 0 for k in ("tp", "fp", "fn", "tn", "tp_bp", "fp_bp", "fn_bp", "tn_bp")}
    by_len = {b: [0, 0] for b in LENGTH_BINS}  # bin -> [found, total] for contaminant contigs
    n_ambiguous = 0
    for r in _read(truth_tsv):
        if r["origin"] == "ambiguous":
            n_ambiguous += 1
            continue
        bad = r["origin"] == "contaminant"
        flagged = flags.get(r["contig"], False)
        key = ("tp" if flagged else "fn") if bad else ("fp" if flagged else "tn")
        m[key] += 1
        m[key + "_bp"] += int(r["length"])
        if bad:
            b = _length_bin(int(r["length"]))
            by_len[b][1] += 1
            by_len[b][0] += int(flagged)

    def ratio(a: int, b: int) -> float | str:
        return round(a / b, 4) if b else "NA"

    return {
        "testset": testset,
        "method": method,
        **m,
        "precision": ratio(m["tp"], m["tp"] + m["fp"]),
        "recall": ratio(m["tp"], m["tp"] + m["fn"]),
        "precision_bp": ratio(m["tp_bp"], m["tp_bp"] + m["fp_bp"]),
        "recall_bp": ratio(m["tp_bp"], m["tp_bp"] + m["fn_bp"]),
        **{f"recall_{b}": ratio(*by_len[b]) for b in LENGTH_BINS},
        **{f"n_{b}": by_len[b][1] for b in LENGTH_BINS},
        "n_ambiguous": n_ambiguous,
    }


def write_row(row: dict, path: str | Path) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(row), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerow(row)
