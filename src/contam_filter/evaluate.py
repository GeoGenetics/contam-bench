"""Compare a method's per-contig flags with the truth table of a test assembly."""

from __future__ import annotations

import csv
from pathlib import Path


def _read(path: str | Path) -> list[dict]:
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def evaluate(truth_tsv: str | Path, contigs_tsv: str | Path, testset: str, method: str) -> dict:
    """Count-based and length-based (bp) confusion metrics.

    Contigs a method did not report are treated as not flagged.
    """
    flags = {r["contig"]: r["flagged"] in ("1", "True", "true") for r in _read(contigs_tsv)}
    m = {k: 0 for k in ("tp", "fp", "fn", "tn", "tp_bp", "fp_bp", "fn_bp", "tn_bp")}
    for r in _read(truth_tsv):
        bad = r["origin"] == "contaminant"
        flagged = flags.get(r["contig"], False)
        key = ("tp" if flagged else "fn") if bad else ("fp" if flagged else "tn")
        m[key] += 1
        m[key + "_bp"] += int(r["length"])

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
    }


def write_row(row: dict, path: str | Path) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(row), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerow(row)
