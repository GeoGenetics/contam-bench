"""Detection curve on toy data: longer contaminant contigs, more markers."""

import csv
from pathlib import Path

from contam_filter.detection import detection_curve
from contam_filter.marker_scan import load_hmms

DATA = Path(__file__).parent / "data"


def test_detection_curve(tmp_path):
    detection_curve(DATA / "toy_eukaryote.fa", [DATA / "toy_bacterium.fa"], load_hmms(DATA / "toy_markers.hmm"),
                    tmp_path, lengths=[400, 8000], fractions=[0.5], seeds=[1, 2], per_replicate=1,
                    host_report=DATA / "toy_eukaryote_assembly_report.txt")
    rows = list(csv.DictReader(open(tmp_path / "curve.tsv"), delimiter="\t"))
    assert len(rows) == 4
    assert all(r["host_markers"] == "0" for r in rows)
    short = [int(r["n_markers"]) for r in rows if r["median_len"] == "400"]
    long_ = [int(r["n_markers"]) for r in rows if r["median_len"] == "8000"]
    assert sum(long_) >= sum(short) and max(long_) >= 1   # toy markers are short genes
    summ = list(csv.DictReader(open(tmp_path / "summary.tsv"), delimiter="\t"))
    assert len(summ) == 2 and not list(tmp_path.glob("tmp*/*.fa"))


def test_length_profile():
    from contam_filter.detection import length_profile
    p = length_profile([10_000, 5_000, 3_000, 1_000, 500, 500], [1000, 5000])
    assert p["total_bp"] == 20_000 and p["n_contigs"] == 6
    assert p["n50"] == 10_000 and p["n90"] == 3_000   # 10k+5k+3k = 18k = 90% of 20k
    assert p["frac_ge_1000"] == 0.95 and p["frac_ge_5000"] == 0.75
