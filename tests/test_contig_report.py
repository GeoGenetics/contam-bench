"""Contig report: free bacterial contig, integrant-like chimera, host contig."""

import csv
from pathlib import Path

from contam_filter.contig_report import classify, contig_report
from contam_filter.fasta import read_fasta
from contam_filter.marker_scan import load_hmms
from contam_filter.orf_gate import bench, format_marker_contigs

DATA = Path(__file__).parent / "data"


def test_classes(tmp_path):
    euk = dict(read_fasta(DATA / "toy_eukaryote.fa"))
    bact = next(iter(dict(read_fasta(DATA / "toy_bacterium.fa")).values()))
    fa = tmp_path / "mix.fa"
    recs = dict(euk)
    recs["free_bacterium"] = bact
    recs["integrant"] = euk["toy_euk_ctg01"] + bact + euk["toy_euk_ctg02"]
    fa.write_text("".join(f">{n}\n{s}\n" for n, s in recs.items()))
    rows = contig_report(fa, {"free_bacterium": ["TOY00001"], "integrant": ["TOY00002"],
                              "toy_euk_ctg04": []}, tmp_path / "r.tsv")
    cls = {r["contig"]: r["class"] for r in rows}
    assert cls == {"free_bacterium": "bacterial", "integrant": "possible_integrant",
                   "toy_euk_ctg04": "host_like"}
    out = list(csv.DictReader(open(tmp_path / "r.tsv"), delimiter="\t"))
    assert len(out) == 3 and all(r["assembly_median_gc"] for r in out)
    assert next(r for r in out if r["contig"] == "free_bacterium")["markers"] == "TOY00001"


def test_short_end_window_is_ignored():
    assert classify([0.9, 0.9, 0.2], [5000, 5000, 1000]) == "bacterial"
    assert classify([0.9, 0.9, 0.2], [5000, 5000, 5000]) == "possible_integrant"


def test_bench_reports_marker_contig_ids(tmp_path):
    assert format_marker_contigs({"b": {"T2", "T1"}, "a": {"T3"}, "c": set()}) == "a:T3;b:T1,T2"
    man = tmp_path / "m.tsv"
    man.write_text(f"genome\tfasta\tassembly_report\nbact\t{DATA / 'toy_bacterium.fa'}\t\n")
    bench(man, load_hmms(DATA / "toy_markers.hmm"), tmp_path / "b", methods=("orf",))
    row = next(csv.DictReader(open(tmp_path / "b" / "bench.tsv"), delimiter="\t"))
    assert row["marker_contigs"].startswith("toy_bacterium_chr:TOY")
