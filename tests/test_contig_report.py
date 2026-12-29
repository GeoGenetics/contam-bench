"""Contig report: free bacterial contig, integrant-like chimera, host contig."""

import csv
from pathlib import Path

from contam_filter.contig_report import classify, contig_report
from contam_filter.fasta import read_fasta
from contam_filter.marker_scan import load_hmms
from contam_filter.orf_gate import bench, format_marker_contigs

DATA = Path(__file__).parent / "data"


def test_classes(tmp_path):
    from contam_filter.orf_gate import orf_gate
    euk = dict(read_fasta(DATA / "toy_eukaryote.fa"))
    bact = next(iter(dict(read_fasta(DATA / "toy_bacterium.fa")).values()))
    hmms = load_hmms(DATA / "toy_markers.hmm")
    _, hits, _ = orf_gate(DATA / "toy_bacterium.fa", hmms)
    h = hits[0]
    gene = bact[h["start"] - 1:h["end"]]                 # one marker gene, ~1 kb
    fa = tmp_path / "mix.fa"
    recs = dict(euk)
    recs["free_bacterium"] = bact
    recs["integrant"] = euk["toy_euk_ctg01"] + bact + euk["toy_euk_ctg02"]
    recs["single_gene"] = euk["toy_euk_ctg04"][:27000] + gene + euk["toy_euk_ctg04"][27000:]
    fa.write_text("".join(f">{n}\n{s}\n" for n, s in recs.items()))
    want = {"free_bacterium": [], "integrant": [], "single_gene": [], "toy_euk_ctg05": []}
    rows = contig_report(fa, want, tmp_path / "r.tsv", hmms=hmms)
    cls = {r["contig"]: r["class"] for r in rows}
    assert cls == {"free_bacterium": "bacterial", "integrant": "possible_integrant",
                   "single_gene": "host_context", "toy_euk_ctg05": "host_like"}
    out = {r["contig"]: r for r in csv.DictReader(open(tmp_path / "r.tsv"), delimiter="\t")}
    assert out["integrant"]["marker_positions"] and int(out["integrant"]["marker_block_kb"]) >= 15
    assert all(r["assembly_median_gc"] for r in out.values())
    # without marker positions a mixed contig is not called an integrant
    plain = {r["contig"]: r["class"] for r in contig_report(fa, want, tmp_path / "p.tsv")}
    assert plain["integrant"] == "unclear" and plain["free_bacterium"] == "bacterial"


def test_classify_rules():
    d, s = 0.9, 0.1
    assert classify([d, d, s], [5000, 5000, 1000])[0] == "bacterial"            # short end ignored
    assert classify([s, s, d, d, d, s, s], [5000] * 7, marker_windows=[3]) == ("possible_integrant", 3)
    assert classify([s, s, s, d, s, s, s], [5000] * 7, marker_windows=[3]) == ("host_context", 1)
    assert classify([s, s, s, s], [5000] * 4)[0] == "host_like"
    # a bacterial chromosome with a few sparse stretches (rRNA, prophage) stays bacterial
    win = [d] * 18 + [s, s]
    assert classify(win, [5000] * 20, marker_windows=[5])[0] == "bacterial"
    # ... also below 80% dense, when its sparse windows share the bacterial GC, far from the host's
    win = [d] * 7 + [s] * 3
    gc = [0.62] * 10
    assert classify(win, [5000] * 10, marker_windows=[2], win_gc=gc, host_gc=0.40)[0] == "bacterial"
    # an integrant: bacterial-GC dense block, host-GC sparse flanks
    gc = [0.40] * 3 + [0.62] * 4 + [0.40] * 3
    win = [s] * 3 + [d] * 4 + [s] * 3
    assert classify(win, [5000] * 10, marker_windows=[4], win_gc=gc, host_gc=0.40)[0] == "possible_integrant"


def test_bench_reports_marker_contig_ids(tmp_path):
    assert format_marker_contigs({"b": {"T2", "T1"}, "a": {"T3"}, "c": set()}) == "a:T3;b:T1,T2"
    man = tmp_path / "m.tsv"
    man.write_text(f"genome\tfasta\tassembly_report\nbact\t{DATA / 'toy_bacterium.fa'}\t\n")
    bench(man, load_hmms(DATA / "toy_markers.hmm"), tmp_path / "b", methods=("orf",))
    row = next(csv.DictReader(open(tmp_path / "b" / "bench.tsv"), delimiter="\t"))
    assert row["marker_contigs"].startswith("toy_bacterium_chr:TOY")
