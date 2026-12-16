"""Gene-structure features, host fragmentation and the feature report (toy data)."""

import csv
import gzip
from pathlib import Path

from contam_filter.fasta import read_fasta
from contam_filter.gene_structure import classify, feature_report
from contam_filter.marker_scan import load_hmms, scan, write_outputs
from contam_filter.spikein import spike_in

DATA = Path(__file__).parent / "data"
HMMS = DATA / "toy_markers.hmm"
BACT = DATA / "toy_bacterium.fa"
EUK = DATA / "toy_eukaryote.fa"
REPORT = DATA / "toy_eukaryote_assembly_report.txt"


def _rows(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def test_fragment_host_keeps_sequence_and_organelles(tmp_path):
    fa, truth = tmp_path / "t.fa", tmp_path / "t.tsv"
    spike_in(EUK, [BACT], fa, truth, fraction=0.1, seed=1, median_len=2000,
             fragment_host=True, assembly_report=REPORT)
    orig = dict(read_fasta(EUK))
    out = dict(read_fasta(fa))
    assert out["toy_euk_mito"] == orig["toy_euk_mito"]           # organelle kept whole
    for name, seq in orig.items():
        if name == "toy_euk_mito":
            continue
        parts = sorted(k for k in out if k.startswith(name + "__p"))
        assert len(parts) > 1
        assert "".join(out[k] for k in parts) == seq             # pieces rebuild the contig
        assert all(len(out[k]) >= 1000 for k in parts)


def test_features_separate_bacterial_from_toy_host(tmp_path):
    fa, truth = tmp_path / "t.fa", tmp_path / "t.tsv"
    spike_in(EUK, [BACT], fa, truth, fraction=0.2, seed=2, median_len=3000,
             fragment_host=True, assembly_report=REPORT)
    contigs, hits = scan(fa, load_hmms(HMMS), assembly_report=REPORT)
    write_outputs(tmp_path / "scan", "t", contigs, hits, 1)
    rows = {r["contig"]: r for r in _rows(tmp_path / "scan" / "contigs.tsv")}
    origin = {r["contig"]: r["origin"] for r in _rows(truth)}
    bact = [float(rows[c]["coding_density"]) for c, o in origin.items()
            if o == "contaminant" and rows[c]["status"] == "scanned"]
    host = [float(rows[c]["coding_density"]) for c, o in origin.items()
            if o != "contaminant" and rows[c]["status"] == "scanned"]
    assert min(bact) > 0.6 and max(host) < 0.5

    classify(tmp_path / "scan" / "contigs.tsv", tmp_path / "gs", "t", mode="structure")
    gs = _rows(tmp_path / "gs" / "contigs.tsv")
    assert not any(r["flagged"] == "1" and origin[r["contig"]] != "contaminant" for r in gs)
    assert rows["toy_euk_mito"]["status"] == "organelle_skipped"
    assert next(r for r in gs if r["contig"] == "toy_euk_mito")["flagged"] == "0"

    classify(tmp_path / "scan" / "contigs.tsv", tmp_path / "comb", "t", mode="either")
    comb = {r["contig"]: r for r in _rows(tmp_path / "comb" / "contigs.tsv")}
    assert all(comb[c]["flagged"] == "1" for c, r in rows.items() if r["flagged"] == "1")

    feature_report([("exp__toy__f0.2__s2", truth, tmp_path / "scan" / "contigs.tsv")], tmp_path / "fr")
    grid = _rows(tmp_path / "fr" / "grid.tsv")
    assert len(grid) == 4 * 11 * 8
    best = next(r for r in grid if r["min_genes"] == "1" and r["min_coding_density"] == "0.6"
                and r["min_rbs_fraction"] == "0.0")
    assert float(best["recall"]) > 0.8 and best["fp"] == "0"
    assert {r["origin"] for r in _rows(tmp_path / "fr" / "quantiles.tsv")} == {"host", "contaminant"}
    with gzip.open(tmp_path / "fr" / "features.tsv.gz", "rt") as fh:
        assert fh.readline().startswith("testset\thost\tcontig")


def test_diagnose_groups_and_outputs(tmp_path):
    from contam_filter.diagnose import diagnose

    # toy HMMs carry trusted cutoffs only; Pfam is searched with gathering cutoffs
    text = HMMS.read_text().replace("\nTC ", "\nGA    50.00 50.00;\nTC ")
    pfam = tmp_path / "toy_pfam.hmm"
    pfam.write_text(text)

    fa, truth = tmp_path / "t.fa", tmp_path / "t.tsv"
    spike_in(EUK, [BACT], fa, truth, fraction=0.2, seed=2, median_len=3000,
             fragment_host=True, assembly_report=REPORT)
    contigs, hits = scan(fa, load_hmms(HMMS), assembly_report=REPORT)
    write_outputs(tmp_path / "scan", "t", contigs, hits, 1)
    # pretend the method also flagged two host contigs, to fill host_fp
    rows = _rows(tmp_path / "scan" / "contigs.tsv")
    host = [r for r in rows if not r["contig"].startswith("added_") and r["status"] == "scanned"]
    for r in host[:2]:
        r["flagged"] = "1"
    method = tmp_path / "method.tsv"
    with open(method, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    diagnose(fa, method, truth, pfam, tmp_path / "dg", n=5, seed=1)
    summ = {r["group"]: r for r in _rows(tmp_path / "dg" / "summary.tsv")}
    assert summ["host_fp"]["n_contigs"] == "2"
    assert summ["host_tn"]["n_contigs"] == "5"
    assert int(summ["contaminant_tp"]["n_contigs"]) >= 1
    doms = _rows(tmp_path / "dg" / "domains.tsv")
    assert doms and all(float(d["frac_contaminant_tp"]) >= 0 for d in doms)
    assert any(float(d["frac_contaminant_tp"]) > 0 for d in doms)  # toy markers sit on bacterial genes
