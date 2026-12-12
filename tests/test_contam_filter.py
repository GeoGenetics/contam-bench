"""Unit tests on the synthetic toy data in tests/data (see make_toy_data.py)."""

import csv
from pathlib import Path

import pytest

from contam_filter.evaluate import evaluate
from contam_filter.fasta import read_fasta
from contam_filter.hmms import marker_accessions, select_hmms
from contam_filter.marker_scan import load_hmms, scan, summarise
from contam_filter.organelles import organelle_ids
from contam_filter.spikein import spike_in

DATA = Path(__file__).parent / "data"
HMMS = DATA / "toy_markers.hmm"
TABLE = DATA / "toy_markers_table.tsv"
BACT = DATA / "toy_bacterium.fa"
EUK = DATA / "toy_eukaryote.fa"
REPORT = DATA / "toy_eukaryote_assembly_report.txt"


def test_organelle_ids_from_report():
    assert organelle_ids(REPORT) == {"toy_euk_mito"}
    assert organelle_ids(None) == set()


def test_marker_table_selection():
    assert marker_accessions(TABLE, {"keep"}) == {"TOY00001", "TOY00002", "TOY00003", "TOY00004"}


def test_bacterium_has_all_markers():
    contigs, hits = scan(BACT, load_hmms(HMMS))
    assert {h["marker"] for h in hits} == {f"TOY{i:05d}" for i in range(1, 6)}
    assert summarise("bact", contigs, min_markers=3)["genome_flagged"]


def test_keep_markers_only():
    hmms = load_hmms(HMMS, marker_accessions(TABLE, {"keep"}))
    _, hits = scan(BACT, hmms)
    assert "TOY00005" not in {h["marker"] for h in hits}


def test_organelle_marker_is_ignored_with_report():
    hmms = load_hmms(HMMS)
    contigs, _ = scan(EUK, hmms)
    assert contigs["toy_euk_mito"].flagged  # the mito contig does carry a marker...
    contigs, hits = scan(EUK, hmms, assembly_report=REPORT)
    assert contigs["toy_euk_mito"].status == "organelle_skipped"  # ...but is skipped when labelled
    assert not hits and not summarise("euk", contigs, 1)["genome_flagged"]


def test_spikein_and_evaluate(tmp_path):
    fa, truth = tmp_path / "t.fa", tmp_path / "t.tsv"
    spike_in(EUK, [BACT], fa, truth, fraction=0.10, seed=3)
    rows = list(csv.DictReader(open(truth), delimiter="\t"))
    euk_len = sum(int(r["length"]) for r in rows if r["origin"] == "eukaryote")
    added = sum(int(r["length"]) for r in rows if r["origin"] == "contaminant")
    assert added >= 0.10 * euk_len
    assert {n for n, _ in read_fasta(fa)} == {r["contig"] for r in rows}

    contigs, _ = scan(fa, load_hmms(HMMS), assembly_report=REPORT)
    out = tmp_path / "contigs.tsv"
    with open(out, "w") as fh:
        fh.write("contig\tflagged\n")
        for c in contigs.values():
            fh.write(f"{c.contig}\t{int(c.flagged)}\n")
    m = evaluate(truth, out, "t", "marker_scan")
    assert m["fp"] == 0  # nothing eukaryotic is flagged
    assert m["tp"] + m["fn"] == sum(r["origin"] == "contaminant" for r in rows)


def test_select_hmms(tmp_path):
    out = tmp_path / "sel.hmm"
    missing = select_hmms([HMMS], {"TOY00002", "TOY00004", "NOTHERE"}, out)
    assert missing == ["NOTHERE"]
    assert {h.accession for h in load_hmms(out)} == {"TOY00002", "TOY00004"}


def test_evaluate_counts(tmp_path):
    truth, flags = tmp_path / "truth.tsv", tmp_path / "flags.tsv"
    truth.write_text("contig\tlength\torigin\tsource\na\t100\teukaryote\tx\nb\t50\tcontaminant\ty\n"
                     "c\t30\tcontaminant\ty\n")
    flags.write_text("contig\tflagged\na\t0\nb\t1\nc\t0\n")
    m = evaluate(truth, flags, "t", "m")
    assert (m["tp"], m["fp"], m["fn"], m["tn"]) == (1, 0, 1, 1)
    assert m["precision"] == 1.0 and m["recall"] == pytest.approx(0.5)
    assert m["recall_bp"] == pytest.approx(50 / 80, abs=1e-4)
