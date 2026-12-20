"""ORF gate: translation, coordinates, and agreement with the Prodigal scan (toy data)."""

import csv
from pathlib import Path

import pyrodigal

from contam_filter.fasta import read_fasta
from contam_filter.marker_scan import load_hmms, scan
from contam_filter.orf_gate import bench, long_orfs, orf_gate

DATA = Path(__file__).parent / "data"
HMMS = DATA / "toy_markers.hmm"
BACT = DATA / "toy_bacterium.fa"
EUK = DATA / "toy_eukaryote.fa"
REPORT = DATA / "toy_eukaryote_assembly_report.txt"


def _rows(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def test_long_orfs_contain_prodigal_genes():
    finder = pyrodigal.GeneFinder(meta=True)
    checked = 0
    for name, seq in read_fasta(BACT):
        orfs = list(long_orfs(seq, 60))
        for g in finder.find_genes(seq.encode()):
            if g.partial_begin or g.partial_end or (g.end - g.begin + 1) < 300:
                continue
            prot = g.translate().rstrip("*")
            stop_end = g.end - 3 if g.strand == 1 else g.begin + 3   # last coding base
            match = [o for o in orfs if o[0] == g.strand
                     and (o[2] == stop_end if g.strand == 1 else o[1] == stop_end)]
            assert match, (name, g.begin, g.end, g.strand)
            assert match[0][3].endswith(prot[1:])   # start codon read as M by Prodigal
            checked += 1
    assert checked >= 5


def test_orf_gate_finds_the_same_markers_as_the_scan(tmp_path):
    hmms = load_hmms(HMMS)
    per_contig, hits, stats = orf_gate(BACT, hmms)
    contigs, _ = scan(BACT, hmms)
    assert {c: m for c, m in per_contig.items() if m} == \
        {c.contig: c.markers for c in contigs.values() if c.markers}
    assert stats["n_orfs"] > 0 and hits
    # a clean toy host: no markers, organelles skipped
    host, _, st = orf_gate(EUK, hmms, assembly_report=REPORT)
    assert not any(host.values()) and st["bp"] > 0


def test_bench_outputs(tmp_path):
    man = tmp_path / "m.tsv"
    man.write_text(f"genome\tfasta\tassembly_report\nbact\t{BACT}\t\neuk\t{EUK}\t{REPORT}\n")
    bench(man, load_hmms(HMMS), tmp_path / "b")
    b = _rows(tmp_path / "b" / "bench.tsv")
    assert len(b) == 4 and {r["method"] for r in b} == {"orf", "prodigal"}
    c = {r["genome"]: r for r in _rows(tmp_path / "b" / "compare.tsv")}
    assert c["bact"]["same_verdict"] == "1" and c["bact"]["only_prodigal"] == ""
    assert c["euk"]["orf_markers"] == "0"


def test_manifest_with_a_bad_header_fails(tmp_path):
    import pytest
    from contam_filter.orf_gate import read_manifest
    bad = tmp_path / "bad.tsv"
    bad.write_text("\x1b]633;C\x07genome\tfasta\tassembly_report\nx\t/a.fa\t\n")
    with pytest.raises(ValueError, match="header"):
        read_manifest(bad)
    empty = tmp_path / "empty.tsv"
    empty.write_text("genome\tfasta\tassembly_report\n")
    with pytest.raises(ValueError, match="no assemblies"):
        read_manifest(empty)
