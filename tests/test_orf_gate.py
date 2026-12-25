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


def test_chunked_search_gives_the_same_hits_and_repeats_are_dropped():
    import pyhmmer
    from contam_filter.marker_scan import ALPHABET, search_chunks
    from contam_filter.orf_gate import protein_uniqueness
    hmms = load_hmms(HMMS)
    seqs = []
    for name, seq in read_fasta(BACT):
        for i, (_, _, _, prot) in enumerate(long_orfs(seq)):
            seqs.append(pyhmmer.easel.TextSequence(name=f"{name}|{i}".encode(), sequence=prot).digitize(ALPHABET))
    def hits(tops):
        return sorted((t.query.name, h.name) for t in tops for h in t if h.included)
    one = hits(pyhmmer.hmmer.hmmsearch(hmms, seqs, cpus=1, bit_cutoffs="trusted"))
    many = hits(search_chunks(hmms, seqs, 8, bit_cutoffs="trusted"))
    assert one and one == many
    micro = next(long_orfs("ATGGCAG" * 300, 60))[3]
    assert protein_uniqueness(micro) < 0.1
    assert all(protein_uniqueness(s.textize().sequence) > 0.9 for s in seqs[:20])


def test_timings_are_reported(tmp_path):
    hmms = load_hmms(HMMS)
    _, _, st = orf_gate(BACT, hmms)
    assert st["t_orfs"] > 0 and st["t_hmm"] > 0
    tm = {}
    scan(BACT, hmms, timings=tm)
    assert tm["t_genes"] > 0 and tm["t_hmm"] > 0


def test_packing_short_contigs_gives_the_same_orfs_and_hits(tmp_path):
    import random
    random.seed(3)
    # many short contigs: random ones, real bacterial ones, some with N runs
    recs = [(n, s) for n, s in read_fasta(BACT)] + [(n, s) for n, s in read_fasta(EUK)]
    for i in range(200):
        L = random.randint(1000, 6000)
        s = "".join(random.choice("ACGT") for _ in range(L))
        if i % 9 == 0:
            s = s[:400] + "N" * 30 + s[430:]
        recs.append((f"r{i}", s))
    fa = tmp_path / "mix.fa"
    fa.write_text("".join(f">{n}\n{s}\n" for n, s in recs))
    hmms = load_hmms(HMMS)
    one, hits1, st1 = orf_gate(fa, hmms, pack_bp=1)          # every contig alone
    packed, hits2, st2 = orf_gate(fa, hmms, pack_bp=50_000)   # packs of ~50 kb
    assert st1["n_orfs"] == st2["n_orfs"] and st1["orf_residues"] == st2["orf_residues"]
    key = lambda hs: sorted((h["contig"], h["start"], h["end"], h["strand"], h["marker"]) for h in hs)
    assert hits1 and key(hits1) == key(hits2)
    assert one == packed
    # the ORFs themselves, contig by contig
    for n, s in recs[:20]:
        assert sorted(long_orfs(s)) == sorted(long_orfs(s.encode()))


def test_tune_malloc_is_safe_to_call():
    from contam_filter.memory import tune_malloc
    assert tune_malloc() in (True, False)
    assert tune_malloc() in (True, False)   # twice is fine


def test_stop_free_repeat_array_does_not_reach_pyhmmer(tmp_path):
    """A 400 kb (AT)n array has no stop codon in any frame: a 133,000-residue
    'ORF', over pyhmmer's 100,000 limit. It must be skipped, not crash the run."""
    fa = tmp_path / "at.fa"
    fa.write_text(BACT.read_text() + ">at_array\n" + "AT" * 200_000 + "\n")
    hmms = load_hmms(HMMS)
    per_contig, hits, st = orf_gate(fa, hmms)
    assert st["n_long_orfs"] >= 1
    plain, _, _ = orf_gate(BACT, hmms)
    assert {c: m for c, m in per_contig.items() if m} == {c: m for c, m in plain.items() if m}


def test_bench_continues_after_a_failing_genome(tmp_path, capsys):
    man = tmp_path / "m.tsv"
    man.write_text(f"genome\tfasta\tassembly_report\nmissing\t{tmp_path}/nope.fa\t\nbact\t{BACT}\t\n")
    bench(man, load_hmms(HMMS), tmp_path / "b", methods=("orf",))
    rows = {r["genome"]: r for r in _rows(tmp_path / "b" / "bench.tsv")}
    assert rows["missing"]["error"] and rows["bact"]["error"] == "" and rows["bact"]["gate_open"] == "1"
    err = capsys.readouterr().err
    assert "gate-bench: missing (orf)" in err and "FAILED" in err
