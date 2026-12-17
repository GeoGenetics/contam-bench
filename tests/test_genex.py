"""GENEX truth for real PhyloNorway assemblies (toy snapshot)."""

import csv
import gzip
import stat
import sys

import pytest

from contam_filter.genex import index, label, prefix, prepare, read_bed, select


def _rows(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def _toy(tmp_path):
    # assembly 101 (genome_1): 3 contigs; assembly 2009 (genome_2) and 2010 (also genome_2)
    contigs = {
        "AP_10100000000.1": 2000, "AP_10100000001.1": 500, "AP_10100000002.1": 3000,
        "AP_200900000000.1": 1500, "AP_201000000000.1": 4000,
        "AP_999900000000.1": 1200,  # assembly without any GENEX region
    }
    fai = tmp_path / "snap.fas.gz.fai"
    fai.write_text("".join(f"{n}\t{ln}\t0\t60\t61\n" for n, ln in contigs.items()))
    bed = tmp_path / "genex.bed.gz"
    with gzip.open(bed, "wt") as fh:
        fh.write("CONTIG\tSTART\tEND\tLENGTH\tIDS\n")
        fh.write("AP_10100000002.1\t0\t1500\t1500\tgenome_1.fna.gz\n")
        fh.write("AP_10100000002.1\t1000\t3000\t2000\tgenome_1.fna.gz\n")  # overlaps: 3000 covered
        fh.write("AP_10100000000.1\t10\t110\t100\tgenome_1.fna.gz\n")      # 5% covered
        fh.write("AP_200900000000.1\t0\t1500\t1500\tgenome_2.fna.gz\n")
        fh.write("AP_201000000000.1\t0\t10\t10\tgenome_2.fna.gz\n")
    return contigs, fai, bed


def test_prefix_and_bed(tmp_path):
    assert prefix("AP_200900000009.1") == "2009" and prefix("chr1") is None
    _, _, bed = _toy(tmp_path)
    cov, genome_of = read_bed(bed)
    assert cov["AP_10100000002.1"] == 3000 and cov["AP_10100000000.1"] == 100
    assert genome_of == {"101": "genome_1.fna.gz", "2009": "genome_2.fna.gz", "2010": "genome_2.fna.gz"}
    assert label(0, 100) == "eukaryote" and label(95, 100) == "contaminant" and label(50, 100) == "ambiguous"


def test_index_select(tmp_path):
    _, fai, bed = _toy(tmp_path)
    stats = index(bed, fai, tmp_path / "idx.tsv")
    assert stats == {"assemblies": 2, "unassigned_contigs": 1}
    rows = {r["genome"]: r for r in _rows(tmp_path / "idx.tsv")}
    g1 = rows["genome_1.fna.gz"]
    assert (g1["n_contigs"], g1["n_ge_min"], g1["n_contaminant"], g1["n_ambiguous"]) == ("3", "2", "1", "1")
    assert float(g1["contaminant_fraction_bp"]) == pytest.approx(3000 / 5000)
    sel = select(tmp_path / "idx.tsv", tmp_path / "sel.tsv", top=1, per_bin=1)
    assert sel[0]["testset"] == "phylonorway__genome_1" and sel[0]["chosen_as"] == "top"
    assert {r["genome"] for r in sel} == {"genome_1.fna.gz", "genome_2.fna.gz"}


def test_prepare_with_fake_samtools(tmp_path):
    contigs, fai, bed = _toy(tmp_path)
    fasta = tmp_path / "snap.fas.gz"
    fake = tmp_path / "samtools"  # prints the requested names as tiny records
    fake.write_text(f"#!{sys.executable}\nimport sys\n"
                    "names=open(sys.argv[sys.argv.index('-r')+1]).read().split()\n"
                    "print(''.join(f'>{n}\\nACGT\\n' for n in names), end='')\n")
    fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
    sel = tmp_path / "sel.tsv"
    sel.write_text("testset\tgenome\nphylonorway__genome_1\tgenome_1.fna.gz\n")
    prepare(bed, fai, fasta, sel, tmp_path / "out", samtools=str(fake))
    fa = (tmp_path / "out" / "phylonorway__genome_1.fa").read_text()
    assert ">AP_10100000000.1" in fa and ">AP_10100000002.1" in fa and "AP_10100000001.1" not in fa
    truth = {r["contig"]: r["origin"] for r in _rows(tmp_path / "out" / "phylonorway__genome_1.truth.tsv")}
    assert truth == {"AP_10100000000.1": "ambiguous", "AP_10100000002.1": "contaminant"}


def test_evaluate_skips_ambiguous(tmp_path):
    from contam_filter.evaluate import evaluate
    truth = tmp_path / "t.tsv"
    truth.write_text("contig\tlength\torigin\n a\t1000\tcontaminant\nb\t1000\tambiguous\nc\t1000\teukaryote\n"
                     .replace(" a", "a"))
    flags = tmp_path / "c.tsv"
    flags.write_text("contig\tflagged\na\t1\nb\t1\nc\t0\n")
    r = evaluate(truth, flags, "t", "m")
    assert (r["tp"], r["fp"], r["tn"], r["n_ambiguous"]) == (1, 0, 1, 1)
