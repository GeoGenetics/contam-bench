"""Tests for sequence-report parsing, all-hit scans, the validation report and
genome picking (with a fake `datasets` runner)."""

import csv
import json
from pathlib import Path

from contam_filter.fasta import read_fasta, write_fasta
from contam_filter.marker_scan import load_hmms, scan, write_outputs
from contam_filter.ncbi import pick
from contam_filter.organelles import organelle_ids
from contam_filter.validation import build_report

DATA = Path(__file__).parent / "data"
HMMS = DATA / "toy_markers.hmm"
BACT = DATA / "toy_bacterium.fa"
EUK = DATA / "toy_eukaryote.fa"
REPORT = DATA / "toy_eukaryote_assembly_report.txt"


def test_organelle_ids_from_jsonl(tmp_path):
    rep = tmp_path / "sequence_report.jsonl"
    rows = [
        {"assignedMoleculeLocationType": "Chromosome", "genbankAccession": "CP1.1",
         "refseqAccession": "NC_1.1", "sequenceName": "1"},
        {"assignedMoleculeLocationType": "Mitochondrion", "genbankAccession": "BK2.1",
         "refseqAccession": "NC_2.1", "sequenceName": "MT"},
        {"assignedMoleculeLocationType": "Chloroplast", "genbankAccession": "AP3.1",
         "refseqAccession": "na", "sequenceName": "Pltd"},
    ]
    rep.write_text("\n".join(json.dumps(r) for r in rows) + "\n")
    assert organelle_ids(rep) == {"BK2.1", "NC_2.1", "MT", "AP3.1", "Pltd"}


def test_report_all_hits_keeps_flags_on_cutoff():
    contigs, hits = scan(BACT, load_hmms(HMMS), report_evalue=10.0)
    passing = {h["marker"] for h in hits if h["above_cutoff"] == 1}
    assert passing == {f"TOY{i:05d}" for i in range(1, 6)}
    assert all(h["tc"] == 50.0 for h in hits)
    assert contigs["toy_bacterium_chr"].markers == passing  # weak hits never flag


def test_parallel_gene_calling_gives_same_hits():
    hmms = load_hmms(HMMS)
    one = sorted((h["gene"], h["marker"]) for h in scan(EUK, hmms, cpus=1)[1])
    two = sorted((h["gene"], h["marker"]) for h in scan(EUK, hmms, cpus=2)[1])
    assert one == two


def _scan_to(dirpath, fasta, report=None):
    hmms = load_hmms(HMMS)
    contigs, hits = scan(fasta, hmms, assembly_report=report, report_evalue=1e-5)
    write_outputs(dirpath, Path(fasta).name, contigs, hits, min_markers=1)
    return dirpath / "hits.tsv", dirpath / "contigs.tsv"


def test_validation_report(tmp_path):
    mito = tmp_path / "mito.fa"
    write_fasta([r for r in read_fasta(EUK) if r[0] == "toy_euk_mito"], mito)
    b = _scan_to(tmp_path / "b", BACT)
    e = _scan_to(tmp_path / "e", EUK, REPORT)
    o = _scan_to(tmp_path / "o", mito)
    manifest = tmp_path / "manifest.tsv"
    manifest.write_text(
        "group\tlineage\tgenome\thits\tcontigs\n"
        f"bacteria\ttoy\tbact\t{b[0]}\t{b[1]}\n"
        f"eukaryote\ttoy_euk\teuk\t{e[0]}\t{e[1]}\n"
        f"organelle\tmito\tmito\t{o[0]}\t{o[1]}\n"
    )
    rows, long_rows, presence = build_report(manifest, HMMS, DATA / "toy_markers_table.tsv")
    by = {r["marker_id"]: r for r in rows}
    assert by["TOY00001"]["suggested"] == "drop"            # carried by the "mitochondrion"
    assert by["TOY00001"]["organelle_hit"] == 1
    for m in ("TOY00002", "TOY00003", "TOY00004", "TOY00005"):
        assert by[m]["suggested"] == "keep" and by[m]["sensitivity"] == 1.0
    assert by["TOY00005"]["current"] == "drop"              # the table's current call is shown alongside
    assert {r["group"] for r in long_rows} == {"bacteria", "organelle"}
    assert presence[0]["markers_found"] == 5 and by["TOY00002"]["bacteria_missing"] == ""
    # an excluded organelle record no longer counts against the marker
    rows, _, _ = build_report(manifest, HMMS, DATA / "toy_markers_table.tsv",
                              exclude_organelles={"toy_euk_mito"})
    by = {r["marker_id"]: r for r in rows}
    assert by["TOY00001"]["suggested"] == "keep"
    assert by["TOY00001"]["excluded_organelle_hit"] == "toy_euk_mito"


def test_pick_genomes_spreads_genera(tmp_path):
    def fake(cmd):
        if "accession" in cmd:
            return json.dumps({"accession": "GCF_009914755.1",
                               "organism": {"organismName": "Homo sapiens"}}) + "\n"
        recs = [("GCF_1.1", "Bacillus subtilis"), ("GCF_2.1", "Bacillus cereus"),
                ("GCF_3.1", "Listeria monocytogenes"), ("GCF_4.1", "Candidatus Foo bar"),
                ("GCF_5.1", "Clostridium tetani")]
        assert "--reference" in cmd and "--assembly-level" in cmd
        return "".join(json.dumps({"accession": a, "organism": {"organismName": o}}) + "\n"
                       for a, o in recs)

    req = tmp_path / "req.tsv"
    req.write_text("group\tlineage\tquery\tn\tlevel\n"
                   "bacteria\tBacillota\tBacillota\t3\tcomplete\n"
                   "eukaryote\tvertebrate\tGCF_009914755.1\t1\t\n")
    out = tmp_path / "panel.tsv"
    pick(req, out, runner=fake)
    rows = list(csv.DictReader(open(out), delimiter="\t"))
    bact = [r for r in rows if r["group"] == "bacteria"]
    genera = [r["organism"].replace("Candidatus ", "").split()[0] for r in bact]
    assert len(bact) == 3 and len(set(genera)) == 3          # one genome per genus
    assert rows[-1]["accession"] == "GCF_009914755.1"        # accession queries kept as given
    pick(req, tmp_path / "again.tsv", runner=fake)            # same seed, same panel
    assert (tmp_path / "again.tsv").read_text() == out.read_text()


def test_pick_genomes_survives_a_failing_query(tmp_path, capsys):
    import subprocess

    def fake(cmd):
        if "Nonexistia" in cmd:
            raise subprocess.CalledProcessError(1, cmd, stderr="Error: taxonomy name not found")
        return json.dumps({"accession": "GCF_9.1", "organism": {"organismName": "Daphnia pulex"}}) + "\n"

    req = tmp_path / "req.tsv"
    req.write_text("group\tlineage\tquery\tn\tlevel\n"
                   "eukaryote\tx\tNonexistia\t1\t\n"
                   "eukaryote\tcrustacean\tBranchiopoda\t1\t\n")
    rows = pick(req, tmp_path / "p.tsv", runner=fake, annotated=True)
    assert [r["accession"] for r in rows] == ["GCF_9.1"]
    assert "taxonomy name not found" in capsys.readouterr().err


def test_pick_genomes_genbank_source(tmp_path):
    seen = []

    def fake(cmd):
        seen.append(cmd)
        return json.dumps({"accession": "GCA_7.1", "organism": {"organismName": "Ectocarpus sp."}}) + "\n"

    req = tmp_path / "req.tsv"
    req.write_text("group\tlineage\tquery\tn\tlevel\tsource\n"
                   "eukaryote\tbrown_alga\tPhaeophyceae\t1\t\tgenbank\n")
    rows = pick(req, tmp_path / "p.tsv", runner=fake, annotated=True)
    assert rows[0]["accession"] == "GCA_7.1"
    assert "GenBank" in seen[0] and "--reference" not in seen[0] and "--annotated" in seen[0]
