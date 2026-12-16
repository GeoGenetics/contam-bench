"""Family screen on toy protein sets: bacteria-only families, exclusions, coverage."""

import csv
from pathlib import Path

import pyrodigal

from contam_filter.family_screen import candidates, load_hmms, report, screen
from contam_filter.fasta import read_fasta

DATA = Path(__file__).parent / "data"


def _rows(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def _proteome(fasta, out, organism=None, only=None):
    finder = pyrodigal.GeneFinder(meta=True)
    with open(out, "w") as fh:
        for name, seq in read_fasta(fasta):
            if only and name not in only:
                continue
            for i, g in enumerate(finder.find_genes(seq.encode()), 1):
                tag = f" [{organism}]" if organism else ""
                fh.write(f">{name}_{i} protein{tag}\n{g.translate().rstrip('*')}\n")


def test_family_screen_and_report(tmp_path):
    # toy library with Pfam-style gathering cutoffs
    lib = tmp_path / "lib.hmm"
    lib.write_text((DATA / "toy_markers.hmm").read_text().replace("\nTC ", "\nGA    50.00 50.00;\nTC "))
    hmms = load_hmms(lib)

    bact = tmp_path / "bact.faa"
    _proteome(DATA / "toy_bacterium.fa", bact)
    euk = tmp_path / "euk.faa"
    _proteome(DATA / "toy_eukaryote.fa", euk, only={"toy_euk_chr1", "toy_euk_chr2"})
    mito = tmp_path / "mito.faa"
    _proteome(DATA / "toy_eukaryote.fa", mito, organism="Toyus mitochondrialis", only={"toy_euk_mito"})

    screens = tmp_path / "screens"
    screen(bact, hmms, screens / "bacteria" / "B1", protein_hits=True)
    screen(euk, hmms, screens / "eukaryotes" / "E1")
    screen(mito, hmms, screens / "organelles" / "mitochondrion", organisms=True)

    b = _rows(screens / "bacteria" / "B1" / "families.tsv")
    assert any(int(r["n_passing"]) > 0 for r in b)
    assert _rows(screens / "bacteria" / "B1" / "proteins.tsv")
    m = _rows(screens / "organelles" / "mitochondrion" / "families.tsv")
    mito_pass = {r["family"] for r in m if int(r["n_passing"]) > 0}
    assert all("Toyus mitochondrialis" in r["passing_organisms"]
               for r in m if int(r["n_passing"]) > 0)

    n = candidates([screens / "bacteria" / "B1"], tmp_path / "cand.tsv")
    assert n >= 1

    stats = report({str(screens / "bacteria" / "B1"): ("toy", "Toy bacterium")},
                   {str(screens / "eukaryotes" / "E1"): ("toy", "Toy eukaryote")},
                   [str(screens / "organelles" / "mitochondrion")], tmp_path / "rep")
    fams = {r["family"]: r for r in _rows(tmp_path / "rep" / "families.tsv")}
    for f in mito_pass:  # families on the mitochondrial contig are not bacteria-only
        if f in fams:
            assert fams[f]["decision"] == "organelle"
    kept = _rows(tmp_path / "rep" / "bacteria_only.tsv")
    assert kept and all(fams[k["marker_id"]]["decision"] == "keep" for k in kept)
    cov = _rows(tmp_path / "rep" / "coverage.tsv")
    assert 0 < float(cov[0]["fraction"]) <= 1
    assert stats["keep"] == len(kept)

    # excluding the organism turns the organelle hit into an excluded one
    report({str(screens / "bacteria" / "B1"): ("toy", "Toy bacterium")},
           {str(screens / "eukaryotes" / "E1"): ("toy", "Toy eukaryote")},
           [str(screens / "organelles" / "mitochondrion")], tmp_path / "rep2",
           exclude_organisms=("Toyus",))
    fams2 = {r["family"]: r for r in _rows(tmp_path / "rep2" / "families.tsv")}
    for f in mito_pass:
        if f in fams2:
            assert fams2[f]["decision"] == "keep" and fams2[f]["excluded_organelle_passing"]


def test_report_reads_very_long_organism_lists(tmp_path):
    from contam_filter.family_screen import _read
    f = tmp_path / "families.tsv"
    many = ";".join(f"Species number{i}" for i in range(20000))  # > 128 kB in one field
    f.write_text("family\tname\tga\tbest_score\tn_passing\tpassing_organisms\n"
                 f"PF00016\tRuBisCO_large\t25.0\t900.0\t20000\t{many}\n")
    assert len(_read(f)[0]["passing_organisms"].split(";")) == 20000


def test_panel_qc_excludes_contaminated_eukaryote_and_curve(tmp_path):
    lib = tmp_path / "lib.hmm"
    lib.write_text((DATA / "toy_markers.hmm").read_text().replace("\nTC ", "\nGA    50.00 50.00;\nTC "))
    hmms = load_hmms(lib)
    bact = tmp_path / "bact.faa"
    _proteome(DATA / "toy_bacterium.fa", bact)
    clean = tmp_path / "clean.faa"
    _proteome(DATA / "toy_eukaryote.fa", clean, only={"toy_euk_chr1", "toy_euk_chr2"})
    dirty = tmp_path / "dirty.faa"  # a eukaryote whose assembly carries a bacterium
    dirty.write_text(clean.read_text() + bact.read_text())
    mito = tmp_path / "mito.faa"
    _proteome(DATA / "toy_eukaryote.fa", mito, organism="Toyus", only={"toy_euk_mito"})

    S = tmp_path / "screens"
    screen(bact, hmms, S / "bacteria" / "B1", protein_hits=True)
    for name, faa in (("E1", clean), ("E2", dirty)):
        screen(faa, hmms, S / "eukaryotes" / name)
        screen(faa, hmms, S / "qc" / name, cutoff="trusted")  # toy markers stand in for core markers
    screen(mito, hmms, S / "organelles" / "mitochondrion", organisms=True)

    bacteria = {str(S / "bacteria" / "B1"): ("toy", "Toy bacterium")}
    euks = {str(S / "eukaryotes" / "E1"): ("clean", "Clean eukaryote"),
            str(S / "eukaryotes" / "E2"): ("dirty", "Dirty eukaryote")}
    orgs = [str(S / "organelles" / "mitochondrion")]

    # without QC the contaminated eukaryote removes every family
    report(bacteria, euks, orgs, tmp_path / "noqc")
    assert not _rows(tmp_path / "noqc" / "bacteria_only.tsv")

    qc = {d: str(S / "qc" / Path(d).name) for d in euks}
    stats = report(bacteria, euks, orgs, tmp_path / "qc", qc_dirs=qc)
    assert stats["eukaryotes_excluded_by_qc"] == 1
    pq = {r["genome"]: r for r in _rows(tmp_path / "qc" / "panel_qc.tsv")}
    assert pq["E2"]["excluded"] == "1" and pq["E1"]["excluded"] == "0"
    kept = _rows(tmp_path / "qc" / "bacteria_only.tsv")
    assert kept
    curve = _rows(tmp_path / "qc" / "rarefaction.tsv")
    assert [r["n_eukaryotes"] for r in curve] == ["0", "1"]  # only the clean eukaryote is left
    assert float(curve[-1]["mean_kept"]) == len(kept)      # the curve ends at the kept set
