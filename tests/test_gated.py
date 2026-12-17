"""Gated family method: the genome gate and the density rule."""

import csv

from contam_filter.gated import gated, strict_markers

HIT_COLS = ["contig", "gene", "start", "end", "strand", "marker", "bitscore", "evalue", "tc", "above_cutoff"]


def _write(path, cols, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        w.writerows(rows)


def _rows(p):
    return {r["contig"]: r for r in csv.DictReader(open(p), delimiter="\t")}


def _setup(tmp_path, gate_markers):
    table = tmp_path / "qc.tsv"
    _write(table, ["marker_id", "gene", "recommendation"],
           [["TIGR00663", "dnaN", "qc"], ["TIGR00615", "recR", "qc"], ["TIGR01953", "nusA", "qc"],
            ["TIGR00115", "tig", "core"]])
    gate = tmp_path / "gate_hits.tsv"
    _write(gate, HIT_COLS, [[f"added_{i}", f"added_{i}|g1", 1, 900, 1, m, 300, 1e-90, 100, 1]
                            for i, m in enumerate(gate_markers)])
    contigs = tmp_path / "fam_contigs.tsv"
    _write(contigs, ["contig", "length", "status", "n_genes"],
           [["chr1", 150_000_000, "scanned", 20000],   # host chromosome, 3 stray hits
            ["added_1", 5000, "scanned", 5],           # bacterial contig, 1 hit
            ["added_2", 4000, "scanned", 4],           # bacterial contig, no hit
            ["mito", 16000, "organelle_skipped", 0]])
    hits = tmp_path / "fam_hits.tsv"
    _write(hits, HIT_COLS, [["chr1", f"chr1|g{i}", 1, 900, 1, "PF00874", 40, 1e-9, 30, 1] for i in range(3)]
           + [["added_1", "added_1|g2", 1, 900, 1, "PF17764", 200, 1e-60, 30, 1]])
    return table, gate, contigs, hits


def test_contaminated_genome_density_rule(tmp_path):
    table, gate, contigs, hits = _setup(tmp_path, ["TIGR00663", "TIGR00615", "TIGR01953", "TIGR00115"])
    assert strict_markers(table) == {"TIGR00663", "TIGR00615", "TIGR01953"}
    s = gated("g", gate, strict_markers(table), contigs, hits, tmp_path / "out")
    assert s["genome_flagged"] == 1 and s["strict_markers"] == 3   # tig does not count
    r = _rows(tmp_path / "out" / "contigs.tsv")
    assert r["added_1"]["flagged"] == "1"      # 1 of 5 genes = 20%
    assert r["chr1"]["flagged"] == "0"         # 3 of 20,000 genes
    assert r["added_2"]["flagged"] == "0" and r["mito"]["flagged"] == "0"


def test_clean_genome_flags_nothing(tmp_path):
    table, gate, contigs, hits = _setup(tmp_path, ["TIGR00663", "TIGR00115"])  # only 1 strict marker
    s = gated("g", gate, strict_markers(table), contigs, hits, tmp_path / "out")
    assert s["genome_flagged"] == 0 and s["n_flagged_contigs"] == 0
    s1 = gated("g", gate, strict_markers(table), contigs, hits, tmp_path / "out1", gate_min_markers=1)
    assert s1["genome_flagged"] == 1 and s1["n_flagged_contigs"] == 1
