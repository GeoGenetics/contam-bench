"""Human screen on toy data: human fragments in a bacterium are found,
the bacterium itself and an unrelated eukaryote are not flagged."""

import csv
from pathlib import Path

from contam_filter.evaluate import evaluate
from contam_filter.human_scan import _merge, build_index, scan, write_outputs
from contam_filter.spikein import spike_in

DATA = Path(__file__).parent / "data"
HUMAN = DATA / "toy_human.fa"
BACT = DATA / "toy_bacterium.fa"
EUK = DATA / "toy_eukaryote.fa"


def test_merge_intervals():
    assert _merge([(0, 10), (5, 20), (30, 40)]) == 30
    assert _merge([]) == 0


def test_clean_genomes_not_flagged(tmp_path):
    for fa in (BACT, EUK):
        contigs, _ = scan(fa, HUMAN)
        assert all(c.coverage < 0.5 for c in contigs.values())


def test_spiked_human_found_and_index_reused(tmp_path):
    mmi = tmp_path / "human.mmi"
    build_index(HUMAN, mmi)
    fa, truth = tmp_path / "t.fa", tmp_path / "t.tsv"
    spike_in(BACT, [HUMAN], fa, truth, fraction=0.2, seed=1, median_len=2000)
    contigs, _ = scan(fa, mmi, cpus=2)
    write_outputs(tmp_path / "out", "t", contigs, [], min_coverage=0.5)
    m = evaluate(truth, tmp_path / "out" / "contigs.tsv", "t", "human_scan")
    assert m["fp"] == 0 and m["fn"] == 0 and m["tp"] > 0


def test_max_contig_len_skips_long_contigs():
    contigs, _ = scan(BACT, HUMAN, max_contig_len=1000)
    assert {c.status for c in contigs.values()} == {"too_long"}
