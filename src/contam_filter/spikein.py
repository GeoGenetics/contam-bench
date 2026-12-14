"""Build test assemblies with known contamination.

Fragments of bacterial genomes are added to a eukaryotic assembly as extra
contigs. Contig lengths follow a log-normal distribution, and the total added
length is a chosen fraction of the eukaryotic assembly length. A truth table
records the origin of every contig.
"""

from __future__ import annotations

import csv
import math
import random
from pathlib import Path

from .fasta import read_fasta, write_fasta


def spike_in(
    eukaryote_fasta: str | Path,
    contaminant_fastas: list[str | Path],
    out_fasta: str | Path,
    out_truth: str | Path,
    fraction: float,
    seed: int = 1,
    median_len: int = 5000,
    sigma: float = 0.8,
    min_len: int = 1000,
) -> None:
    rng = random.Random(seed)
    euk = list(read_fasta(eukaryote_fasta))
    euk_len = sum(len(s) for _, s in euk)
    # every contaminant sequence of at least min_len, chosen with probability
    # proportional to its length (whole genomes are not concatenated: human is 3 Gb)
    records = [(Path(p).name, s) for p in contaminant_fastas for _, s in read_fasta(p) if len(s) >= min_len]
    if fraction > 0 and not records:
        raise ValueError("no contaminant sequence is longer than min_len")
    weights = [len(s) for _, s in records]

    target = int(euk_len * fraction)
    added: list[tuple[str, str, str]] = []
    total = 0
    while total < target:
        source, genome = rng.choices(records, weights=weights)[0]
        length = int(rng.lognormvariate(math.log(median_len), sigma))
        length = max(min_len, min(length, len(genome)))
        start = rng.randrange(0, len(genome) - length + 1)
        frag = genome[start : start + length]
        if rng.random() < 0.5:
            frag = frag[::-1].translate(str.maketrans("ACGTacgt", "TGCAtgca"))
        added.append((f"added_{len(added) + 1:06d}", frag, source))
        total += length

    write_fasta(euk + [(n, s) for n, s, _ in added], out_fasta)
    with open(out_truth, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["contig", "length", "origin", "source"])
        for name, seq in euk:
            w.writerow([name, len(seq), "eukaryote", Path(eukaryote_fasta).name])
        for name, seq, source in added:
            w.writerow([name, len(seq), "contaminant", source])
