"""Generate the small synthetic test data in tests/data (deterministic).

- toy_markers.hmm: 5 marker families (TOY00001-TOY00005) built from simulated
  protein alignments, each with trusted cutoffs.
- toy_markers_table.tsv: TOY00001-4 "keep", TOY00005 "drop".
- toy_bacterium.fa: a GC-rich, gene-dense genome carrying all 5 marker genes.
- toy_eukaryote.fa: AT-rich random contigs plus a mitochondrial contig that
  carries a TOY00001 gene (an organelle-encoded marker).
- toy_eukaryote_assembly_report.txt: NCBI-style report labelling that contig.
- toy_human.fa: a stand-in for the human genome: random sequence with
  tandem repeats (a 171-bp unit, like alpha satellite) and interspersed copies
  of a 300-bp element (like Alu).

Run: python tests/make_toy_data.py
"""

from __future__ import annotations

import random
import sys
from pathlib import Path

import pyhmmer

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from contam_filter.fasta import write_fasta  # noqa: E402

OUT = Path(__file__).resolve().parent / "data"
AA = "ACDEFGHIKLMNPQRSTVWY"
CODONS = {
    "A": ["GCC", "GCG", "GCA", "GCT"], "C": ["TGC", "TGT"], "D": ["GAC", "GAT"],
    "E": ["GAG", "GAA"], "F": ["TTC", "TTT"], "G": ["GGC", "GGG", "GGT", "GGA"],
    "H": ["CAC", "CAT"], "I": ["ATC", "ATT"], "K": ["AAG", "AAA"],
    "L": ["CTG", "CTC", "TTG", "CTT"], "M": ["ATG"], "N": ["AAC", "AAT"],
    "P": ["CCG", "CCC", "CCA", "CCT"], "Q": ["CAG", "CAA"], "R": ["CGC", "CGG", "CGT", "AGG"],
    "S": ["AGC", "TCG", "TCC", "AGT"], "T": ["ACC", "ACG", "ACA", "ACT"], "V": ["GTG", "GTC", "GTT", "GTA"],
    "W": ["TGG"], "Y": ["TAC", "TAT"],
}


def rand_protein(rng, n):
    return "M" + "".join(rng.choice(AA) for _ in range(n - 1))


def mutate(rng, prot, rate):
    return prot[0] + "".join(rng.choice(AA) if rng.random() < rate else a for a in prot[1:])


def gene_dna(rng, prot):
    """Shine-Dalgarno + spacer + coding sequence (GC-rich codons first) + stop."""
    cds = "".join(rng.choice(CODONS[a][:2]) for a in prot)
    return "AGGAGG" + "".join(rng.choice("AT") for _ in range(7)) + cds + "TAA"


def rand_dna(rng, n, gc):
    return "".join(rng.choice("GC") if rng.random() < gc else rng.choice("AT") for _ in range(n))


def build_hmm(name, members):
    alphabet = pyhmmer.easel.Alphabet.amino()
    seqs = [pyhmmer.easel.TextSequence(name=f"{name}_{i}".encode(), sequence=s) for i, s in enumerate(members)]
    msa = pyhmmer.easel.TextMSA(name=name.encode(), sequences=seqs).digitize(alphabet)
    hmm, _, _ = pyhmmer.plan7.Builder(alphabet).build_msa(msa, pyhmmer.plan7.Background(alphabet))
    hmm.accession = name.encode()
    hmm.description = f"toy marker family {name}".encode()
    hmm.cutoffs.trusted = (50.0, 50.0)
    return hmm


def main() -> None:
    rng = random.Random(42)
    OUT.mkdir(parents=True, exist_ok=True)

    families = {f"TOY{i:05d}": rand_protein(rng, 300) for i in range(1, 6)}
    with open(OUT / "toy_markers.hmm", "wb") as fh:
        for name, base in families.items():
            build_hmm(name, [mutate(rng, base, 0.15) for _ in range(10)]).write(fh)

    with open(OUT / "toy_markers_table.tsv", "w") as fh:
        fh.write("marker_id\tgene\tprotein\trecommendation\n")
        for i, name in enumerate(families, 1):
            fh.write(f"{name}\ttoy{i}\ttoy marker {i}\t{'drop' if i == 5 else 'keep'}\n")

    # Bacterium: 60 random genes with the 5 markers spread among them.
    genes = [rand_protein(rng, rng.randint(150, 400)) for _ in range(60)]
    for k, base in enumerate(families.values()):
        genes.insert(5 + k * 12, mutate(rng, base, 0.15))
    parts = []
    for prot in genes:
        parts.append(rand_dna(rng, rng.randint(40, 120), 0.55))
        parts.append(gene_dna(rng, prot))
    write_fasta([("toy_bacterium_chr", "".join(parts))], OUT / "toy_bacterium.fa")

    # Eukaryote: AT-rich random contigs + mitochondrial contig with a TOY00001 gene.
    euk = [(f"toy_euk_ctg{i:02d}", rand_dna(rng, rng.randint(20_000, 60_000), 0.38)) for i in range(1, 9)]
    mito_genes = [rand_protein(rng, 250), mutate(rng, families["TOY00001"], 0.15), rand_protein(rng, 250)]
    mito = "".join(rand_dna(rng, 80, 0.45) + gene_dna(rng, p) for p in mito_genes) + rand_dna(rng, 2000, 0.45)
    euk.append(("toy_euk_mito", mito))
    write_fasta(euk, OUT / "toy_eukaryote.fa")

    cols = ["Sequence-Name", "Sequence-Role", "Assigned-Molecule", "Assigned-Molecule-Location/Type",
            "GenBank-Accn", "Relationship", "RefSeq-Accn", "Assembly-Unit", "Sequence-Length", "UCSC-style-name"]
    with open(OUT / "toy_eukaryote_assembly_report.txt", "w") as fh:
        fh.write("# Assembly name:  toy_eukaryote\n# Synthetic report for tests\n#\n")
        fh.write("# " + "\t".join(cols) + "\n")
        for name, seq in euk:
            loc = "Mitochondrion" if name.endswith("mito") else "Chromosome"
            fh.write("\t".join([name, "assembled-molecule", "na", loc, name, "=", "na",
                                "Primary Assembly", str(len(seq)), "na"]) + "\n")
    # "Human": its own random generator, so the files above stay the same.
    hr = random.Random(7)
    unit = rand_dna(hr, 171, 0.38)
    alu = rand_dna(hr, 300, 0.52)
    chroms = []
    for i in range(1, 4):
        parts = []
        for _ in range(30):
            parts.append(rand_dna(hr, hr.randint(2000, 6000), 0.41))
            parts.append(alu if hr.random() < 0.7 else unit * hr.randint(10, 40))
        chroms.append((f"toy_human_chr{i}", "".join(parts)))
    write_fasta(chroms, OUT / "toy_human.fa")
    print(f"wrote toy data to {OUT}")


if __name__ == "__main__":
    main()
