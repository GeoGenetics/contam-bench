"""Why does a per-contig method flag host DNA? Protein-domain diagnosis.

Takes one test assembly and the output of a per-contig method (e.g.
gene_structure) and compares three groups of contigs:

- host_fp: host contigs the method flagged (false positives);
- host_tn: host contigs it did not flag (same assembly, for comparison),
  sampled to match host_fp in gene count: a contig with more genes has more
  chances to carry any protein family, so unmatched groups would overstate
  enrichment;
- contaminant_tp: bacterial contigs it flagged (what a true call looks like).

A random sample of each group is gene-called again with Prodigal (same
settings as the scan) and the proteins are searched against Pfam with the
Pfam gathering cutoffs. Outputs:

- domains.tsv: for every Pfam family found, the fraction of contigs in each
  group that carry it, ordered by how much more often it occurs in host_fp than
  in host_tn. Families that explain the false positives come first.
- contigs.tsv: per sampled contig, its genes, genes with a transposon-related
  domain, and coding density with and without those genes; and whether the
  contig would still pass the gene-structure thresholds without them.
- summary.tsv: per group, the fraction of contigs with a transposon-related
  domain, and the fraction that still pass after transposon genes are removed.

Hypothesis tested: in mammals, most false positives are retrotransposons
(LINE-1 elements, endogenous retroviruses), whose long open reading frames
encode reverse transcriptase, endonuclease, integrase and gag proteins.
Bacteria also carry transposases and reverse transcriptases (IS elements,
group II introns, retrons), so contaminant_tp gives their baseline.
"""

from __future__ import annotations

import csv
import random
from collections import defaultdict
from pathlib import Path

import pyhmmer
import pyrodigal

from .fasta import read_fasta

ALPHABET = pyhmmer.easel.Alphabet.amino()

# Pfam families of transposable elements and retroviruses (accessions without
# version). Families not in the Pfam release used are ignored.
TRANSPOSON_PFAM = {
    "PF00078": "RVT_1 reverse transcriptase (LINE-1 ORF2, retroviruses, group II introns)",
    "PF07727": "RVT_2 reverse transcriptase (LTR retrotransposons)",
    "PF13966": "zf-RVT zinc-binding in reverse transcriptase",
    "PF17917": "RT_RNaseH",
    "PF17919": "RT_RNaseH_2",
    "PF00075": "RNase_H",
    "PF03372": "Exo_endo_phos (LINE-1 endonuclease)",
    "PF14529": "Exo_endo_phos_2",
    "PF02994": "Transposase_22 (LINE-1 ORF1)",
    "PF00665": "rve integrase core",
    "PF00077": "RVP retropepsin",
    "PF03732": "Retrotrans_gag",
    "PF14223": "Retrotran_gag_2",
    "PF00429": "TLV_coat (retroviral envelope)",
    "PF00098": "zf-CCHC (gag zinc knuckle)",
    "PF03184": "DDE_1 transposase",
    "PF13358": "DDE_3 transposase",
    "PF01359": "Transposase_1 (mariner)",
    "PF00872": "Transposase_mut",
    "PF05699": "Dimer_Tnp_hAT",
    "PF03221": "HTH_Tnp_Tc5",
    "PF01609": "DDE_Tnp_1",
    "PF01548": "DEDD_Tnp_IS110",
    "PF02371": "Transposase_20",
    "PF01527": "HTH_Tnp_1",
}

GROUPS = ("host_fp", "host_tn", "contaminant_tp")


def _acc(hmm) -> str:
    a = hmm.accession or hmm.name
    a = a if isinstance(a, str) else a.decode()
    return a.split(".")[0]


def _name(hmm) -> str:
    n = hmm.name
    return n if isinstance(n, str) else n.decode()


def _read(path) -> list[dict]:
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _gene_bin(n_genes: int) -> int:
    return min(n_genes, 15)  # 15 or more genes share one bin


def choose(method_contigs, truth, n: int, seed: int = 1) -> dict[str, str]:
    """contig -> group, with up to n random contigs per group; host_tn is drawn
    with the same gene-count distribution as the sampled host_fp."""
    origin = {r["contig"]: r["origin"] for r in _read(truth)}
    pools: dict[str, list[str]] = defaultdict(list)
    genes: dict[str, int] = {}
    for r in _read(method_contigs):
        if r.get("status", "scanned") != "scanned":
            continue
        genes[r["contig"]] = int(r.get("n_genes", 0) or 0)
        flagged = r["flagged"] in ("1", "True", "true")
        contam = origin.get(r["contig"]) == "contaminant"
        if contam and flagged:
            pools["contaminant_tp"].append(r["contig"])
        elif not contam:
            pools["host_fp" if flagged else "host_tn"].append(r["contig"])
    rng = random.Random(seed)
    chosen = {}
    for g in ("host_fp", "contaminant_tp"):
        pool = pools.get(g, [])
        for c in rng.sample(pool, min(n, len(pool))):
            chosen[c] = g
    # host_tn matched to host_fp by gene count (unmatched if there are no false positives)
    want: dict[int, int] = defaultdict(int)
    for c, g in chosen.items():
        if g == "host_fp":
            want[_gene_bin(genes[c])] += 1
    tn_by_bin: dict[int, list[str]] = defaultdict(list)
    for c in pools.get("host_tn", []):
        tn_by_bin[_gene_bin(genes[c])].append(c)
    if want:
        for b, k in want.items():
            pool = tn_by_bin.get(b, [])
            for c in rng.sample(pool, min(k, len(pool))):
                chosen[c] = "host_tn"
    else:
        pool = pools.get("host_tn", [])
        for c in rng.sample(pool, min(n, len(pool))):
            chosen[c] = "host_tn"
    return chosen


def diagnose(fasta, method_contigs, truth, pfam, outdir, n: int = 1000, seed: int = 1,
             cpus: int = 1, min_genes: int = 3, min_coding_density: float = 0.7,
             min_rbs_fraction: float = 0.3) -> None:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    chosen = choose(method_contigs, truth, n, seed)

    finder = pyrodigal.GeneFinder(meta=True, mask=True)
    info: dict[str, dict] = {}
    genes_meta: dict[str, tuple[str, int, bool]] = {}  # gene id -> contig, length, has SD
    proteins = []
    for name, seq in read_fasta(fasta):
        if name not in chosen:
            continue
        genes = finder.find_genes(seq.upper().encode())
        info[name] = {"group": chosen[name], "length": len(seq), "genes": []}
        for i, g in enumerate(genes, 1):
            gid = f"{name}|g{i}"
            glen = g.end - g.begin + 1
            sd = g.rbs_motif not in (None, "None")
            genes_meta[gid] = (name, glen, sd)
            info[name]["genes"].append(gid)
            prot = g.translate().rstrip("*")
            proteins.append(pyhmmer.easel.TextSequence(name=gid.encode(), sequence=prot).digitize(ALPHABET))

    # all Pfam families, gathering cutoffs; HMMs streamed from the file
    gene_domains: dict[str, set[str]] = defaultdict(set)
    names: dict[str, str] = {}
    if proteins:
        block = pyhmmer.easel.DigitalSequenceBlock(ALPHABET, proteins)
        with pyhmmer.plan7.HMMFile(str(pfam)) as hf:
            for top in pyhmmer.hmmer.hmmsearch(hf, block, cpus=cpus, bit_cutoffs="gathering"):
                acc = _acc(top.query)
                names[acc] = _name(top.query)
                for hit in top:
                    if hit.included:
                        gid = hit.name if isinstance(hit.name, str) else hit.name.decode()
                        gene_domains[gid].add(acc)

    # per contig
    rows = []
    contig_domains: dict[str, set[str]] = {}
    for name, d in info.items():
        doms = set().union(*(gene_domains.get(g, set()) for g in d["genes"])) if d["genes"] else set()
        contig_domains[name] = doms
        te_genes = [g for g in d["genes"] if gene_domains.get(g, set()) & TRANSPOSON_PFAM.keys()]
        keep = [g for g in d["genes"] if g not in te_genes]
        cd_all = sum(genes_meta[g][1] for g in d["genes"]) / d["length"]
        cd_keep = sum(genes_meta[g][1] for g in keep) / d["length"]
        sd_keep = sum(genes_meta[g][2] for g in keep) / len(keep) if keep else 0.0
        passes_keep = (len(keep) >= min_genes and cd_keep >= min_coding_density
                       and sd_keep >= min_rbs_fraction)
        rows.append({
            "group": d["group"], "contig": name, "length": d["length"],
            "n_genes": len(d["genes"]),
            "n_genes_with_domain": sum(bool(gene_domains.get(g)) for g in d["genes"]),
            "n_transposon_genes": len(te_genes),
            "coding_density": f"{cd_all:.3f}",
            "coding_density_without_transposons": f"{cd_keep:.3f}",
            "passes_without_transposons": int(passes_keep),
            "transposon_domains": ",".join(sorted(doms & TRANSPOSON_PFAM.keys())),
        })
    rows.sort(key=lambda r: (GROUPS.index(r["group"]), r["contig"]))
    _write(outdir / "contigs.tsv", rows, list(rows[0]) if rows else ["group", "contig"])

    # per Pfam family: fraction of contigs per group carrying it
    n_group = {g: sum(1 for d in info.values() if d["group"] == g) for g in GROUPS}
    counts: dict[str, dict[str, int]] = defaultdict(lambda: {g: 0 for g in GROUPS})
    for name, doms in contig_domains.items():
        for a in doms:
            counts[a][info[name]["group"]] += 1

    def frac(a, g):
        return counts[a][g] / n_group[g] if n_group[g] else 0.0

    dom_rows = []
    for a in counts:
        dom_rows.append({
            "pfam": a, "name": names.get(a, ""), "transposon": int(a in TRANSPOSON_PFAM),
            **{f"frac_{g}": f"{frac(a, g):.4f}" for g in GROUPS},
            "fp_minus_tn": f"{frac(a, 'host_fp') - frac(a, 'host_tn'):.4f}",
        })
    dom_rows.sort(key=lambda r: -float(r["fp_minus_tn"]))
    _write(outdir / "domains.tsv", dom_rows,
           ["pfam", "name", "transposon", *[f"frac_{g}" for g in GROUPS], "fp_minus_tn"])

    # per group summary
    summ = []
    for g in GROUPS:
        rs = [r for r in rows if r["group"] == g]
        k = len(rs)
        summ.append({
            "group": g, "n_contigs": k,
            "frac_with_any_domain": f"{sum(r['n_genes_with_domain'] > 0 for r in rs) / k:.4f}" if k else "NA",
            "frac_with_transposon_domain": f"{sum(r['n_transposon_genes'] > 0 for r in rs) / k:.4f}" if k else "NA",
            "frac_passing_without_transposons": f"{sum(r['passes_without_transposons'] for r in rs) / k:.4f}" if k else "NA",
        })
    _write(outdir / "summary.tsv", summ, list(summ[0]))


def _write(path, rows, cols) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
