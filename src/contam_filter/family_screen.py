"""Find protein families that only bacteria make.

The bac120 marker scan uses 23 proteins and so sees a marker only about once
every 250 kb of a bacterial genome. For contamination detection a family does
not need to be universal or single-copy, as phylogenetic markers do; it needs
to be absent from eukaryotic nuclei and organelles, and common in bacteria.
This module tests that for a whole family library (Pfam) on annotated protein
sets:

1. screen():  one protein set against the families. For each family: the best
   score (all hits down to an E-value, also below the cutoff) and the number of
   proteins that pass the family's gathering cutoff (GA). For bacteria it also
   lists which protein carries which passing family; for organelle protein sets
   it records which organisms pass and the best score per organism.
2. report():  combines the screens. A family is kept when it passes in at
   least a set fraction of bacteria, in no eukaryote and in no organelle
   (except excluded organisms such as Paulinella), and its best eukaryotic and
   organelle scores stay a set margin below the cutoff. It writes the family
   table, the kept families as a markers table (recommendation: bacteria_only)
   and, per bacterium, the fraction of its proteins that carry a kept family,
   which predicts how often a contig will carry one.

Pfam is screened against the bacteria first; only families passing in at least
one bacterium (candidates) are screened against eukaryotes and organelles.
"""

from __future__ import annotations

import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

import pyhmmer

from .fasta import read_fasta

ALPHABET = pyhmmer.easel.Alphabet.amino()
# passing_organisms can list thousands of species (e.g. rbcL in plastids),
# beyond the csv module's default 128 kB per field
csv.field_size_limit(sys.maxsize)
FAMILY_COLUMNS = ["family", "name", "ga", "best_score", "n_passing", "passing_organisms"]
_ORG = re.compile(r"\[([^\[\]]+)\]\s*$")


def _str(x) -> str:
    return x if isinstance(x, str) else x.decode()


def _acc(hmm) -> str:
    return _str(hmm.accession or hmm.name).split(".")[0]


def load_hmms(path) -> list:
    with pyhmmer.plan7.HMMFile(str(path)) as hf:
        return list(hf)


def _proteins(faa) -> list:
    """Digitised proteins, named by the first word of the header."""
    seqs = []
    for name, seq in read_fasta(faa):
        seq = seq.replace("*", "").upper()
        if seq:
            seqs.append(pyhmmer.easel.TextSequence(name=name.split()[0].encode(), sequence=seq)
                        .digitize(ALPHABET))
    return seqs


def _organisms(faa) -> dict[str, str]:
    out = {}
    opener = __import__("gzip").open if str(faa).endswith(".gz") else open
    with opener(faa, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                m = _ORG.search(line.strip())
                out[line[1:].split()[0]] = m.group(1) if m else ""
    return out


def screen(faa, hmms: list, outdir, evalue: float = 1e-5, cpus: int = 1,
           protein_hits: bool = False, organisms: bool = False, batch: int = 200_000,
           cutoff: str = "gathering") -> None:
    """One protein set against all families. Writes families.tsv and, with
    protein_hits, proteins.tsv (protein, family) for passing hits plus n_proteins.
    cutoff: gathering (Pfam) or trusted (TIGRFAM markers, for panel quality control)."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    org = _organisms(faa) if organisms else {}
    best: dict[str, float] = {}
    n_pass: dict[str, int] = defaultdict(int)
    pass_orgs: dict[str, set] = defaultdict(set)
    org_best: dict[tuple[str, str], float] = {}
    meta = {_acc(h): (_str(h.name), getattr(h.cutoffs, cutoff)) for h in hmms}
    pairs: list[tuple[str, str]] = []
    n_proteins = 0

    def run(block):
        for top in pyhmmer.hmmer.hmmsearch(hmms, block, cpus=cpus, E=evalue):
            acc = _acc(top.query)
            ga = meta[acc][1]
            for hit in top:
                if hit.score > best.get(acc, float("-inf")):
                    best[acc] = hit.score
                if organisms:
                    key = (acc, org.get(_str(hit.name), ""))
                    if hit.score > org_best.get(key, float("-inf")):
                        org_best[key] = hit.score
                if ga is None:
                    continue
                dom_ok = any(d.score >= ga[1] for d in hit.domains)
                if hit.score >= ga[0] and dom_ok:
                    pid = _str(hit.name)
                    n_pass[acc] += 1
                    if protein_hits:
                        pairs.append((pid, acc))
                    if organisms:
                        pass_orgs[acc].add(org.get(pid, ""))

    seqs = _proteins(faa)
    n_proteins = len(seqs)
    for i in range(0, len(seqs), batch):
        run(pyhmmer.easel.DigitalSequenceBlock(ALPHABET, seqs[i:i + batch]))

    with open(outdir / "families.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(FAMILY_COLUMNS)
        for acc in sorted(best):
            name, ga = meta[acc]
            w.writerow([acc, name, f"{ga[0]:.1f}" if ga else "NA", f"{best[acc]:.1f}", n_pass.get(acc, 0),
                        ";".join(sorted(o for o in pass_orgs.get(acc, ()) if o))])
    if organisms:
        with open(outdir / "organisms.tsv", "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["family", "organism", "best_score"])
            for (acc, o), sc in sorted(org_best.items()):
                w.writerow([acc, o, f"{sc:.1f}"])
    if protein_hits:
        with open(outdir / "proteins.tsv", "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["protein", "family"])
            w.writerows(sorted(set(pairs)))
    (outdir / "n_proteins.txt").write_text(f"{n_proteins}\n")


def _read(path) -> list[dict]:
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def candidates(bacterial_dirs: list, out) -> int:
    """Families passing in at least one bacterium, as a markers table."""
    fams: dict[str, str] = {}
    for d in bacterial_dirs:
        for r in _read(Path(d) / "families.tsv"):
            if int(r["n_passing"]) > 0:
                fams[r["family"]] = r["name"]
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["marker_id", "name", "recommendation"])
        for a in sorted(fams):
            w.writerow([a, fams[a], "candidate"])
    return len(fams)


def panel_qc(eukaryotes: dict[str, tuple[str, str]], qc_dirs: dict[str, str],
             min_markers: int = 3) -> dict[str, list[str]]:
    """Eukaryote screen dir -> core markers passing (trusted cutoffs) in its protein
    set, for genomes with at least min_markers distinct core markers: bacterial
    contamination in the panel genome itself (same rule as for the catalogue)."""
    bad = {}
    for d in eukaryotes:
        q = qc_dirs.get(d)
        if not q or not (Path(q) / "families.tsv").exists():
            continue
        markers = sorted(r["name"] for r in _read(Path(q) / "families.tsv") if int(r["n_passing"]) > 0)
        if len(markers) >= min_markers:
            bad[d] = markers
    return bad


def report(bacteria: dict[str, tuple[str, str]], eukaryotes: dict[str, tuple[str, str]],
           organelle_dirs: list, outdir, min_bacteria_fraction: float = 0.05,
           min_margin: float = 0.2, exclude_organisms: tuple[str, ...] = ("Paulinella",),
           qc_dirs: dict[str, str] | None = None, qc_min_markers: int = 3,
           rarefaction_orders: int = 20, seed: int = 1) -> dict:
    """bacteria / eukaryotes: screen dir -> (lineage, organism); qc_dirs: eukaryote
    screen dir -> its core-marker screen dir. Writes families.tsv,
    bacteria_only.tsv (markers table), coverage.tsv, panel_qc.tsv (eukaryotes left
    out as contaminated) and rarefaction.tsv (kept families after k eukaryotes)."""
    import random

    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    bad = panel_qc(eukaryotes, qc_dirs or {}, qc_min_markers)
    with open(outdir / "panel_qc.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genome", "lineage", "organism", "core_markers_passing", "excluded"])
        for d, (lineage, organism) in eukaryotes.items():
            q = (qc_dirs or {}).get(d)
            ms = (sorted(r["name"] for r in _read(Path(q) / "families.tsv") if int(r["n_passing"]) > 0)
                  if q and (Path(q) / "families.tsv").exists() else [])
            w.writerow([Path(d).name, lineage, organism, ",".join(ms), int(d in bad)])
    eukaryotes = {d: v for d, v in eukaryotes.items() if d not in bad}
    bact_pass: dict[str, int] = defaultdict(int)
    names: dict[str, str] = {}
    ga_of: dict[str, float] = {}
    for d in bacteria:
        for r in _read(Path(d) / "families.tsv"):
            names[r["family"]] = r["name"]
            if r["ga"] != "NA":
                ga_of[r["family"]] = float(r["ga"])
            if int(r["n_passing"]) > 0:
                bact_pass[r["family"]] += 1

    euk_best: dict[str, tuple[float, str]] = {}
    euk_pass: dict[str, set] = defaultdict(set)
    blocks: dict[str, set] = {}  # eukaryote -> families it passes or comes near (for the curve)
    for d, (lineage, organism) in eukaryotes.items():
        blocks[d] = set()
        for r in _read(Path(d) / "families.tsv"):
            a = r["family"]
            s = float(r["best_score"])
            if s > euk_best.get(a, (float("-inf"), ""))[0]:
                euk_best[a] = (s, f"{organism} ({lineage})")
            if int(r["n_passing"]) > 0:
                euk_pass[a].add(lineage)
            ga_a = ga_of.get(a)
            if int(r["n_passing"]) > 0 or (ga_a and s / ga_a > 1 - min_margin):
                blocks[d].add(a)

    org_best: dict[str, float] = {}
    org_pass: dict[str, set] = defaultdict(set)
    org_excluded: dict[str, set] = defaultdict(set)
    def excluded(o: str) -> bool:
        return any(x.lower() in o.lower() for x in exclude_organisms)

    for d in organelle_dirs:
        for r in _read(Path(d) / "organisms.tsv"):  # best score per family, excluded organisms left out
            if not excluded(r["organism"]):
                a = r["family"]
                org_best[a] = max(org_best.get(a, float("-inf")), float(r["best_score"]))
        for r in _read(Path(d) / "families.tsv"):
            a = r["family"]
            for o in filter(None, r["passing_organisms"].split(";")):
                if excluded(o):
                    org_excluded[a].add(o)
                else:
                    org_pass[a].add(o)

    n_bact = len(bacteria)
    rows, kept = [], []
    for a in sorted(bact_pass, key=lambda x: (-bact_pass[x], x)):
        ga = ga_of.get(a)
        fb = bact_pass[a] / n_bact if n_bact else 0.0
        e_s, e_who = euk_best.get(a, (float("-inf"), ""))
        o_s = org_best.get(a, float("-inf"))
        e_frac = e_s / ga if ga and e_s > float("-inf") else 0.0
        o_frac = o_s / ga if ga and o_s > float("-inf") else 0.0
        if euk_pass.get(a):
            why = "eukaryote"
        elif org_pass.get(a):
            why = "organelle"
        elif e_frac > 1 - min_margin or o_frac > 1 - min_margin:
            why = "near_cutoff"
        elif fb < min_bacteria_fraction:
            why = "rare_in_bacteria"
        else:
            why = "keep"
        row = {
            "family": a, "name": names.get(a, ""), "ga": f"{ga:.1f}" if ga else "NA",
            "n_bacteria": bact_pass[a], "frac_bacteria": f"{fb:.3f}",
            "eukaryote_lineages_passing": ",".join(sorted(euk_pass.get(a, ()))),
            "eukaryote_best_frac_ga": f"{e_frac:.2f}", "eukaryote_best": e_who,
            "organelle_organisms_passing": len(org_pass.get(a, ())),
            "organelle_example": sorted(org_pass.get(a, ()))[0] if org_pass.get(a) else "",
            "organelle_best_frac_ga": f"{o_frac:.2f}",
            "excluded_organelle_passing": ",".join(sorted(org_excluded.get(a, ()))),
            "decision": why,
        }
        rows.append(row)
        if why == "keep":
            kept.append(a)

    cols = list(rows[0]) if rows else ["family", "decision"]
    with open(outdir / "families.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    with open(outdir / "bacteria_only.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["marker_id", "name", "recommendation", "frac_bacteria"])
        for a in kept:
            w.writerow([a, names.get(a, ""), "bacteria_only", f"{bact_pass[a] / n_bact:.3f}"])

    # saturation curve: families that would be kept after k eukaryotes in random
    # order. A curve still falling at the full panel means more eukaryote
    # genomes would still find homologs.
    eligible = {r["family"] for r in rows
                if r["decision"] in ("keep", "eukaryote", "near_cutoff")
                and not org_pass.get(r["family"])
                and (org_best.get(r["family"], float("-inf")) / ga_of[r["family"]]
                     if ga_of.get(r["family"]) else 0.0) <= 1 - min_margin
                and bact_pass[r["family"]] / max(n_bact, 1) >= min_bacteria_fraction}
    order_keys = sorted(blocks)
    rng = random.Random(seed)
    curves = []
    for _ in range(rarefaction_orders if order_keys else 0):
        order = order_keys[:]
        rng.shuffle(order)
        left, curve = set(eligible), [len(eligible)]
        for d in order:
            left -= blocks[d]
            curve.append(len(left))
        curves.append(curve)
    with open(outdir / "rarefaction.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["n_eukaryotes", "mean_kept", "min_kept", "max_kept", "mean_lost_by_last_genome"])
        for k in range(len(order_keys) + 1):
            vals = [c[k] for c in curves] if curves else [len(eligible)]
            last = ([c[k - 1] - c[k] for c in curves] if curves and k > 0 else [0])
            w.writerow([k, f"{sum(vals) / len(vals):.1f}", min(vals), max(vals),
                        f"{sum(last) / len(last):.2f}"])

    keep = set(kept)
    cov_rows = []
    with open(outdir / "coverage.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genome", "lineage", "organism", "n_proteins", "n_with_bacteria_only_family", "fraction"])
        for d, (lineage, organism) in bacteria.items():
            n = int((Path(d) / "n_proteins.txt").read_text().strip() or 0)
            hit = {r["protein"] for r in _read(Path(d) / "proteins.tsv") if r["family"] in keep}
            f = len(hit) / n if n else 0.0
            cov_rows.append(f)
            w.writerow([Path(d).name, lineage, organism, n, len(hit), f"{f:.3f}"])
    decisions = defaultdict(int)
    for r in rows:
        decisions[r["decision"]] += 1
    cov_sorted = sorted(cov_rows)
    return {"families": len(rows), **decisions, "eukaryotes_excluded_by_qc": len(bad),
            "median_coverage": cov_sorted[len(cov_sorted) // 2] if cov_sorted else 0.0}
