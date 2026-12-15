"""Marker validation report.

Summarises marker-scan results (run with all hits reported) over three groups:
- bacteria: one genome per scan; measures sensitivity;
- organelle: organelle genome collections; each FASTA record is one genome;
- eukaryote: clean nuclear genomes (organelle contigs skipped), with a lineage.

For every marker it reports sensitivity in bacteria, hits in organelle genomes,
the highest nuclear eukaryotic score per lineage relative to the trusted cutoff,
and a suggested recommendation.
"""

from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

from .marker_scan import load_hmms, _marker_id

GROUPS = ("bacteria", "organelle", "eukaryote")


def _read(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _f(x):
    return None if x in ("", None) else float(x)


def build_report(manifest: str | Path, hmms_path: str | Path, markers_table: str | Path | None = None,
                 min_sensitivity: float = 0.95, min_margin: float = 0.2,
                 exclude_organelles: set[str] | None = None):
    """manifest: TSV with columns group, lineage, genome, hits, contigs (and
    optionally organism). exclude_organelles: organelle records (accessions)
    whose hits are reported separately and do not count against markers, e.g.
    the Paulinella chromatophore, which still carries most bacterial genes.
    Returns (marker rows, long-format hit rows, bacteria presence rows)."""
    exclude = {e.split(".")[0] for e in (exclude_organelles or set())}
    hmms = load_hmms(hmms_path)
    tc = {_marker_id(h): (h.cutoffs.trusted[0] if h.cutoffs.trusted_available() else None) for h in hmms}
    info = {}
    if markers_table:
        info = {r["marker_id"]: r for r in _read(markers_table)}

    n_bact = 0
    n_org_records = 0
    bact_hit = defaultdict(set)             # marker -> genomes with a passing hit
    bact_best = defaultdict(dict)           # marker -> genome -> best score
    org_hit = defaultdict(set)              # marker -> organelle records with a passing hit
    org_hit_excl = defaultdict(set)         # marker -> excluded records with a passing hit
    bact_names = {}                         # genome -> organism (for the presence table)
    org_best = defaultdict(float)           # marker -> best score in any organelle record
    euk_best = defaultdict(dict)            # marker -> lineage -> best score
    euk_above = defaultdict(set)            # marker -> lineages with a passing hit
    long_rows = []

    for m in _read(manifest):
        group, lineage, genome = m["group"], m.get("lineage", ""), m["genome"]
        if group not in GROUPS:
            raise ValueError(f"unknown group {group!r} in manifest")
        if group == "bacteria":
            n_bact += 1
            bact_names[genome] = m.get("organism", "")
        elif group == "organelle":
            n_org_records += sum(r["status"] == "scanned" for r in _read(m["contigs"]))
        for h in _read(m["hits"]):
            mk, score, ok = h["marker"], float(h["bitscore"]), h["above_cutoff"] == "1"
            long_rows.append({"group": group, "lineage": lineage, "genome": genome, **h})
            if group == "bacteria":
                bact_best[mk][genome] = max(score, bact_best[mk].get(genome, float("-inf")))
                if ok:
                    bact_hit[mk].add(genome)
            elif group == "organelle":
                if h["contig"].split(".")[0] in exclude:
                    if ok:
                        org_hit_excl[mk].add(h["contig"])
                    continue
                org_best[mk] = max(org_best[mk], score)
                if ok:
                    org_hit[mk].add(h["contig"])
            else:
                euk_best[mk][lineage] = max(score, euk_best[mk].get(lineage, float("-inf")))
                if ok:
                    euk_above[mk].add(lineage)

    rows = []
    for mk in sorted(tc):
        t = tc[mk]
        sens = len(bact_hit[mk]) / n_bact if n_bact else None
        hit_scores = [s for g, s in bact_best[mk].items() if g in bact_hit[mk]]
        euk = euk_best[mk]
        euk_max_lineage = max(euk, key=euk.get) if euk else ""
        euk_max = euk[euk_max_lineage] if euk else None
        margin = (t - euk_max) / t if (t and euk_max is not None) else None
        above = sorted(euk_above[mk])

        if org_hit[mk]:
            suggestion, reason = "drop", f"passes cutoff in {len(org_hit[mk])} organelle genomes"
        elif len(above) >= 2:
            suggestion, reason = "drop", "passes cutoff in eukaryotes: " + ",".join(above)
        elif len(above) == 1:
            suggestion, reason = f"lineage_specific:{above[0]}", f"passes cutoff only in {above[0]}"
        elif sens is not None and sens < min_sensitivity:
            suggestion, reason = "low_sensitivity", f"found in {len(bact_hit[mk])}/{n_bact} bacteria"
        elif margin is not None and margin < min_margin:
            suggestion, reason = "check", f"eukaryotic homolog within {margin:.0%} of cutoff ({euk_max_lineage})"
        else:
            suggestion, reason = "keep", ""

        rows.append({
            "marker_id": mk,
            "gene": info.get(mk, {}).get("gene", ""),
            "current": info.get(mk, {}).get("recommendation", ""),
            "suggested": suggestion,
            "reason": reason,
            "tc": "" if t is None else round(t, 2),
            "bacteria_genomes": n_bact,
            "bacteria_hit": len(bact_hit[mk]),
            "sensitivity": "" if sens is None else round(sens, 3),
            "bacteria_min_score": round(min(hit_scores), 1) if hit_scores else "",
            "organelle_records": n_org_records,
            "organelle_hit": len(org_hit[mk]),
            "organelle_best_score": round(org_best[mk], 1) if mk in org_best else "",
            "organelle_examples": ",".join(sorted(org_hit[mk])[:3]),
            "excluded_organelle_hit": ",".join(sorted(org_hit_excl[mk])),
            "bacteria_missing": ",".join(sorted(g for g in bact_names if g not in bact_hit[mk])),
            "eukaryote_lineages_above": ",".join(above),
            "eukaryote_max_score": "" if euk_max is None else round(euk_max, 1),
            "eukaryote_max_lineage": euk_max_lineage,
            "eukaryote_margin": "" if margin is None else round(margin, 3),
        })
    presence = []
    for g in sorted(bact_names):
        row = {"genome": g, "organism": bact_names[g]}
        row.update({mk: int(g in bact_hit[mk]) for mk in sorted(tc)})
        row["markers_found"] = sum(row[mk] for mk in sorted(tc))
        presence.append(row)
    return rows, long_rows, presence


def write_tsv(rows: list[dict], path: str | Path, columns: list[str] | None = None) -> None:
    columns = columns or (list(rows[0]) if rows else [])
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=columns, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
