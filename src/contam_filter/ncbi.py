"""Pick genomes for the validation panel with the NCBI `datasets` command.

A request table lists what is wanted, one row per taxon or accession:

    group      lineage      query                    n   level      source
    bacteria   Bacillota    Bacillota                3   complete
    eukaryote  vertebrate   GCF_009914755.1          1
    eukaryote  plant        Arabidopsis thaliana     1
    eukaryote  brown_alga   Phaeophyceae             1              genbank

- query is a taxon name or an assembly accession (GCF_/GCA_).
- For taxa, `datasets summary genome taxon` is asked for all RefSeq reference
  genomes (optionally only at the given assembly level). With source
  "genbank", for lineages without a RefSeq genome, it is asked for GenBank
  assemblies instead (any, not only reference genomes). NCBI returns them
  sorted by name, so they are shuffled with a fixed seed (per taxon), and the
  first n genomes from different genera are taken. The same seed and the same
  NCBI data give the same panel.

The result is a panel table (group, lineage, accession, organism) that should be
reviewed and committed, so later runs use exactly the same genomes.
"""

from __future__ import annotations

import csv
import json
import random
import subprocess
import sys
from pathlib import Path
from typing import Callable

Runner = Callable[[list[str]], str]


def _run(cmd: list[str]) -> str:
    return subprocess.run(cmd, check=True, capture_output=True, text=True).stdout


def _summary(args: list[str], runner: Runner) -> list[dict]:
    """Genome summaries; a query NCBI rejects (unknown taxon, no genomes) gives a
    warning and no genomes instead of stopping the whole panel."""
    try:
        out = runner(["datasets", "summary", "genome", *args, "--as-json-lines"])
    except subprocess.CalledProcessError as e:
        msg = (e.stderr or "").strip().splitlines()
        print(f"warning: datasets failed for {' '.join(args[:2])}: {msg[-1] if msg else e}",
              file=sys.stderr)
        return []
    return [json.loads(line) for line in out.splitlines() if line.strip()]


def _organism(rec: dict) -> str:
    org = rec.get("organism", {})
    return org.get("organismName") or org.get("organism_name") or ""


def _genus(name: str) -> str:
    parts = name.replace("[", "").replace("]", "").split()
    if parts and parts[0] == "Candidatus" and len(parts) > 1:
        return parts[1]
    return parts[0] if parts else ""


def pick(request: str | Path, out: str | Path, limit: str = "all", seed: int = 1,
         runner: Runner = _run, exclude: set[str] | None = None,
         annotated: bool = False) -> list[dict]:
    """exclude: accessions not to pick (e.g. genomes already used to validate markers).
    annotated: only genomes with an NCBI annotation (protein set), for protein screens."""
    skip = {a.split(".")[0] for a in (exclude or set())}
    with open(request) as fh:
        wanted = list(csv.DictReader(fh, delimiter="\t"))
    rows: list[dict] = []
    for w in wanted:
        group, lineage, query = w["group"], w["lineage"], w["query"].strip()
        n = int(w.get("n") or 1)
        if query.startswith(("GCF_", "GCA_")):
            recs = _summary(["accession", query], runner)
        else:
            source = (w.get("source") or "refseq").strip().lower()
            if source == "genbank":
                args = ["taxon", query, "--assembly-source", "GenBank", "--limit", str(limit)]
            else:
                args = ["taxon", query, "--reference", "--assembly-source", "RefSeq", "--limit", str(limit)]
            if w.get("level"):
                args += ["--assembly-level", w["level"]]
            if annotated:
                args.append("--annotated")
            recs = _summary(args, runner)
            random.Random(f"{seed}:{query}").shuffle(recs)
        chosen, genera = [], set()
        for rec in recs:
            acc, org = rec.get("accession", ""), _organism(rec)
            g = _genus(org)
            if not acc or g in genera or acc.split(".")[0] in skip:
                continue
            chosen.append({"group": group, "lineage": lineage, "accession": acc, "organism": org})
            genera.add(g)
            if len(chosen) >= n:
                break
        if len(chosen) < n:
            print(f"warning: {query}: wanted {n}, found {len(chosen)}", file=sys.stderr)
        rows.extend(chosen)
    with open(out, "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=["group", "lineage", "accession", "organism"],
                            delimiter="\t", lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)
    return rows
