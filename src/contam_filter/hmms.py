"""Select marker HMMs from a library using the curated marker table."""

from __future__ import annotations

import csv
from pathlib import Path

import pyhmmer


def marker_accessions(table: str | Path, recommendations: set[str]) -> set[str]:
    """Markers whose `recommendation` is in `recommendations`; "all" selects every marker."""
    with open(table) as fh:
        return {r["marker_id"] for r in csv.DictReader(fh, delimiter="\t")
                if "all" in recommendations or r["recommendation"] in recommendations}


def select_hmms(libraries: list[str | Path], accessions: set[str], out: str | Path) -> list[str]:
    """Write the HMMs whose accession (version ignored) is in `accessions` to `out`.
    Returns the accessions that were not found in any library."""
    wanted = {a.split(".")[0] for a in accessions}
    found: set[str] = set()
    with open(out, "wb") as fh:
        for lib in libraries:
            with pyhmmer.plan7.HMMFile(str(lib)) as hf:
                for hmm in hf:
                    key = (hmm.accession or hmm.name).split(".")[0]
                    if key in wanted and key not in found:
                        hmm.write(fh)
                        found.add(key)
    return sorted(wanted - found)
