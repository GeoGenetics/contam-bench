"""Read organelle labels from NCBI assembly reports (*_assembly_report.txt)."""

from __future__ import annotations

from pathlib import Path

# Values of the "Assigned-Molecule-Location/Type" column that mark organelle sequences.
ORGANELLE_TYPES = {
    "mitochondrion",
    "chloroplast",
    "plastid",
    "apicoplast",
    "kinetoplast",
    "cyanelle",
    "chromatophore",
}

ACCESSION_COLUMNS = ("Sequence-Name", "GenBank-Accn", "RefSeq-Accn")


def organelle_ids(report: str | Path | None) -> set[str]:
    """Return every sequence identifier (name, GenBank and RefSeq accession) of
    organelle sequences in an NCBI assembly report. Returns an empty set for None."""
    if report is None or str(report) in ("", "None"):
        return set()
    header: list[str] | None = None
    ids: set[str] = set()
    with open(report) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("#"):
                cols = line.lstrip("# ").split("\t")
                if cols and cols[0] == "Sequence-Name":
                    header = cols
                continue
            if not line or header is None:
                continue
            row = dict(zip(header, line.split("\t")))
            loc = row.get("Assigned-Molecule-Location/Type", "").strip().lower()
            if loc in ORGANELLE_TYPES:
                for col in ACCESSION_COLUMNS:
                    val = row.get(col, "").strip()
                    if val and val != "na":
                        ids.add(val)
    return ids
