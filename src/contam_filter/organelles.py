"""Read organelle labels from NCBI sequence reports.

Two formats are supported:
- `*_assembly_report.txt` from the NCBI FTP site (tab-separated, `#` header);
- `sequence_report.jsonl` from the NCBI `datasets` command (JSON lines).
Both mark each sequence with an assigned molecule location type, e.g.
"Chromosome", "Mitochondrion" or "Chloroplast".
"""

from __future__ import annotations

import json
from pathlib import Path

# Location types that mark organelle sequences (compared in lower case).
ORGANELLE_TYPES = {
    "mitochondrion",
    "chloroplast",
    "plastid",
    "apicoplast",
    "kinetoplast",
    "cyanelle",
    "chromatophore",
}

# Columns (assembly report) and keys (sequence report) holding sequence identifiers.
TXT_ID_COLUMNS = ("Sequence-Name", "GenBank-Accn", "RefSeq-Accn")
JSON_ID_KEYS = ("sequenceName", "genbankAccession", "refseqAccession")


def _ids_from_txt(fh) -> set[str]:
    header: list[str] | None = None
    ids: set[str] = set()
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
        if row.get("Assigned-Molecule-Location/Type", "").strip().lower() in ORGANELLE_TYPES:
            ids.update(row.get(c, "").strip() for c in TXT_ID_COLUMNS)
    return ids


def _ids_from_jsonl(fh) -> set[str]:
    ids: set[str] = set()
    for line in fh:
        line = line.strip()
        if not line:
            continue
        rec = json.loads(line)
        if str(rec.get("assignedMoleculeLocationType", "")).strip().lower() in ORGANELLE_TYPES:
            ids.update(str(rec.get(k, "")).strip() for k in JSON_ID_KEYS)
    return ids


def organelle_ids(report: str | Path | None) -> set[str]:
    """Return every identifier (sequence name, GenBank and RefSeq accession) of the
    organelle sequences in an NCBI report. Returns an empty set for None or ""."""
    if report is None or str(report) in ("", "None"):
        return set()
    with open(report) as fh:
        first = ""
        for first in fh:
            if first.strip():
                break
        fh.seek(0)
        ids = _ids_from_jsonl(fh) if first.lstrip().startswith("{") else _ids_from_txt(fh)
    return {i for i in ids if i and i.lower() != "na"}
