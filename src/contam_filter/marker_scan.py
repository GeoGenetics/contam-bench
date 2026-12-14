"""Bacterial marker-gene scan.

Principle: bacterial genes have no spliceosomal introns, so a prokaryotic gene
caller (Prodigal, via pyrodigal) recovers them accurately from any contig.
Their proteins are searched with profile HMMs of bacteria-specific marker genes
(pyhmmer). A marker hit on a contig that is not an annotated organelle sequence
is evidence of bacterial DNA.

Two reporting modes:
- default: only hits passing the cutoff are reported (trusted cutoffs when all
  HMMs have them, otherwise an E-value threshold);
- report_evalue set: every hit up to that E-value is reported, with the model's
  trusted cutoff and whether the hit passes it. Used to see how close
  non-bacterial homologs come to the cutoff (marker validation). Flags are
  still based only on hits that pass the cutoff.
"""

from __future__ import annotations

import csv
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

import pyhmmer
import pyrodigal

from .fasta import read_fasta
from .organelles import organelle_ids

ALPHABET = pyhmmer.easel.Alphabet.amino()
HIT_COLUMNS = ["contig", "gene", "start", "end", "strand", "marker", "bitscore",
               "evalue", "tc", "above_cutoff"]


@dataclass
class ContigResult:
    contig: str
    length: int
    status: str  # scanned | organelle_skipped | too_short
    n_genes: int = 0
    coding_bp: int = 0
    markers: set[str] = field(default_factory=set)

    @property
    def coding_density(self) -> float:
        return self.coding_bp / self.length if self.length else 0.0

    @property
    def flagged(self) -> bool:
        return self.status == "scanned" and bool(self.markers)


def _strip_version(acc: str) -> str:
    return acc.split(".")[0]


def _marker_id(hmm) -> str:
    return _strip_version(hmm.accession or hmm.name)


def load_hmms(path: str | Path, accessions: set[str] | None = None) -> list:
    """Load profile HMMs (plain or gzipped file), optionally keeping only the given
    accessions (versions ignored). An HMM without an accession is matched by its name."""
    keep = {_strip_version(a) for a in accessions} if accessions else None
    hmms = []
    with pyhmmer.plan7.HMMFile(str(path)) as fh:
        for hmm in fh:
            if keep is None or _marker_id(hmm) in keep:
                hmms.append(hmm)
    if not hmms:
        raise ValueError(f"no HMMs selected from {path}")
    return hmms


def _chunks(records, max_bp: int = 50_000_000, max_n: int = 512):
    """Group FASTA records into chunks for parallel gene calling."""
    chunk, bp = [], 0
    for rec in records:
        chunk.append(rec)
        bp += len(rec[1])
        if bp >= max_bp or len(chunk) >= max_n:
            yield chunk
            chunk, bp = [], 0
    if chunk:
        yield chunk


def scan(
    fasta: str | Path,
    hmms: list,
    assembly_report: str | Path | None = None,
    min_contig_len: int = 1000,
    evalue: float = 1e-10,
    batch_proteins: int = 200_000,
    cpus: int = 1,
    report_evalue: float | None = None,
) -> tuple[dict[str, ContigResult], list[dict]]:
    """Scan one assembly. Returns per-contig results and a list of marker hits
    (best marker per predicted gene)."""
    skip = organelle_ids(assembly_report)
    skip_base = {_strip_version(s) for s in skip}
    use_tc = all(h.cutoffs.trusted_available() for h in hmms)
    tc = {_marker_id(h): (h.cutoffs.trusted[0] if h.cutoffs.trusted_available() else None) for h in hmms}
    finder = pyrodigal.GeneFinder(meta=True, mask=True)

    contigs: dict[str, ContigResult] = {}
    genes_meta: dict[str, tuple[str, int, int, int]] = {}
    hits: list[dict] = []
    batch: list = []

    def passes(marker: str, score: float, ev: float) -> bool:
        if use_tc:
            return score >= tc[marker]
        return ev <= evalue

    def flush() -> None:
        if not batch:
            return
        if report_evalue is not None:
            kwargs = {"E": report_evalue}
        elif use_tc:
            kwargs = {"bit_cutoffs": "trusted"}
        else:
            kwargs = {"E": evalue}
        best: dict[str, dict] = {}
        for top in pyhmmer.hmmer.hmmsearch(hmms, batch, cpus=cpus, **kwargs):
            marker = _marker_id(top.query)
            for hit in top:
                if not hit.included:
                    continue
                gid = hit.name if isinstance(hit.name, str) else hit.name.decode()
                ok = True if report_evalue is None else passes(marker, hit.score, hit.evalue)
                rank = (ok, hit.score)
                if gid not in best or rank > best[gid]["_rank"]:
                    contig, start, end, strand = genes_meta[gid]
                    best[gid] = {
                        "contig": contig, "gene": gid, "start": start, "end": end,
                        "strand": strand, "marker": marker,
                        "bitscore": round(hit.score, 1), "evalue": f"{hit.evalue:.2e}",
                        "tc": "" if tc[marker] is None else round(tc[marker], 2),
                        "above_cutoff": int(ok), "_rank": rank,
                    }
        for h in best.values():
            h.pop("_rank")
            if h["above_cutoff"]:
                contigs[h["contig"]].markers.add(h["marker"])
            hits.append(h)
        batch.clear()
        genes_meta.clear()

    def call_genes(seq: str):
        return finder.find_genes(seq.upper().encode())

    with ThreadPoolExecutor(max_workers=max(1, cpus)) as pool:
        for chunk in _chunks(read_fasta(fasta)):
            todo = []
            for name, seq in chunk:
                res = ContigResult(contig=name, length=len(seq), status="scanned")
                contigs[name] = res
                if name in skip or _strip_version(name) in skip_base:
                    res.status = "organelle_skipped"
                elif len(seq) < min_contig_len:
                    res.status = "too_short"
                else:
                    todo.append((name, seq))
            for (name, _), genes in zip(todo, pool.map(call_genes, [s for _, s in todo])):
                res = contigs[name]
                for i, gene in enumerate(genes, 1):
                    res.n_genes += 1
                    res.coding_bp += gene.end - gene.begin + 1
                    gid = f"{name}|g{i}"
                    genes_meta[gid] = (name, gene.begin, gene.end, gene.strand)
                    prot = gene.translate().rstrip("*")
                    batch.append(pyhmmer.easel.TextSequence(name=gid.encode(), sequence=prot).digitize(ALPHABET))
                if len(batch) >= batch_proteins:
                    flush()
    flush()
    return contigs, hits


def summarise(genome: str, contigs: dict[str, ContigResult], min_markers: int) -> dict:
    scanned = [c for c in contigs.values() if c.status == "scanned"]
    flagged = [c for c in scanned if c.flagged]
    distinct = set().union(*(c.markers for c in flagged)) if flagged else set()
    return {
        "genome": genome,
        "n_contigs": len(contigs),
        "n_scanned": len(scanned),
        "n_organelle_skipped": sum(c.status == "organelle_skipped" for c in contigs.values()),
        "n_too_short": sum(c.status == "too_short" for c in contigs.values()),
        "n_distinct_markers": len(distinct),
        "n_flagged_contigs": len(flagged),
        "flagged_bp": sum(c.length for c in flagged),
        "genome_flagged": len(distinct) >= min_markers,
    }


def write_outputs(prefix: str | Path, genome: str, contigs, hits, min_markers: int) -> None:
    prefix = Path(prefix)
    prefix.mkdir(parents=True, exist_ok=True)
    with open(prefix / "contigs.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["contig", "length", "status", "n_genes", "coding_density",
                    "n_markers", "markers", "flagged"])
        for c in contigs.values():
            w.writerow([c.contig, c.length, c.status, c.n_genes, f"{c.coding_density:.3f}",
                        len(c.markers), ",".join(sorted(c.markers)), int(c.flagged)])
    with open(prefix / "hits.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=HIT_COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(hits, key=lambda h: (h["contig"], h["start"])))
    summary = summarise(genome, contigs, min_markers)
    with open(prefix / "genome.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerow({k: int(v) if isinstance(v, bool) else v for k, v in summary.items()})
