"""Bacterial marker-gene scan.

Principle: bacterial genes have no spliceosomal introns, so a prokaryotic gene
caller (Prodigal, via pyrodigal) recovers them accurately from any contig.
Their proteins are searched with profile HMMs of bacteria-specific marker genes
(pyhmmer). A marker hit on a contig that is not an annotated organelle sequence
is evidence of bacterial DNA.

The same gene calls also give per-contig gene-structure features, written to
contigs.tsv for the gene_structure method (see gene_structure.py):
- coding_density: fraction of the contig covered by predicted genes;
- rbs_fraction: fraction of genes with a Shine-Dalgarno ribosome-binding motif;
- mean_gene_score: mean Prodigal gene score;
- gc: GC fraction of the contig.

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
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

import pyhmmer
import pyrodigal

from .fasta import read_fasta
from .organelles import organelle_ids

ALPHABET = pyhmmer.easel.Alphabet.amino()
CONTIG_COLUMNS = ["contig", "length", "status", "gc", "n_genes", "coding_density",
                  "rbs_fraction", "mean_gene_score", "n_markers", "markers", "flagged"]
HIT_COLUMNS = ["contig", "gene", "start", "end", "strand", "marker", "bitscore",
               "evalue", "tc", "above_cutoff"]


@dataclass
class ContigResult:
    contig: str
    length: int
    status: str  # scanned | organelle_skipped | too_short
    n_genes: int = 0
    coding_bp: int = 0
    n_rbs: int = 0          # genes with a Shine-Dalgarno motif
    score_sum: float = 0.0  # sum of Prodigal gene scores
    gc_bp: int = 0
    acgt_bp: int = 0
    markers: set[str] = field(default_factory=set)

    @property
    def coding_density(self) -> float:
        return self.coding_bp / self.length if self.length else 0.0

    @property
    def rbs_fraction(self) -> float:
        return self.n_rbs / self.n_genes if self.n_genes else 0.0

    @property
    def mean_gene_score(self) -> float:
        return self.score_sum / self.n_genes if self.n_genes else 0.0

    @property
    def gc(self) -> float:
        return self.gc_bp / self.acgt_bp if self.acgt_bp else 0.0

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
        seq = seq.upper()
        gc = seq.count("G") + seq.count("C")
        return finder.find_genes(seq.encode()), gc, gc + seq.count("A") + seq.count("T")

    def collect(name: str, called) -> None:
        genes, res = called[0], contigs[name]
        res.gc_bp, res.acgt_bp = called[1], called[2]
        for i, gene in enumerate(genes, 1):
            res.n_genes += 1
            res.coding_bp += gene.end - gene.begin + 1
            res.score_sum += gene.score
            if gene.rbs_motif not in (None, "None"):
                res.n_rbs += 1
            gid = f"{name}|g{i}"
            genes_meta[gid] = (name, gene.begin, gene.end, gene.strand)
            prot = gene.translate().rstrip("*")
            batch.append(pyhmmer.easel.TextSequence(name=gid.encode(), sequence=prot).digitize(ALPHABET))
        if len(batch) >= batch_proteins:
            flush()

    # Contigs are submitted one by one, with at most 2 x cpus in flight, so every
    # thread stays busy even when a genome consists of a few very large chromosomes.
    workers = max(1, cpus)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        pending: deque = deque()
        for name, seq in read_fasta(fasta):
            res = ContigResult(contig=name, length=len(seq), status="scanned")
            contigs[name] = res
            if name in skip or _strip_version(name) in skip_base:
                res.status = "organelle_skipped"
                continue
            if len(seq) < min_contig_len:
                res.status = "too_short"
                continue
            pending.append((name, pool.submit(call_genes, seq)))
            while len(pending) >= 2 * workers:
                n, fut = pending.popleft()
                collect(n, fut.result())
        while pending:
            n, fut = pending.popleft()
            collect(n, fut.result())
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
        w.writerow(CONTIG_COLUMNS)
        for c in contigs.values():
            w.writerow([c.contig, c.length, c.status, f"{c.gc:.3f}", c.n_genes,
                        f"{c.coding_density:.3f}", f"{c.rbs_fraction:.3f}",
                        f"{c.mean_gene_score:.1f}", len(c.markers),
                        ",".join(sorted(c.markers)), int(c.flagged)])
    with open(prefix / "hits.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=HIT_COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(hits, key=lambda h: (h["contig"], h["start"])))
    summary = summarise(genome, contigs, min_markers)
    with open(prefix / "genome.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerow({k: int(v) if isinstance(v, bool) else v for k, v in summary.items()})
