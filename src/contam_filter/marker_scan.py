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
With transposon HMMs (Pfam, gathering cutoffs), genes of transposable elements
are found too, and a second set of features leaves them out:
- n_te_genes, coding_density_no_te;
- strong_rbs_fraction: genes (non-transposon) with a Shine-Dalgarno motif of at
  least 4 consecutive specified bases (3-base motifs such as GGA occur by chance);
- operon features over non-transposon genes in order along the contig:
  same_strand_fraction (neighbouring genes on the same strand), tight_fraction
  (neighbours on the same strand at most 20 bp apart or overlapping, as in
  bacterial operons) and longest_strand_run (genes);
- kmer_uniqueness: distinct 16-mers / all 16-mers in the first 100 kb; close to
  1 for ordinary DNA of any GC, low for tandem repeats (satellite arrays).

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
import time
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

import pyhmmer
import pyrodigal

from .fasta import read_fasta
from .organelles import organelle_ids

ALPHABET = pyhmmer.easel.Alphabet.amino()
CONTIG_COLUMNS = ["contig", "length", "status", "gc", "n_genes", "coding_density",
                  "rbs_fraction", "mean_gene_score", "n_te_genes", "coding_density_no_te",
                  "strong_rbs_fraction", "same_strand_fraction", "tight_fraction",
                  "longest_strand_run", "kmer_uniqueness", "n_markers", "markers", "flagged",
                  "n_repeat_genes"]

TIGHT_GAP = 20          # bp; neighbours on the same strand at most this far apart count as tight
KMER = 16
KMER_WINDOW = 100_000   # k-mer uniqueness is measured on the first 100 kb of a contig
MIN_GENE_UNIQUENESS = 0.5  # genes whose own DNA has fewer distinct 16-mers are tandem
                           # repeats (satellites, microsatellites): not searched with HMMs
_CODE = np.full(256, 4, dtype=np.uint8)
for _i, _b in enumerate(b"ACGT"):
    _CODE[_b] = _i


def kmer_uniqueness(seq: str, k: int = KMER, window: int = KMER_WINDOW) -> float:
    """Distinct k-mers / all k-mers without N, on the first `window` bases."""
    a = _CODE[np.frombuffer(seq[:window].upper().encode(), dtype=np.uint8)]
    if len(a) < k:
        return 0.0
    win = np.lib.stride_tricks.sliding_window_view(a, k)
    valid = win.max(axis=1) < 4
    if not valid.any():
        return 0.0
    w = win[valid].astype(np.uint64)
    codes = (w << (np.arange(k - 1, -1, -1, dtype=np.uint64) * np.uint64(2))).sum(axis=1)
    return len(np.unique(codes)) / len(codes)


def search_chunks(hmms: list, seqs: list, cpus: int, **kwargs):
    """hmmsearch over `seqs`, yielding TopHits. pyhmmer parallelises over HMMs, so
    with fewer HMMs than threads (11 gate markers on 32 cores) most cores idle;
    then the sequences are split into chunks searched in parallel instead. Hits
    passing bit-score cutoffs are the same either way (E-values are not, as they
    depend on the number of sequences searched together)."""
    cpus = max(1, cpus)
    if cpus == 1 or len(hmms) >= cpus or len(seqs) < 2 * cpus:
        yield from pyhmmer.hmmer.hmmsearch(hmms, seqs, cpus=cpus, **kwargs)
        return
    size = -(-len(seqs) // cpus)
    chunks = [seqs[i:i + size] for i in range(0, len(seqs), size)]

    def one(chunk):
        return list(pyhmmer.hmmer.hmmsearch(hmms, chunk, cpus=1, **kwargs))

    with ThreadPoolExecutor(max_workers=len(chunks)) as pool:
        for tops in pool.map(one, chunks):
            yield from tops


def strong_motif(motif) -> bool:
    """A Prodigal RBS motif with at least 4 consecutive specified bases (e.g. AGGA,
    GGAGG), not a 3-base or gapped motif (GGA/GAG/AGG, GGxGG, 3Base/5BMM)."""
    if motif in (None, "None"):
        return False
    run = best = 0
    for ch in motif.split("/")[0]:
        run = run + 1 if ch in "ACGT" else 0
        best = max(best, run)
    return best >= 4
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
    kmer_uniqueness: float = 0.0
    n_repeat_genes: int = 0  # genes left out of the HMM search as tandem repeats
    genes: list = field(default_factory=list)  # (gene id, begin, end, strand, strong SD, length)
    n_te_genes: int = 0
    coding_density_no_te: float = 0.0
    strong_rbs_fraction: float = 0.0
    same_strand_fraction: float = 0.0
    tight_fraction: float = 0.0
    longest_strand_run: int = 0
    markers: set[str] = field(default_factory=set)

    def finish(self, te_genes: set[str]) -> None:
        """Compute the features that leave transposon genes out; frees the gene list."""
        keep = [g for g in self.genes if g[0] not in te_genes]
        self.n_te_genes = len(self.genes) - len(keep)
        self.coding_density_no_te = sum(g[5] for g in keep) / self.length if self.length else 0.0
        self.strong_rbs_fraction = sum(g[4] for g in keep) / len(keep) if keep else 0.0
        pairs = list(zip(keep, keep[1:]))
        same = [a[3] == b[3] for a, b in pairs]
        tight = [s and (b[1] - a[2] - 1) <= TIGHT_GAP for s, (a, b) in zip(same, pairs)]
        self.same_strand_fraction = sum(same) / len(pairs) if pairs else 0.0
        self.tight_fraction = sum(tight) / len(pairs) if pairs else 0.0
        run = best = 1 if keep else 0
        for s_ in same:
            run = run + 1 if s_ else 1
            best = max(best, run)
        self.longest_strand_run = best
        self.genes = []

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
    te_hmms: list | None = None,
    cutoff: str = "trusted",
    min_gene_uniqueness: float = MIN_GENE_UNIQUENESS,
    timings: dict | None = None,
) -> tuple[dict[str, ContigResult], list[dict]]:
    """Scan one assembly. Returns per-contig results and a list of marker hits
    (best marker per predicted gene). te_hmms: transposon HMMs (with gathering
    cutoffs) whose genes are left out of the *_no_te and operon features.
    cutoff: which curated bit-score cutoff of the marker HMMs decides a hit:
    "trusted" (TIGRFAM markers, TC) or "gathering" (Pfam families, GA). The
    column `tc` of hits.tsv holds the cutoff used.
    min_gene_uniqueness: a gene whose DNA has a lower k-mer uniqueness (distinct /
    all 16-mers) is a tandem repeat read through by Prodigal; it still counts in
    the gene-structure features but is not searched, since repetitive peptides can
    pass HMM cutoffs by chance. 0 searches every gene.
    timings: if a dict is given, the seconds spent reading the FASTA (t_read),
    calling genes, summed over threads (t_genes) and in the HMM search (t_hmm)
    are added to it."""
    if cutoff not in ("trusted", "gathering"):
        raise ValueError(f"unknown cutoff {cutoff}")
    skip = organelle_ids(assembly_report)
    skip_base = {_strip_version(s) for s in skip}

    def has_cut(h) -> bool:
        return getattr(h.cutoffs, f"{cutoff}_available")()

    use_tc = all(has_cut(h) for h in hmms)
    tc = {_marker_id(h): (getattr(h.cutoffs, cutoff)[0] if has_cut(h) else None) for h in hmms}
    finder = pyrodigal.GeneFinder(meta=True, mask=True)

    contigs: dict[str, ContigResult] = {}
    genes_meta: dict[str, tuple[str, int, int, int]] = {}
    hits: list[dict] = []
    batch: list = []
    te_genes: set[str] = set()
    tm = {"t_read": 0.0, "t_genes": 0.0, "t_hmm": 0.0}

    def passes(marker: str, score: float, ev: float) -> bool:
        if use_tc:
            return score >= tc[marker]
        return ev <= evalue

    def flush() -> None:
        if not batch:
            return
        t_start = time.perf_counter()
        if report_evalue is not None:
            kwargs = {"E": report_evalue}
        elif use_tc:
            kwargs = {"bit_cutoffs": cutoff}
        else:
            kwargs = {"E": evalue}
        best: dict[str, dict] = {}
        search = (search_chunks(hmms, batch, cpus, **kwargs) if "bit_cutoffs" in kwargs
                  else pyhmmer.hmmer.hmmsearch(hmms, batch, cpus=cpus, **kwargs))
        for top in search:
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
        if te_hmms:
            for top in pyhmmer.hmmer.hmmsearch(te_hmms, batch, cpus=cpus, bit_cutoffs="gathering"):
                for hit in top:
                    if hit.included:
                        te_genes.add(hit.name if isinstance(hit.name, str) else hit.name.decode())
        batch.clear()
        genes_meta.clear()
        tm["t_hmm"] += time.perf_counter() - t_start

    def call_genes(seq: str):
        t_start = time.perf_counter()
        seq = seq.upper()
        gc = seq.count("G") + seq.count("C")
        genes = finder.find_genes(seq.encode())
        uniq = ([kmer_uniqueness(seq[g.begin - 1:g.end]) for g in genes]
                if min_gene_uniqueness > 0 else None)
        return (genes, gc, gc + seq.count("A") + seq.count("T"), kmer_uniqueness(seq), uniq,
                time.perf_counter() - t_start)

    def collect(name: str, called) -> None:
        genes, res = called[0], contigs[name]
        tm["t_genes"] += called[5]
        res.gc_bp, res.acgt_bp, res.kmer_uniqueness = called[1], called[2], called[3]
        for i, gene in enumerate(genes, 1):
            glen = gene.end - gene.begin + 1
            res.n_genes += 1
            res.coding_bp += glen
            res.score_sum += gene.score
            if gene.rbs_motif not in (None, "None"):
                res.n_rbs += 1
            gid = f"{name}|g{i}"
            res.genes.append((gid, gene.begin, gene.end, gene.strand, strong_motif(gene.rbs_motif), glen))
            if called[4] is not None and called[4][i - 1] < min_gene_uniqueness:
                res.n_repeat_genes += 1
                continue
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
        records = read_fasta(fasta)
        while True:
            t_start = time.perf_counter()
            rec = next(records, None)
            tm["t_read"] += time.perf_counter() - t_start
            if rec is None:
                break
            name, seq = rec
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
    for res in contigs.values():
        res.finish(te_genes)
    if timings is not None:
        for k, v in tm.items():
            timings[k] = timings.get(k, 0.0) + v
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
                        f"{c.mean_gene_score:.1f}", c.n_te_genes, f"{c.coding_density_no_te:.3f}",
                        f"{c.strong_rbs_fraction:.3f}", f"{c.same_strand_fraction:.3f}",
                        f"{c.tight_fraction:.3f}", c.longest_strand_run,
                        f"{c.kmer_uniqueness:.4f}", len(c.markers),
                        ",".join(sorted(c.markers)), int(c.flagged), c.n_repeat_genes])
    with open(prefix / "hits.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=HIT_COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(hits, key=lambda h: (h["contig"], h["start"])))
    summary = summarise(genome, contigs, min_markers)
    with open(prefix / "genome.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerow({k: int(v) if isinstance(v, bool) else v for k, v in summary.items()})
