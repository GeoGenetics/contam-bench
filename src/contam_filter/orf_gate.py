"""Fast genome gate: strict bacterial markers searched in long open reading frames.

The gate of the gated method only asks whether an assembly carries any of the
strict core markers. Bacterial genes have no introns, so they do not need gene
predictions: every stop-to-stop stretch of at least `min_codons` codons in all
six frames (a long ORF) is translated and searched with the marker HMMs at their
trusted cutoffs. This skips Prodigal's model fitting, which is most of the time
of a marker scan, and in eukaryotic DNA stop codons are frequent, so only a
small share of the sequence ends up in long ORFs.

`bench()` runs this gate and the Prodigal-based scan on the same assemblies and
reports speed and the markers each finds, to decide whether the ORF gate can
replace the scan as the catalogue's first gate.
"""

from __future__ import annotations

import csv
import sys
import time
from bisect import bisect_right
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pyhmmer

from .fasta import read_fasta_bytes
from .marker_scan import (_CODE, ALPHABET, MIN_GENE_UNIQUENESS, _marker_id,
                          _strip_version, scan, search_chunks)
from .organelles import organelle_ids

# Standard genetic code, codon index 16*b1 + 4*b2 + b3 with A=0, C=1, G=2, T=3.
CODE = "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF"
_AA = np.frombuffer(CODE.encode(), dtype=np.uint8)
_STOP = ord("*")
MIN_CODONS = 100
PACK_BP = 4_000_000     # short contigs are scanned together, up to this many bases
MAX_ORF_AA = 40_000     # longer stop-free stretches are repeat arrays ((AT)n, satellites in
                        # chromosome-level assemblies), not proteins: titin is ~35,000 aa, a
                        # marker 300-900 aa; pyhmmer refuses sequences over 100,000 residues
PROTEIN_K = 5           # k-mer size of the protein repeat check


def protein_uniqueness(prot: str, k: int = PROTEIN_K) -> float:
    """Distinct k-mers / all k-mers of a protein: ~1 for real proteins, low for the
    periodic peptides Prodigal or an ORF scan reads out of tandem repeats."""
    n = len(prot) - k + 1
    return len({prot[i:i + k] for i in range(n)}) / n if n > 0 else 0.0




def long_orfs(seq: str | bytes, min_codons: int = MIN_CODONS):
    """Yield (strand, start, end, protein) for every stop-to-stop ORF of at least
    `min_codons` codons in the six frames. start/end are 1-based on the forward
    strand; a codon with N ends an ORF; ORFs running into a contig end count."""
    raw = seq.encode() if isinstance(seq, str) else seq
    fwd = _CODE[np.frombuffer(raw.upper(), dtype=np.uint8)]
    rev = np.where(fwd < 4, 3 - fwd, 4).astype(np.uint8)[::-1]
    L = len(fwd)
    for strand, a in ((1, fwd), (-1, rev)):
        for f in range(3):
            n = (L - f) // 3
            if n < min_codons:
                continue
            c = a[f:f + 3 * n].reshape(n, 3)
            bad = (c > 3).any(axis=1)
            idx = (c[:, 0].astype(np.uint16) * 16 + c[:, 1] * 4 + c[:, 2]) & 63
            aa = _AA[idx]
            aa[bad] = _STOP
            brk = np.flatnonzero(aa == _STOP)
            starts = np.concatenate(([0], brk + 1))
            ends = np.concatenate((brk, [n]))
            for s, e in zip(starts[ends - starts >= min_codons], ends[ends - starts >= min_codons]):
                b0, b1 = f + 3 * s, f + 3 * e          # 0-based half-open on this strand
                if strand == 1:
                    start, end = b0 + 1, b1
                else:
                    start, end = L - b1 + 1, L - b0
                yield strand, int(start), int(end), aa[s:e].tobytes().decode()


def orf_gate(
    fasta: str | Path,
    hmms: list,
    assembly_report: str | Path | None = None,
    min_contig_len: int = 1000,
    min_codons: int = MIN_CODONS,
    cpus: int = 1,
    batch_residues: int = 20_000_000,
    min_orf_uniqueness: float = MIN_GENE_UNIQUENESS,
    pack_bp: int = PACK_BP,
    max_orf_aa: int = MAX_ORF_AA,
) -> tuple[dict[str, set], list[dict], dict]:
    """Search long ORFs of one assembly with marker HMMs (trusted cutoffs).
    Returns markers per contig, the hits (best marker per ORF) and counts with
    the time spent reading, finding ORFs and searching (t_read, t_orfs, t_hmm).
    Organelle contigs and contigs shorter than min_contig_len are skipped, as in
    the scan. Contigs shorter than pack_bp are joined into packs of about pack_bp
    bases, one N between neighbours, and scanned together: an N ends every ORF in
    all frames, so the ORFs are the same as per contig, without the per-contig
    setup cost that dominates assemblies of many short contigs (genome skims).
    ORFs longer than max_orf_aa residues (stop-free repeat arrays) are not
    searched and are counted in n_long_orfs. A hit on a tandem-repeat ORF (protein 5-mer uniqueness below
    min_orf_uniqueness) is dropped; only hits are checked, not every ORF."""
    if not all(h.cutoffs.trusted_available() for h in hmms):
        raise ValueError("the ORF gate needs HMMs with trusted cutoffs")
    skip = organelle_ids(assembly_report)
    skip_base = {_strip_version(s) for s in skip}
    markers: dict[str, set] = {}
    hits: list[dict] = []
    stats = {"bp": 0, "n_contigs": 0, "n_orfs": 0, "orf_residues": 0, "n_repeat_hits": 0,
             "n_long_orfs": 0,
             "t_read": 0.0, "t_orfs": 0.0, "t_hmm": 0.0}
    batch: list = []
    meta: dict[str, tuple] = {}
    residues = 0

    def flush() -> None:
        nonlocal residues
        if not batch:
            return
        t0 = time.perf_counter()
        best: dict[str, dict] = {}
        for top in search_chunks(hmms, batch, cpus, bit_cutoffs="trusted"):
            marker = _marker_id(top.query)
            for hit in top:
                if not hit.included:
                    continue
                oid = hit.name if isinstance(hit.name, str) else hit.name.decode()
                if oid not in best or hit.score > best[oid]["bitscore"]:
                    contig, strand, start, end, _ = meta[oid]
                    best[oid] = {"contig": contig, "orf": oid, "start": start, "end": end,
                                 "strand": strand, "marker": marker,
                                 "bitscore": round(hit.score, 1)}
        for oid, h in best.items():
            if min_orf_uniqueness > 0 and protein_uniqueness(meta[oid][4]) < min_orf_uniqueness:
                stats["n_repeat_hits"] += 1
                continue
            markers[h["contig"]].add(h["marker"])
            hits.append(h)
        batch.clear()
        meta.clear()
        residues = 0
        stats["t_hmm"] += time.perf_counter() - t0

    def orfs_of(pack: bytes):
        t0 = time.perf_counter()
        out = list(long_orfs(pack, min_codons))
        return out, time.perf_counter() - t0

    def collect(members, result) -> None:
        """members: (name, offset) of each contig in the pack, in order."""
        nonlocal residues
        orfs, t = result
        stats["t_orfs"] += t
        offsets = [o for _, o in members]
        counter = [0] * len(members)
        for name, _ in members:
            markers[name] = set()
        for strand, start, end, prot in orfs:
            if len(prot) > max_orf_aa:
                stats["n_long_orfs"] += 1
                continue
            k = bisect_right(offsets, start - 1) - 1
            name, off = members[k]
            counter[k] += 1
            oid = f"{name}|o{counter[k]}"
            meta[oid] = (name, strand, start - off, end - off, prot)
            batch.append(pyhmmer.easel.TextSequence(name=oid.encode(), sequence=prot).digitize(ALPHABET))
            stats["n_orfs"] += 1
            stats["orf_residues"] += len(prot)
            residues += len(prot)
        if residues >= batch_residues:
            flush()

    workers = max(1, cpus)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        pending: deque = deque()
        parts: list[bytes] = []
        members: list[tuple[str, int]] = []
        size = 0

        def submit(mem, data) -> None:
            pending.append((mem, pool.submit(orfs_of, data)))
            while len(pending) >= 2 * workers:
                m, fut = pending.popleft()
                collect(m, fut.result())

        records = read_fasta_bytes(fasta)
        while True:
            t0 = time.perf_counter()
            rec = next(records, None)
            stats["t_read"] += time.perf_counter() - t0
            if rec is None:
                break
            name, seq = rec
            if name in skip or _strip_version(name) in skip_base or len(seq) < min_contig_len:
                continue
            stats["bp"] += len(seq)
            stats["n_contigs"] += 1
            if len(seq) >= pack_bp:
                submit([(name, 0)], seq)
                continue
            members.append((name, size))
            parts.append(seq)
            size += len(seq) + 1
            if size >= pack_bp:
                submit(members, b"N".join(parts))
                parts, members, size = [], [], 0
        if members:
            submit(members, b"N".join(parts))
        while pending:
            m, fut = pending.popleft()
            collect(m, fut.result())
    flush()
    return markers, hits, stats


BENCH_COLUMNS = ["genome", "method", "bp", "seconds", "gb_per_hour", "n_units",
                 "n_markers", "markers", "n_marker_contigs", "gate_open",
                 "t_read", "t_genes", "t_hmm", "n_long_orfs", "error", "marker_contigs"]


def format_marker_contigs(per_contig: dict) -> str:
    """'contig1:TIGR00084,TIGR00635;contig7:TIGR00362' for the contigs with markers,
    sorted by contig name."""
    return ";".join(f"{c}:{','.join(sorted(m))}" for c, m in sorted(per_contig.items()) if m)
COMPARE_COLUMNS = ["genome", "same_verdict", "prodigal_markers", "orf_markers",
                   "only_prodigal", "only_orf", "contigs_only_prodigal", "contigs_only_orf"]


def read_manifest(path: str | Path) -> list[dict]:
    """Tab-separated with header genome, fasta, assembly_report (may be empty).
    Fails loudly on a header it cannot read (for example terminal control codes
    written into the file) or a manifest without rows."""
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames or reader.fieldnames[:2] != ["genome", "fasta"]:
            raise ValueError(f"{path}: header must start with genome<TAB>fasta, got "
                             f"{reader.fieldnames[:2] if reader.fieldnames else None!r}")
        rows = [r for r in reader if r.get("genome")]
    if not rows:
        raise ValueError(f"{path}: no assemblies listed")
    return rows


def bench(manifest: str | Path, hmms: list, outdir: str | Path, cpus: int = 1,
          methods: tuple = ("orf", "prodigal"), min_contig_len: int = 1000,
          min_codons: int = MIN_CODONS, gate_min_markers: int = 1) -> None:
    """Run the gate both ways on every assembly of the manifest. Writes
    bench.tsv (one row per assembly and method, written as it goes) and
    compare.tsv (markers and marker-carrying contigs found by one way only)."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rows = read_manifest(manifest)
    with open(outdir / "bench.tsv", "w", newline="") as bfh, \
            open(outdir / "compare.tsv", "w", newline="") as cfh:
        bw = csv.DictWriter(bfh, fieldnames=BENCH_COLUMNS, delimiter="\t", lineterminator="\n")
        cw = csv.DictWriter(cfh, fieldnames=COMPARE_COLUMNS, delimiter="\t", lineterminator="\n")
        bw.writeheader()
        cw.writeheader()
        for r in rows:
            report = r.get("assembly_report") or None
            found: dict[str, dict[str, set]] = {}
            for method in methods:
                print(f"gate-bench: {r['genome']} ({method})", file=sys.stderr, flush=True)
                t0 = time.perf_counter()
                tm, n_long = {}, 0
                try:
                    if method == "orf":
                        per_contig, _, st = orf_gate(r["fasta"], hmms, report, min_contig_len,
                                                     min_codons, cpus)
                        bp, units, n_long = st["bp"], st["n_orfs"], st["n_long_orfs"]
                        tm = {"t_read": st["t_read"], "t_genes": st["t_orfs"], "t_hmm": st["t_hmm"]}
                    elif method == "prodigal":
                        contigs, _ = scan(r["fasta"], hmms, report, min_contig_len, cpus=cpus,
                                          timings=tm)
                        scanned = [c for c in contigs.values() if c.status == "scanned"]
                        per_contig = {c.contig: set(c.markers) for c in scanned}
                        bp, units = sum(c.length for c in scanned), sum(c.n_genes for c in scanned)
                    else:
                        raise ValueError(f"unknown method {method}")
                except Exception as exc:   # one bad genome must not end the batch
                    print(f"gate-bench: {r['genome']} ({method}) FAILED: {exc!r}", file=sys.stderr, flush=True)
                    bw.writerow({"genome": r["genome"], "method": method,
                                 "seconds": round(time.perf_counter() - t0, 1),
                                 "error": f"{type(exc).__name__}: {exc}"[:300]})
                    bfh.flush()
                    continue
                sec = time.perf_counter() - t0
                found[method] = per_contig
                distinct = set().union(*per_contig.values()) if per_contig else set()
                bw.writerow({
                    "genome": r["genome"], "method": method, "bp": bp,
                    "seconds": round(sec, 1),
                    "gb_per_hour": round(bp / 1e9 / (sec / 3600), 2) if sec > 0 else "NA",
                    "n_units": units, "n_markers": len(distinct),
                    "markers": ",".join(sorted(distinct)),
                    "n_marker_contigs": sum(bool(m) for m in per_contig.values()),
                    "gate_open": int(len(distinct) >= gate_min_markers),
                    **{k: round(tm.get(k, 0.0), 1) for k in ("t_read", "t_genes", "t_hmm")},
                    "n_long_orfs": n_long, "error": "",
                    "marker_contigs": format_marker_contigs(per_contig),
                })
                bfh.flush()
            if {"orf", "prodigal"} <= set(found):
                p, o = found["prodigal"], found["orf"]
                pm = set().union(*p.values()) if p else set()
                om = set().union(*o.values()) if o else set()
                pc = {c for c, m in p.items() if m}
                oc = {c for c, m in o.items() if m}
                cw.writerow({
                    "genome": r["genome"],
                    "same_verdict": int((len(pm) >= gate_min_markers) == (len(om) >= gate_min_markers)),
                    "prodigal_markers": len(pm), "orf_markers": len(om),
                    "only_prodigal": ",".join(sorted(pm - om)), "only_orf": ",".join(sorted(om - pm)),
                    "contigs_only_prodigal": len(pc - oc), "contigs_only_orf": len(oc - pc),
                })
                cfh.flush()
