"""Command-line interface: contam-filter <command>."""

from __future__ import annotations

import argparse
import sys

from . import __version__


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(prog="contam-filter", description=__doc__)
    p.add_argument("--version", action="version", version=__version__)
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("scan", help="bacterial marker-gene scan of one assembly")
    s.add_argument("fasta")
    s.add_argument("--hmms", required=True, help="HMM file with marker profiles")
    s.add_argument("--markers-table", help="curated table; restricts HMMs to --recommendation")
    s.add_argument("--recommendation", nargs="+", default=["keep"])
    s.add_argument("--assembly-report", help="NCBI *_assembly_report.txt (organelle labels)")
    s.add_argument("--genome", help="genome name for the summary (default: FASTA file name)")
    s.add_argument("--min-contig-len", type=int, default=1000)
    s.add_argument("--min-markers", type=int, default=3, help="distinct markers to flag a genome")
    s.add_argument("--evalue", type=float, default=1e-10, help="used only if HMMs lack trusted cutoffs")
    s.add_argument("--cpus", type=int, default=1)
    s.add_argument("-o", "--outdir", required=True)

    k = sub.add_parser("spikein", help="add bacterial fragments to a eukaryotic assembly")
    k.add_argument("eukaryote")
    k.add_argument("contaminants", nargs="+")
    k.add_argument("--fraction", type=float, required=True)
    k.add_argument("--seed", type=int, default=1)
    k.add_argument("--median-len", type=int, default=5000)
    k.add_argument("--sigma", type=float, default=0.8)
    k.add_argument("--min-len", type=int, default=1000)
    k.add_argument("--out-fasta", required=True)
    k.add_argument("--out-truth", required=True)

    e = sub.add_parser("evaluate", help="score per-contig flags against a truth table")
    e.add_argument("--truth", required=True)
    e.add_argument("--contigs", required=True)
    e.add_argument("--testset", required=True)
    e.add_argument("--method", required=True)
    e.add_argument("-o", "--out", required=True)

    h = sub.add_parser("select-hmms", help="extract marker HMMs from HMM libraries")
    h.add_argument("libraries", nargs="+")
    h.add_argument("--markers-table", required=True)
    h.add_argument("--recommendation", nargs="+", default=["keep"])
    h.add_argument("-o", "--out", required=True)

    a = p.parse_args(argv)

    if a.cmd == "scan":
        from pathlib import Path
        from .hmms import marker_accessions
        from .marker_scan import load_hmms, scan, write_outputs
        acc = marker_accessions(a.markers_table, set(a.recommendation)) if a.markers_table else None
        hmms = load_hmms(a.hmms, acc)
        contigs, hits = scan(a.fasta, hmms, a.assembly_report, a.min_contig_len, a.evalue, cpus=a.cpus)
        write_outputs(a.outdir, a.genome or Path(a.fasta).name, contigs, hits, a.min_markers)
    elif a.cmd == "spikein":
        from .spikein import spike_in
        spike_in(a.eukaryote, a.contaminants, a.out_fasta, a.out_truth, a.fraction,
                 a.seed, a.median_len, a.sigma, a.min_len)
    elif a.cmd == "evaluate":
        from .evaluate import evaluate, write_row
        write_row(evaluate(a.truth, a.contigs, a.testset, a.method), a.out)
    elif a.cmd == "select-hmms":
        from .hmms import marker_accessions, select_hmms
        missing = select_hmms(a.libraries, marker_accessions(a.markers_table, set(a.recommendation)), a.out)
        if missing:
            print("not found in libraries: " + " ".join(missing), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
