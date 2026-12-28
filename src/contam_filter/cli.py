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
    s.add_argument("--recommendation", nargs="+", default=["core"],
                   help="marker tiers to use from --markers-table (core, extended, drop, all)")
    s.add_argument("--assembly-report", help="NCBI *_assembly_report.txt (organelle labels)")
    s.add_argument("--genome", help="genome name for the summary (default: FASTA file name)")
    s.add_argument("--min-contig-len", type=int, default=1000)
    s.add_argument("--min-markers", type=int, default=3, help="distinct markers to flag a genome")
    s.add_argument("--evalue", type=float, default=1e-10, help="used only if HMMs lack trusted cutoffs")
    s.add_argument("--report-evalue", type=float,
                   help="report every hit up to this E-value, with the trusted cutoff "
                        "(for marker validation); flags still use the cutoff")
    s.add_argument("--cutoff", choices=["trusted", "gathering"], default="trusted",
                   help="HMM cutoff deciding a hit: trusted (TIGRFAM markers) or gathering (Pfam families)")
    s.add_argument("--transposon-hmms",
                   help="Pfam HMMs of transposable elements (gathering cutoffs); their genes are "
                        "left out of the *_no_te and operon features")
    s.add_argument("--min-gene-uniqueness", type=float, default=0.5,
                   help="genes whose DNA has a lower 16-mer uniqueness are tandem repeats "
                        "and are not searched (0 = search all genes)")
    s.add_argument("--cpus", type=int, default=1)
    s.add_argument("-o", "--outdir", required=True)

    u = sub.add_parser("human-scan", help="align contigs to the human genome (not for primates)")
    u.add_argument("fasta")
    u.add_argument("--reference", required=True, help="human T2T genome: FASTA or minimap2 index (.mmi)")
    u.add_argument("--preset", default="asm10", help="minimap2 preset (default asm10)")
    u.add_argument("--min-identity", type=float, default=0.95)
    u.add_argument("--min-coverage", type=float, default=0.5, help="fraction of a contig that must align")
    u.add_argument("--max-contig-len", type=int, default=0, help="only screen contigs up to this length (0 = all)")
    u.add_argument("--genome", help="genome name for the summary (default: FASTA file name)")
    u.add_argument("--cpus", type=int, default=1)
    u.add_argument("-o", "--outdir", required=True)

    x = sub.add_parser("index-reference", help="build a minimap2 index (.mmi) once")
    x.add_argument("reference")
    x.add_argument("-o", "--out", required=True)
    x.add_argument("--preset", default="asm10")
    x.add_argument("--cpus", type=int, default=3)

    k = sub.add_parser("spikein", help="add bacterial fragments to a eukaryotic assembly")
    k.add_argument("eukaryote")
    k.add_argument("contaminants", nargs="+")
    k.add_argument("--fraction", type=float, required=True)
    k.add_argument("--seed", type=int, default=1)
    k.add_argument("--median-len", type=int, default=5000)
    k.add_argument("--sigma", type=float, default=0.8)
    k.add_argument("--min-len", type=int, default=1000)
    k.add_argument("--fragment-host", action="store_true",
                   help="cut the host assembly into pieces with the same length distribution")
    k.add_argument("--assembly-report", help="host sequence report; organelles are kept whole")
    k.add_argument("--out-fasta", required=True)
    k.add_argument("--out-truth", required=True)

    gb = sub.add_parser("gate-bench", help="speed and agreement of the ORF gate vs the Prodigal scan")
    gb.add_argument("manifest", help="TSV: genome, fasta, assembly_report (may be empty)")
    gb.add_argument("--hmms", required=True, help="HMM file or library with the gate markers")
    gb.add_argument("--markers-table", help="curated table; restricts HMMs to --recommendation")
    gb.add_argument("--recommendation", nargs="+", default=["qc"])
    gb.add_argument("--methods", nargs="+", choices=["orf", "prodigal"], default=["orf", "prodigal"])
    gb.add_argument("--min-codons", type=int, default=100)
    gb.add_argument("--min-contig-len", type=int, default=1000)
    gb.add_argument("--cpus", type=int, default=1)
    gb.add_argument("-o", "--outdir", required=True)

    dc = sub.add_parser("detection-curve",
                        help="gate sensitivity against contaminant contig length (spike-in)")
    dc.add_argument("host", help="clean host assembly (FASTA)")
    dc.add_argument("--bacteria", nargs="+", required=True, help="bacterial genome FASTAs")
    dc.add_argument("--hmms", required=True)
    dc.add_argument("--markers-table")
    dc.add_argument("--recommendation", nargs="+", default=["qc"])
    dc.add_argument("--lengths", nargs="+", type=int, default=[500, 1000, 2000, 3000, 5000, 10000])
    dc.add_argument("--fractions", nargs="+", type=float, default=[0.005, 0.01, 0.02, 0.05])
    dc.add_argument("--seeds", nargs="+", type=int, default=[1, 2, 3])
    dc.add_argument("--per-replicate", type=int, default=5, help="bacteria drawn per seed")
    dc.add_argument("--sigma", type=float, default=0.5)
    dc.add_argument("--min-contig-len", type=int, default=300)
    dc.add_argument("--host-report", help="host assembly report (organelles skipped)")
    dc.add_argument("--cpus", type=int, default=1)
    dc.add_argument("-o", "--outdir", required=True)

    lp = sub.add_parser("length-profile",
                        help="N50, N90 and fraction of bases in contigs >= L, per assembly")
    lp.add_argument("manifest", help="TSV: genome, fasta (as for gate-bench)")
    lp.add_argument("--cutoffs", nargs="+", type=int, default=[500, 1000, 2000, 3000, 5000, 10000])
    lp.add_argument("-o", "--out", required=True)

    cr = sub.add_parser("contig-report",
                        help="length, GC, coding density and free/integrant class of marker contigs")
    cr.add_argument("fasta")
    cr.add_argument("--contigs", nargs="+", help="contig IDs (default: contigs with gate markers)")
    cr.add_argument("--marker-contigs", help="the marker_contigs value of a bench.tsv row")
    cr.add_argument("--hmms", help="marker HMMs, to find marker contigs with the gate")
    cr.add_argument("--markers-table")
    cr.add_argument("--recommendation", nargs="+", default=["qc"])
    cr.add_argument("--min-contig-len", type=int, default=300)
    cr.add_argument("--window", type=int, default=5000)
    cr.add_argument("--cpus", type=int, default=1)
    cr.add_argument("-o", "--out", required=True)

    e = sub.add_parser("evaluate", help="score per-contig flags against a truth table")
    e.add_argument("--truth", required=True)
    e.add_argument("--contigs", required=True)
    e.add_argument("--testset", required=True)
    e.add_argument("--method", required=True)
    e.add_argument("-o", "--out", required=True)

    h = sub.add_parser("select-hmms", help="extract marker HMMs from HMM libraries")
    h.add_argument("libraries", nargs="+")
    h.add_argument("--markers-table", required=True)
    h.add_argument("--recommendation", nargs="+", default=["core"],
                   help="marker tiers to extract (core, extended, drop, all)")
    h.add_argument("-o", "--out", required=True)

    v = sub.add_parser("validate-report", help="per-marker validation table from scans")
    v.add_argument("--manifest", required=True, help="TSV: group, lineage, genome, hits, contigs")
    v.add_argument("--hmms", required=True, help="the HMM file used for the scans")
    v.add_argument("--markers-table", help="curated table, for gene names and curated calls")
    v.add_argument("--min-sensitivity", type=float, default=0.95)
    v.add_argument("--min-margin", type=float, default=0.2)
    v.add_argument("-o", "--out", required=True)
    v.add_argument("--hits-out", help="also write all hits in one long table")
    v.add_argument("--presence-out", help="also write a bacteria x marker presence table")
    v.add_argument("--exclude-organelle", nargs="*", default=[],
                   help="organelle records whose hits do not count against markers")

    g = sub.add_parser("pick-genomes", help="choose panel genomes with NCBI datasets")
    g.add_argument("request", help="TSV: group, lineage, query, n, level")
    g.add_argument("-o", "--out", required=True)
    g.add_argument("--limit", default="all", help="summaries fetched per taxon (default: all)")
    g.add_argument("--seed", type=int, default=1, help="seed for the random choice within a taxon")
    g.add_argument("--exclude", nargs="*", default=[],
                   help="panel tables (with an accession column) whose genomes must not be picked")
    g.add_argument("--annotated", action="store_true",
                   help="only genomes with an NCBI annotation (protein set)")

    c = sub.add_parser("gene-structure", help="flag contigs by gene structure (from scan contigs.tsv)")
    c.add_argument("contigs", help="contigs.tsv written by scan")
    c.add_argument("--genome", required=True)
    c.add_argument("--min-genes", type=int, default=3)
    c.add_argument("--min-coding-density", type=float, default=0.7)
    c.add_argument("--min-rbs-fraction", type=float, default=0.3)
    c.add_argument("--mode", choices=["structure", "either"], default="structure",
                   help="structure alone, or marker OR structure")
    c.add_argument("-o", "--outdir", required=True)

    f = sub.add_parser("feature-report", help="gene-structure features vs truth; threshold grid")
    f.add_argument("--pairs", nargs="+", required=True,
                   help="testset:truth.tsv:contigs.tsv, one per test assembly")
    f.add_argument("-o", "--outdir", required=True)

    d = sub.add_parser("diagnose", help="Pfam domains on a method's false-positive host contigs")
    d.add_argument("fasta", help="test assembly")
    d.add_argument("--method-contigs", required=True, help="contigs.tsv of the method (with flagged)")
    d.add_argument("--truth", required=True)
    d.add_argument("--pfam", required=True, help="Pfam-A.hmm(.gz)")
    d.add_argument("-n", type=int, default=1000, help="contigs sampled per group")
    d.add_argument("--seed", type=int, default=1)
    d.add_argument("--min-genes", type=int, default=3)
    d.add_argument("--min-coding-density", type=float, default=0.7)
    d.add_argument("--min-rbs-fraction", type=float, default=0.3)
    d.add_argument("--cpus", type=int, default=1)
    d.add_argument("-o", "--outdir", required=True)

    fs = sub.add_parser("family-screen", help="one protein set against a family library (Pfam)")
    fs.add_argument("faa", help="protein FASTA (.gz allowed)")
    fs.add_argument("--hmms", required=True)
    fs.add_argument("--evalue", type=float, default=1e-5,
                    help="report hits down to this E-value, also below the gathering cutoff")
    fs.add_argument("--protein-hits", action="store_true", help="list passing protein-family pairs")
    fs.add_argument("--organisms", action="store_true",
                    help="record organisms of passing proteins ([Organism] in headers)")
    fs.add_argument("--cutoff", choices=["gathering", "trusted"], default="gathering")
    fs.add_argument("--cpus", type=int, default=1)
    fs.add_argument("-o", "--outdir", required=True)

    fc = sub.add_parser("family-candidates", help="families passing in at least one bacterium")
    fc.add_argument("screens", nargs="+", help="bacterial family-screen output folders")
    fc.add_argument("-o", "--out", required=True)

    fr = sub.add_parser("family-report", help="bacteria-only families and coverage")
    fr.add_argument("--bacteria-panel", required=True)
    fr.add_argument("--eukaryote-panel", required=True)
    fr.add_argument("--screens", required=True,
                    help="folder with bacteria/<acc>, eukaryotes/<acc>, organelles/<kind>")
    fr.add_argument("--organelles", nargs="*", default=["mitochondrion", "plastid"])
    fr.add_argument("--exclude-organism", nargs="*", default=["Paulinella"])
    fr.add_argument("--min-bacteria-fraction", type=float, default=0.05)
    fr.add_argument("--min-margin", type=float, default=0.2)
    fr.add_argument("--qc-screens", help="folder with <acc>/ core-marker screens of the eukaryotes; "
                                         "genomes with --qc-min-markers or more are left out")
    fr.add_argument("--qc-min-markers", type=int, default=3)
    fr.add_argument("-o", "--outdir", required=True)

    gf = sub.add_parser("gated-families",
                        help="strict markers gate the genome; family-hit density picks contigs")
    gf.add_argument("--genome", required=True)
    gf.add_argument("--gate-hits", required=True, help="hits.tsv of a TIGRFAM marker scan")
    gf.add_argument("--gate-markers", required=True,
                    help="table of strict markers (recommendation qc)")
    gf.add_argument("--family-contigs", required=True, help="contigs.tsv of the family scan")
    gf.add_argument("--family-hits", required=True, help="hits.tsv of the family scan")
    gf.add_argument("--gate-min-markers", type=int, default=3)
    gf.add_argument("--min-density", type=float, default=0.05)
    gf.add_argument("--min-family-genes", type=int, default=1)
    gf.add_argument("-o", "--outdir", required=True)

    gi = sub.add_parser("genex-index", help="per-assembly sizes and GENEX labels (PhyloNorway snapshot)")
    gi.add_argument("--bed", required=True, help="GENEX phylonorway_cont_regions.bed.gz")
    gi.add_argument("--fai", required=True, help="index of the 20250127 PhyloNorway FASTA")
    gi.add_argument("--min-len", type=int, default=1000)
    gi.add_argument("--contaminant-fraction", type=float, default=0.9)
    gi.add_argument("-o", "--out", required=True)

    gs = sub.add_parser("genex-select", help="choose PhyloNorway test assemblies")
    gs.add_argument("index", help="table written by genex-index")
    gs.add_argument("--top", type=int, default=3)
    gs.add_argument("--per-bin", type=int, default=5)
    gs.add_argument("--seed", type=int, default=1)
    gs.add_argument("--experiment", default="phylonorway")
    gs.add_argument("-o", "--out", required=True)

    gp = sub.add_parser("genex-prepare", help="FASTA and truth table per selected assembly")
    gp.add_argument("--bed", required=True)
    gp.add_argument("--fai", required=True)
    gp.add_argument("--fasta", required=True, help="the bgzipped PhyloNorway FASTA (indexed)")
    gp.add_argument("--selection", required=True)
    gp.add_argument("--min-len", type=int, default=1000)
    gp.add_argument("--contaminant-fraction", type=float, default=0.9)
    gp.add_argument("-o", "--outdir", required=True)

    a = p.parse_args(argv)
    from .memory import tune_malloc
    tune_malloc()

    if a.cmd == "scan":
        from pathlib import Path
        from .hmms import marker_accessions
        from .marker_scan import load_hmms, scan, write_outputs
        acc = marker_accessions(a.markers_table, set(a.recommendation)) if a.markers_table else None
        hmms = load_hmms(a.hmms, acc)
        te = load_hmms(a.transposon_hmms) if a.transposon_hmms else None
        contigs, hits = scan(a.fasta, hmms, a.assembly_report, a.min_contig_len, a.evalue,
                             cpus=a.cpus, report_evalue=a.report_evalue, te_hmms=te,
                             cutoff=a.cutoff, min_gene_uniqueness=a.min_gene_uniqueness)
        write_outputs(a.outdir, a.genome or Path(a.fasta).name, contigs, hits, a.min_markers)
    elif a.cmd == "gate-bench":
        from .hmms import marker_accessions
        from .marker_scan import load_hmms
        from .orf_gate import bench
        acc = marker_accessions(a.markers_table, set(a.recommendation)) if a.markers_table else None
        bench(a.manifest, load_hmms(a.hmms, acc), a.outdir, a.cpus, tuple(a.methods),
              a.min_contig_len, a.min_codons)
    elif a.cmd == "detection-curve":
        from .detection import detection_curve
        from .hmms import marker_accessions
        from .marker_scan import load_hmms
        acc = marker_accessions(a.markers_table, set(a.recommendation)) if a.markers_table else None
        detection_curve(a.host, a.bacteria, load_hmms(a.hmms, acc), a.outdir, a.lengths,
                        a.fractions, a.seeds, a.per_replicate, a.sigma,
                        min_len=a.min_contig_len, min_contig_len=a.min_contig_len,
                        host_report=a.host_report, cpus=a.cpus)
    elif a.cmd == "length-profile":
        from .detection import length_profiles
        length_profiles(a.manifest, a.out, a.cutoffs)
    elif a.cmd == "contig-report":
        from .contig_report import contig_report
        if a.contigs:
            wanted = {c: [] for c in a.contigs}
        elif a.marker_contigs:
            wanted = {c: m.split(",") for c, m in (x.split(":", 1) for x in a.marker_contigs.split(";") if x)}
        else:
            if not a.hmms:
                p.error("contig-report needs --contigs, --marker-contigs or --hmms")
            from .hmms import marker_accessions
            from .marker_scan import load_hmms
            from .orf_gate import orf_gate
            acc = marker_accessions(a.markers_table, set(a.recommendation)) if a.markers_table else None
            per_contig, _, _ = orf_gate(a.fasta, load_hmms(a.hmms, acc), min_contig_len=a.min_contig_len,
                                        cpus=a.cpus)
            wanted = {c: sorted(m) for c, m in per_contig.items() if m}
        hm = None
        if a.hmms:
            from .hmms import marker_accessions
            from .marker_scan import load_hmms
            hm = load_hmms(a.hmms, marker_accessions(a.markers_table, set(a.recommendation))
                           if a.markers_table else None)
        contig_report(a.fasta, wanted, a.out, window=a.window, hmms=hm)
    elif a.cmd == "human-scan":
        from pathlib import Path
        from .human_scan import scan as hscan, write_outputs as hwrite
        contigs, hits = hscan(a.fasta, a.reference, a.preset, a.min_identity, a.max_contig_len, a.cpus)
        hwrite(a.outdir, a.genome or Path(a.fasta).name, contigs, hits, a.min_coverage)
    elif a.cmd == "index-reference":
        from .human_scan import build_index
        build_index(a.reference, a.out, a.preset, a.cpus)
    elif a.cmd == "spikein":
        from .spikein import spike_in
        spike_in(a.eukaryote, a.contaminants, a.out_fasta, a.out_truth, a.fraction,
                 a.seed, a.median_len, a.sigma, a.min_len, a.fragment_host, a.assembly_report)
    elif a.cmd == "gene-structure":
        from .gene_structure import classify
        classify(a.contigs, a.outdir, a.genome, a.min_genes, a.min_coding_density,
                 a.min_rbs_fraction, a.mode)
    elif a.cmd == "feature-report":
        from .gene_structure import feature_report
        feature_report([tuple(x.split(":", 2)) for x in a.pairs], a.outdir)
    elif a.cmd == "diagnose":
        from .diagnose import diagnose
        diagnose(a.fasta, a.method_contigs, a.truth, a.pfam, a.outdir, a.n, a.seed, a.cpus,
                 a.min_genes, a.min_coding_density, a.min_rbs_fraction)
    elif a.cmd == "family-screen":
        from .family_screen import load_hmms as _lh, screen
        screen(a.faa, _lh(a.hmms), a.outdir, a.evalue, a.cpus, a.protein_hits, a.organisms,
               cutoff=a.cutoff)
    elif a.cmd == "family-candidates":
        from .family_screen import candidates
        print(f"{candidates(a.screens, a.out)} candidate families")
    elif a.cmd == "family-report":
        import csv as _csv
        from pathlib import Path as _P
        from .family_screen import report

        def panel(path, group, sub_dir):
            with open(path) as fh:
                return {str(_P(a.screens) / sub_dir / r["accession"]): (r["lineage"], r["organism"])
                        for r in _csv.DictReader(fh, delimiter="\t") if r["group"] == group}
        euks = panel(a.eukaryote_panel, "eukaryote", "eukaryotes")
        qc = ({d: str(_P(a.qc_screens) / _P(d).name) for d in euks} if a.qc_screens else None)
        stats = report(panel(a.bacteria_panel, "bacteria", "bacteria"), euks,
                       [str(_P(a.screens) / "organelles" / k) for k in a.organelles],
                       a.outdir, a.min_bacteria_fraction, a.min_margin, tuple(a.exclude_organism),
                       qc_dirs=qc, qc_min_markers=a.qc_min_markers)
        for k, v in stats.items():
            print(f"{k}\t{v}")
    elif a.cmd == "gated-families":
        from .gated import gated, strict_markers
        gated(a.genome, a.gate_hits, strict_markers(a.gate_markers), a.family_contigs,
              a.family_hits, a.outdir, a.gate_min_markers, a.min_density, a.min_family_genes)
    elif a.cmd == "genex-index":
        from .genex import index
        print(index(a.bed, a.fai, a.out, a.min_len, a.contaminant_fraction))
    elif a.cmd == "genex-select":
        from .genex import select
        for r in select(a.index, a.out, a.top, a.per_bin, a.seed, a.experiment):
            print(r["testset"], r["chosen_as"], r["contaminant_fraction_bp"], sep="\t")
    elif a.cmd == "genex-prepare":
        from .genex import prepare
        prepare(a.bed, a.fai, a.fasta, a.selection, a.outdir, a.min_len, a.contaminant_fraction)
    elif a.cmd == "evaluate":
        from .evaluate import evaluate, write_row
        write_row(evaluate(a.truth, a.contigs, a.testset, a.method), a.out)
    elif a.cmd == "select-hmms":
        from .hmms import marker_accessions, select_hmms
        missing = select_hmms(a.libraries, marker_accessions(a.markers_table, set(a.recommendation)), a.out)
        if missing:
            print("not found in libraries: " + " ".join(missing), file=sys.stderr)
    elif a.cmd == "validate-report":
        from .marker_scan import HIT_COLUMNS
        from .validation import build_report, write_tsv
        rows, long_rows, presence = build_report(a.manifest, a.hmms, a.markers_table,
                                                 a.min_sensitivity, a.min_margin,
                                                 set(a.exclude_organelle))
        write_tsv(rows, a.out)
        if a.presence_out:
            write_tsv(presence, a.presence_out)
        if a.hits_out:
            write_tsv(long_rows, a.hits_out, ["group", "lineage", "genome", *HIT_COLUMNS])
    elif a.cmd == "pick-genomes":
        from .ncbi import pick
        import csv as _csv
        excl = set()
        for f in a.exclude:
            with open(f) as fh:
                excl |= {r["accession"] for r in _csv.DictReader(fh, delimiter="\t")}
        pick(a.request, a.out, a.limit, a.seed, exclude=excl, annotated=a.annotated)
    return 0


if __name__ == "__main__":
    sys.exit(main())
