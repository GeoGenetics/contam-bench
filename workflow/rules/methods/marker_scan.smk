MS = config["methods"].get("marker_scan", {})


def assembly_report_arg(wc):
    rep = EUKARYOTES[eukaryote_of(wc.testset)].get("assembly_report", "")
    return f"--assembly-report {rep}" if rep else ""


rule marker_scan:
    """Bacterial marker-gene scan (pyrodigal + pyhmmer); organelle contigs skipped."""
    input:
        fasta=OUTDIR / "testsets" / "{testset}.fa",
        hmms=MS.get("hmms", ""),
        table=MS.get("markers_table", ""),
    output:
        contigs=OUTDIR / "methods" / "marker_scan" / "{testset}" / "contigs.tsv",
        hits=OUTDIR / "methods" / "marker_scan" / "{testset}" / "hits.tsv",
        genome=OUTDIR / "methods" / "marker_scan" / "{testset}" / "genome.tsv",
    params:
        outdir=lambda wc, output: Path(output.contigs).parent,
        report=assembly_report_arg,
        recommendation=" ".join(MS.get("recommendation", ["keep"])),
        min_contig_len=MS.get("min_contig_len", 1000),
        min_markers=MS.get("min_markers", 3),
    threads: MS.get("threads", 1)
    log:
        OUTDIR / "logs" / "marker_scan" / "{testset}.log",
    shell:
        "contam-filter scan {input.fasta} --hmms {input.hmms} "
        "--markers-table {input.table} --recommendation {params.recommendation} "
        "{params.report} --genome {wildcards.testset} "
        "--min-contig-len {params.min_contig_len} --min-markers {params.min_markers} "
        "--cpus {threads} -o {params.outdir} > {log} 2>&1"
