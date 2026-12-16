# Every method whose name starts with "marker_scan" is a variant of the marker
# scan with its own settings, e.g. marker_scan (core markers) and
# marker_scan_extended (core + extended). A variant either names an HMM file
# directly (`hmms`, filtered with `markers_table` + `recommendation`), or an
# HMM library (`hmm_library`) from which its markers are extracted once.
# `cutoff: gathering` is for Pfam families (e.g. the bacteria-only families of
# workflow/families.smk); TIGRFAM markers use the default, trusted.


def ms_config(method):
    return config["methods"][method]


def ms_hmms(wc):
    c = ms_config(wc.method)
    return c["hmms"] if "hmms" in c else str(OUTDIR / "resources" / f"{wc.method}.hmm")


def ms_filter(wc):
    c = ms_config(wc.method)
    if "hmms" in c:
        return f"--markers-table {c['markers_table']} --recommendation {' '.join(c.get('recommendation', ['core']))}"
    return ""  # the extracted HMM file holds exactly the chosen markers


def ms_transposons(wc):
    """Transposon HMMs for a variant with `transposon_table` (Pfam families)."""
    t = ms_config(wc.method).get("transposon_table")
    return [str(OUTDIR / "resources" / "transposons" / (str(Path(t).with_suffix("")) + ".hmm"))] if t else []


def assembly_report_arg(wc):
    rep = host_of(wc.testset).get("assembly_report", "")
    return f"--assembly-report {rep}" if rep else ""


rule select_markers:
    """Extract a variant's marker HMMs from the HMM library (once per variant)."""
    input:
        library=lambda wc: ms_config(wc.method)["hmm_library"],
        table=lambda wc: ms_config(wc.method)["markers_table"],
    output:
        OUTDIR / "resources" / "{method}.hmm",
    wildcard_constraints:
        method=r"marker_scan[A-Za-z0-9_]*",
    params:
        recommendation=lambda wc: " ".join(ms_config(wc.method).get("recommendation", ["core"])),
    log:
        OUTDIR / "logs" / "select_markers" / "{method}.log",
    shell:
        "contam-filter select-hmms {input.library} --markers-table {input.table} "
        "--recommendation {params.recommendation} -o {output} 2> {log}"


rule marker_scan:
    """Bacterial marker-gene scan (pyrodigal + pyhmmer); organelle contigs skipped."""
    input:
        fasta=OUTDIR / "testsets" / "{testset}.fa",
        hmms=ms_hmms,
        report=lambda wc: [r for r in [host_of(wc.testset).get("assembly_report", "")] if r],
        transposons=ms_transposons,
    output:
        contigs=OUTDIR / "methods" / "{method}" / "{testset}" / "contigs.tsv",
        hits=OUTDIR / "methods" / "{method}" / "{testset}" / "hits.tsv",
        genome=OUTDIR / "methods" / "{method}" / "{testset}" / "genome.tsv",
    wildcard_constraints:
        method=r"marker_scan[A-Za-z0-9_]*",
    params:
        outdir=lambda wc, output: Path(output.contigs).parent,
        filter=ms_filter,
        report=assembly_report_arg,
        min_contig_len=lambda wc: ms_config(wc.method).get("min_contig_len", 1000),
        min_markers=lambda wc: ms_config(wc.method).get("min_markers", 3),
        te=lambda wc, input: f"--transposon-hmms {input.transposons[0]}" if input.transposons else "",
        cutoff=lambda wc: ms_config(wc.method).get("cutoff", "trusted"),
    threads: lambda wc: ms_config(wc.method).get("threads", 1)
    log:
        OUTDIR / "logs" / "{method}" / "{testset}.log",
    shell:
        "contam-filter scan {input.fasta} --hmms {input.hmms} {params.filter} "
        "{params.report} {params.te} --cutoff {params.cutoff} --genome {wildcards.testset} "
        "--min-contig-len {params.min_contig_len} --min-markers {params.min_markers} "
        "--cpus {threads} -o {params.outdir} > {log} 2>&1"
