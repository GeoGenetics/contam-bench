# Pfam: used for transposon masking in the scan (transposon_table) and for the
# false-positive diagnosis. Downloaded once per output directory.


rule download_pfam:
    output:
        OUTDIR / "resources" / "Pfam-A.hmm.gz",
    params:
        url=config["pfam_url"],
    log:
        OUTDIR / "logs" / "download_pfam.log",
    shell:
        "curl -fsSL --retry 3 -o {output} {params.url} 2> {log}"


rule select_transposon_hmms:
    """Transposon families from Pfam, as listed in a table (recommendation: transposon)."""
    input:
        pfam=OUTDIR / "resources" / "Pfam-A.hmm.gz",
        table="{table}.tsv",
    output:
        OUTDIR / "resources" / "transposons" / "{table}.hmm",
    log:
        OUTDIR / "logs" / "select_transposon_hmms" / "{table}.log",
    shell:
        "contam-filter select-hmms {input.pfam} --markers-table {input.table} "
        "--recommendation transposon -o {output} 2> {log}"
