HS = config["methods"].get("human_scan", {})


rule human_index:
    """minimap2 index of the human reference, built once."""
    input:
        HS.get("reference", ""),
    output:
        OUTDIR / "resources" / "human_reference.mmi",
    params:
        preset=HS.get("preset", "asm10"),
    threads: HS.get("threads", 3)
    log:
        OUTDIR / "logs" / "human_index.log",
    shell:
        "contam-filter index-reference {input} -o {output} --preset {params.preset} "
        "--cpus {threads} > {log} 2>&1"


rule human_scan:
    """Contigs aligned to the human genome; flagged when mostly human."""
    input:
        fasta=OUTDIR / "testsets" / "{testset}.fa",
        index=rules.human_index.output[0],
    output:
        contigs=OUTDIR / "methods" / "human_scan" / "{testset}" / "contigs.tsv",
        hits=OUTDIR / "methods" / "human_scan" / "{testset}" / "hits.tsv",
        genome=OUTDIR / "methods" / "human_scan" / "{testset}" / "genome.tsv",
    params:
        outdir=lambda wc, output: Path(output.contigs).parent,
        preset=HS.get("preset", "asm10"),
        min_identity=HS.get("min_identity", 0.95),
        min_coverage=HS.get("min_coverage", 0.5),
        max_contig_len=HS.get("max_contig_len", 0),
    threads: HS.get("threads", 1)
    log:
        OUTDIR / "logs" / "human_scan" / "{testset}.log",
    shell:
        "contam-filter human-scan {input.fasta} --reference {input.index} --preset {params.preset} "
        "--min-identity {params.min_identity} --min-coverage {params.min_coverage} "
        "--max-contig-len {params.max_contig_len} --genome {wildcards.testset} "
        "--cpus {threads} -o {params.outdir} > {log} 2>&1"
