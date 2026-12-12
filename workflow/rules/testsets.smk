rule spikein:
    """Eukaryotic assembly + fragments of all contaminant genomes, with a truth table."""
    input:
        eukaryote=lambda wc: EUKARYOTES[wc.euk]["fasta"],
        contaminants=[r["fasta"] for r in CONTAMINANTS.values()],
    output:
        fasta=OUTDIR / "testsets" / "{euk}__f{frac}__s{seed}.fa",
        truth=OUTDIR / "testsets" / "{euk}__f{frac}__s{seed}.truth.tsv",
    params:
        median_len=SPIKE.get("median_len", 5000),
        sigma=SPIKE.get("sigma", 0.8),
        min_len=SPIKE.get("min_len", 1000),
    log:
        OUTDIR / "logs" / "spikein" / "{euk}__f{frac}__s{seed}.log",
    shell:
        "contam-filter spikein {input.eukaryote} {input.contaminants} "
        "--fraction {wildcards.frac} --seed {wildcards.seed} "
        "--median-len {params.median_len} --sigma {params.sigma} --min-len {params.min_len} "
        "--out-fasta {output.fasta} --out-truth {output.truth} > {log} 2>&1"
