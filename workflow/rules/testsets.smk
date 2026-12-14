rule spikein:
    """Host assembly + fragments of the experiment's contaminant genomes, with a truth table."""
    input:
        host=lambda wc: EXPERIMENTS[wc.exp]["hosts"][wc.host]["fasta"],
        contaminants=lambda wc: [r["fasta"] for r in EXPERIMENTS[wc.exp]["contaminants"].values()],
    output:
        fasta=OUTDIR / "testsets" / "{exp}__{host}__f{frac}__s{seed}.fa",
        truth=OUTDIR / "testsets" / "{exp}__{host}__f{frac}__s{seed}.truth.tsv",
    params:
        median_len=lambda wc: EXPERIMENTS[wc.exp]["spikein"].get("median_len", 5000),
        sigma=lambda wc: EXPERIMENTS[wc.exp]["spikein"].get("sigma", 0.8),
        min_len=lambda wc: EXPERIMENTS[wc.exp]["spikein"].get("min_len", 1000),
    log:
        OUTDIR / "logs" / "spikein" / "{exp}__{host}__f{frac}__s{seed}.log",
    shell:
        "contam-filter spikein {input.host} {input.contaminants} "
        "--fraction {wildcards.frac} --seed {wildcards.seed} "
        "--median-len {params.median_len} --sigma {params.sigma} --min-len {params.min_len} "
        "--out-fasta {output.fasta} --out-truth {output.truth} > {log} 2>&1"
