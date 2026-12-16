rule evaluate:
    """Score one method on one test assembly."""
    input:
        truth=OUTDIR / "testsets" / "{testset}.truth.tsv",
        contigs=OUTDIR / "methods" / "{method}" / "{testset}" / "contigs.tsv",
    output:
        OUTDIR / "evaluation" / "{method}" / "{testset}.tsv",
    shell:
        "contam-filter evaluate --truth {input.truth} --contigs {input.contigs} "
        "--testset {wildcards.testset} --method {wildcards.method} -o {output}"


rule summary:
    """All methods x test assemblies in one table."""
    input:
        [OUTDIR / "evaluation" / m / f"{t}.tsv" for m, t in PAIRS],
    output:
        OUTDIR / "evaluation" / "summary.tsv",
    run:
        with open(output[0], "w") as out:
            for i, path in enumerate(input):
                lines = open(path).read().splitlines()
                out.write("\n".join(lines if i == 0 else lines[1:]) + "\n")


def feature_pairs(wc):
    src = EXPERIMENTS[wc.exp]["features_from"]
    return {t: (OUTDIR / "testsets" / f"{t}.truth.tsv", OUTDIR / "methods" / src / t / "contigs.tsv")
            for t, (e, _) in TESTSETS.items() if e == wc.exp}


rule feature_report:
    """Gene-structure features of host vs contaminant contigs, and a threshold grid."""
    input:
        lambda wc: [p for pair in feature_pairs(wc).values() for p in pair],
    output:
        grid=OUTDIR / "features" / "{exp}" / "grid.tsv",
        quantiles=OUTDIR / "features" / "{exp}" / "quantiles.tsv",
        features=OUTDIR / "features" / "{exp}" / "features.tsv.gz",
    params:
        pairs=lambda wc: " ".join(f"{t}:{a}:{b}" for t, (a, b) in feature_pairs(wc).items()),
        outdir=lambda wc, output: Path(output.grid).parent,
    log:
        OUTDIR / "logs" / "feature_report" / "{exp}.log",
    shell:
        "contam-filter feature-report --pairs {params.pairs} -o {params.outdir} > {log} 2>&1"
