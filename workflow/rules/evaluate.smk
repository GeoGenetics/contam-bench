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
        expand(OUTDIR / "evaluation" / "{method}" / "{testset}.tsv", method=METHODS, testset=TESTSETS),
    output:
        OUTDIR / "evaluation" / "summary.tsv",
    run:
        with open(output[0], "w") as out:
            for i, path in enumerate(input):
                lines = open(path).read().splitlines()
                out.write("\n".join(lines if i == 0 else lines[1:]) + "\n")
