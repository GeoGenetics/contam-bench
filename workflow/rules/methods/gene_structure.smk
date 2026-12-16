# Gene-structure method (coding density + Shine-Dalgarno motifs) and the
# combined method. Every method whose name starts with "gene_structure" reads
# the gene-structure features that a marker-scan variant (`features_from`)
# already wrote, so no second gene calling is needed. `mode: structure` flags
# by gene structure alone; `mode: either` flags marker OR structure.


def gs_config(method):
    return config["methods"][method]


rule gene_structure:
    input:
        lambda wc: OUTDIR / "methods" / gs_config(wc.method)["features_from"] / wc.testset / "contigs.tsv",
    output:
        contigs=OUTDIR / "methods" / "{method}" / "{testset}" / "contigs.tsv",
        genome=OUTDIR / "methods" / "{method}" / "{testset}" / "genome.tsv",
    wildcard_constraints:
        method=r"gene_structure[A-Za-z0-9_]*",
    params:
        outdir=lambda wc, output: Path(output.contigs).parent,
        min_genes=lambda wc: gs_config(wc.method).get("min_genes", 3),
        min_cd=lambda wc: gs_config(wc.method).get("min_coding_density", 0.7),
        min_rbs=lambda wc: gs_config(wc.method).get("min_rbs_fraction", 0.3),
        mode=lambda wc: gs_config(wc.method).get("mode", "structure"),
    shell:
        "contam-filter gene-structure {input} --genome {wildcards.testset} "
        "--min-genes {params.min_genes} --min-coding-density {params.min_cd} "
        "--min-rbs-fraction {params.min_rbs} --mode {params.mode} -o {params.outdir}"
