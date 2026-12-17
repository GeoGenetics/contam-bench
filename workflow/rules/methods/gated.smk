# Gated family method (src/contam_filter/gated.py). Every method whose name
# starts with "gated_families" reads the hits of a TIGRFAM marker scan
# (`gate_from`) and of the family scan (`families_from`); no new gene calling.


def gf_config(method):
    return config["methods"][method]


rule gated_families:
    input:
        gate=lambda wc: OUTDIR / "methods" / gf_config(wc.method)["gate_from"] / wc.testset / "hits.tsv",
        markers=lambda wc: gf_config(wc.method).get("gate_markers", "resources/markers/panel_qc_markers.tsv"),
        fam_contigs=lambda wc: OUTDIR / "methods" / gf_config(wc.method)["families_from"] / wc.testset / "contigs.tsv",
        fam_hits=lambda wc: OUTDIR / "methods" / gf_config(wc.method)["families_from"] / wc.testset / "hits.tsv",
    output:
        contigs=OUTDIR / "methods" / "{method}" / "{testset}" / "contigs.tsv",
        genome=OUTDIR / "methods" / "{method}" / "{testset}" / "genome.tsv",
    wildcard_constraints:
        method=r"gated_families[A-Za-z0-9_]*",
    params:
        outdir=lambda wc, output: Path(output.contigs).parent,
        gate_min=lambda wc: gf_config(wc.method).get("gate_min_markers", 3),
        density=lambda wc: gf_config(wc.method).get("min_density", 0.05),
        min_genes=lambda wc: gf_config(wc.method).get("min_family_genes", 1),
    shell:
        "contam-filter gated-families --genome {wildcards.testset} --gate-hits {input.gate} "
        "--gate-markers {input.markers} --family-contigs {input.fam_contigs} "
        "--family-hits {input.fam_hits} --gate-min-markers {params.gate_min} "
        "--min-density {params.density} --min-family-genes {params.min_genes} -o {params.outdir}"
