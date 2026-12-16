# Protein-domain diagnosis of a per-contig method's false positives (see
# src/contam_filter/diagnose.py). Enabled by a `diagnose:` section in the config:
#   diagnose:
#     method: gene_structure            # method whose flags are diagnosed
#     pfam_url: https://.../Pfam-A.hmm.gz
#     n: 1000                           # contigs sampled per group
#     threads: 16


DG = config["diagnose"]
DG_TESTSETS = [t for t, (e, _) in TESTSETS.items() if DG["method"] in EXPERIMENTS[e]["methods"]]


rule download_pfam:
    output:
        OUTDIR / "resources" / "Pfam-A.hmm.gz",
    params:
        url=DG["pfam_url"],
    log:
        OUTDIR / "logs" / "download_pfam.log",
    shell:
        "curl -fsSL --retry 3 -o {output} {params.url} 2> {log}"


rule diagnose:
    input:
        fasta=OUTDIR / "testsets" / "{testset}.fa",
        truth=OUTDIR / "testsets" / "{testset}.truth.tsv",
        contigs=OUTDIR / "methods" / DG["method"] / "{testset}" / "contigs.tsv",
        pfam=OUTDIR / "resources" / "Pfam-A.hmm.gz",
    output:
        summary=OUTDIR / "diagnose" / DG["method"] / "{testset}" / "summary.tsv",
        domains=OUTDIR / "diagnose" / DG["method"] / "{testset}" / "domains.tsv",
        contigs=OUTDIR / "diagnose" / DG["method"] / "{testset}" / "contigs.tsv",
    params:
        outdir=lambda wc, output: Path(output.summary).parent,
        n=DG.get("n", 1000),
        min_genes=config["methods"][DG["method"]].get("min_genes", 3),
        min_cd=config["methods"][DG["method"]].get("min_coding_density", 0.7),
        min_rbs=config["methods"][DG["method"]].get("min_rbs_fraction", 0.3),
    threads: DG.get("threads", 8)
    log:
        OUTDIR / "logs" / "diagnose" / "{testset}.log",
    shell:
        "contam-filter diagnose {input.fasta} --method-contigs {input.contigs} "
        "--truth {input.truth} --pfam {input.pfam} -n {params.n} "
        "--min-genes {params.min_genes} --min-coding-density {params.min_cd} "
        "--min-rbs-fraction {params.min_rbs} --cpus {threads} -o {params.outdir} > {log} 2>&1"


rule diagnose_summary:
    """One table per output kind over all test assemblies, with a testset column;
    domains are cut to the 25 families most enriched in false positives per assembly."""
    input:
        summary=expand(OUTDIR / "diagnose" / DG["method"] / "{t}" / "summary.tsv", t=DG_TESTSETS),
        domains=expand(OUTDIR / "diagnose" / DG["method"] / "{t}" / "domains.tsv", t=DG_TESTSETS),
    output:
        summary=OUTDIR / "diagnose" / DG["method"] / "summary.tsv",
        domains=OUTDIR / "diagnose" / DG["method"] / "top_domains.tsv",
    run:
        for kind, limit in (("summary", None), ("domains", 25)):
            with open(output[kind], "w") as out:
                for i, (t, path) in enumerate(zip(DG_TESTSETS, input[kind])):
                    lines = open(path).read().splitlines()
                    host = t.split("__")[1]
                    if i == 0:
                        out.write("host\t" + lines[0] + "\n")
                    for line in lines[1:][:limit]:
                        out.write(host + "\t" + line + "\n")
