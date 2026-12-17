# Real test assemblies (PhyloNorway) with GENEX truth: one job per experiment
# extracts all its selected assemblies (one pass over the 311-million-line
# index), declaring every FASTA and truth table as output.

for _exp, _x in EXPERIMENTS.items():
    if not _x["real"]:
        continue
    _g = _x["real"]

    rule:
        name: f"genex_prepare_{_exp}"
        input:
            bed=_g["bed"],
            fai=_g["fasta"] + ".fai",
            selection=_g["selection"],
        output:
            expand(OUTDIR / "testsets" / "{t}.fa", t=_x["real_testsets"]),
            expand(OUTDIR / "testsets" / "{t}.truth.tsv", t=_x["real_testsets"]),
        params:
            fasta=_g["fasta"],
            min_len=_g.get("min_len", 1000),
            frac=_g.get("contaminant_fraction", 0.9),
            outdir=OUTDIR / "testsets",
        log:
            OUTDIR / "logs" / "genex_prepare" / f"{_exp}.log",
        shell:
            "contam-filter genex-prepare --bed {input.bed} --fai {input.fai} --fasta {params.fasta} "
            "--selection {input.selection} --min-len {params.min_len} --contaminant-fraction {params.frac} "
            "-o {params.outdir} > {log} 2>&1"
