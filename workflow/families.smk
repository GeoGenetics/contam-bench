"""Bacteria-only protein families: which Pfam families pass their gathering
cutoff in bacteria but in no eukaryote and no organelle?

Run from the repository root:
    snakemake -s workflow/families.smk --configfile config/families.yaml -c 32 --resources ncbi=2

Uses NCBI's annotated protein sets: the bacteria of the marker-validation
panel, a broad eukaryote panel (made once with
`contam-filter pick-genomes config/eukaryote_screen_request.tsv --annotated`,
then committed) and all RefSeq mitochondrion and plastid proteins. Pfam is
first screened against the bacteria; only families passing in at least one
bacterium are screened against eukaryotes and organelles. Panel eukaryotes
whose proteins carry 3 or more core bac120 markers are contaminated and left
out (report/panel_qc.tsv); report/rarefaction.tsv shows whether more
eukaryote genomes would still remove families.
"""

import csv
from pathlib import Path

OUT = Path(config["outdir"])
PROTEINS = Path(config["proteins_dir"])
ORGANELLES = config.get("organelles", ["mitochondrion", "plastid"])


def panel(path, group):
    with open(path) as fh:
        return [r["accession"] for r in csv.DictReader(fh, delimiter="\t") if r["group"] == group]


BACTERIA = panel(config["bacteria_panel"], "bacteria")
EUKARYOTES = panel(config["eukaryote_panel"], "eukaryote")

wildcard_constraints:
    acc=r"GC[AF]_[0-9]+\.[0-9]+",
    kind="|".join(ORGANELLES),


rule all:
    input:
        OUT / "report" / "families.tsv",
        OUT / "report" / "panel_qc.tsv",
        OUT / "report" / "rarefaction.tsv",


rule download_pfam:
    output:
        OUT / "resources" / "Pfam-A.hmm.gz",
    log:
        OUT / "logs" / "download_pfam.log",
    shell:
        "curl -fsSL --retry 3 -o {output} {config[pfam_url]} 2> {log}"


rule download_proteins:
    """Annotated protein set of one assembly."""
    output:
        PROTEINS / "{acc}.faa.gz",
    params:
        tmp=lambda wc: PROTEINS / f"{wc.acc}.zip",
    resources:
        ncbi=1,
    retries: 3
    log:
        OUT / "logs" / "download_proteins" / "{acc}.log",
    shell:
        "datasets download genome accession {wildcards.acc} --include protein "
        "--filename {params.tmp} > {log} 2>&1 && "
        "unzip -p {params.tmp} 'ncbi_dataset/data/{wildcards.acc}/protein.faa' | gzip > {output} && "
        "rm -f {params.tmp} && "
        "test $(zcat {output} | grep -c '>') -gt 0 || "
        "(echo 'no proteins for {wildcards.acc}' >> {log}; rm -f {output}; exit 1)"


rule download_organelle_proteins:
    """All RefSeq protein files of one organelle collection, read from the
    folder listing (the number of files changes between releases)."""
    output:
        OUT / "organelles" / "{kind}.protein.faa.gz",
    params:
        base="https://ftp.ncbi.nlm.nih.gov/refseq/release/{kind}/",
    log:
        OUT / "logs" / "download_organelle_proteins" / "{kind}.log",
    shell:
        """
        files=$(curl -fsSL {params.base} | grep -oE '{wildcards.kind}\\.[0-9]+\\.protein\\.faa\\.gz' | sort -u)
        if [ -z "$files" ]; then echo "no protein files found at {params.base}" > {log}; exit 1; fi
        echo "$files" > {log}
        for f in $files; do curl -fsSL --retry 3 "{params.base}$f"; done > {output}
        """


rule screen_bacterium:
    input:
        faa=PROTEINS / "{acc}.faa.gz",
        hmms=OUT / "resources" / "Pfam-A.hmm.gz",
    output:
        OUT / "screens" / "bacteria" / "{acc}" / "families.tsv",
        OUT / "screens" / "bacteria" / "{acc}" / "proteins.tsv",
    params:
        outdir=lambda wc, output: Path(output[0]).parent,
    threads: config.get("threads", 8)
    log:
        OUT / "logs" / "screen" / "bacteria_{acc}.log",
    shell:
        "contam-filter family-screen {input.faa} --hmms {input.hmms} --evalue {config[evalue]} "
        "--protein-hits --cpus {threads} -o {params.outdir} > {log} 2>&1"


rule family_candidates:
    input:
        expand(OUT / "screens" / "bacteria" / "{acc}" / "families.tsv", acc=BACTERIA),
    output:
        OUT / "resources" / "candidates.tsv",
    params:
        dirs=[str(OUT / "screens" / "bacteria" / a) for a in BACTERIA],
    log:
        OUT / "logs" / "family_candidates.log",
    shell:
        "contam-filter family-candidates {params.dirs} -o {output} > {log} 2>&1"


rule candidate_hmms:
    input:
        pfam=OUT / "resources" / "Pfam-A.hmm.gz",
        table=OUT / "resources" / "candidates.tsv",
    output:
        OUT / "resources" / "candidates.hmm",
    log:
        OUT / "logs" / "candidate_hmms.log",
    shell:
        "contam-filter select-hmms {input.pfam} --markers-table {input.table} "
        "--recommendation candidate -o {output} 2> {log}"


rule screen_eukaryote:
    input:
        faa=PROTEINS / "{acc}.faa.gz",
        hmms=OUT / "resources" / "candidates.hmm",
    output:
        OUT / "screens" / "eukaryotes" / "{acc}" / "families.tsv",
    params:
        outdir=lambda wc, output: Path(output[0]).parent,
    threads: config.get("threads", 8)
    log:
        OUT / "logs" / "screen" / "eukaryote_{acc}.log",
    shell:
        "contam-filter family-screen {input.faa} --hmms {input.hmms} --evalue {config[evalue]} "
        "--cpus {threads} -o {params.outdir} > {log} 2>&1"


rule core_marker_hmms:
    """Panel quality-control markers (TIGRFAM, trusted cutoffs): the 11 core bac120
    markers that no clean eukaryote protein passes. tig, yqgF, radA (land plants,
    via plastid-targeted nuclear genes) and smpB, uvrB, uvrC (red algae, diatoms,
    cryptophytes) pass in clean genomes' annotated proteins and are left out."""
    input:
        library=config["tigrfam_library"],
        table=config["qc_markers_table"],
    output:
        OUT / "resources" / "core_markers.hmm",
    log:
        OUT / "logs" / "core_marker_hmms.log",
    shell:
        "contam-filter select-hmms {input.library} --markers-table {input.table} "
        "--recommendation qc -o {output} 2> {log}"


rule qc_eukaryote:
    """QC markers in a panel eukaryote's proteins: any of them means bacterial
    contamination in that genome, which would wrongly remove bacteria-only
    families (Ectocarpus: 9 markers, Sphagnum: dnaA; December 2026)."""
    input:
        faa=PROTEINS / "{acc}.faa.gz",
        hmms=OUT / "resources" / "core_markers.hmm",
    output:
        OUT / "screens" / "qc" / "{acc}" / "families.tsv",
    params:
        outdir=lambda wc, output: Path(output[0]).parent,
    threads: 2
    log:
        OUT / "logs" / "screen" / "qc_{acc}.log",
    shell:
        "contam-filter family-screen {input.faa} --hmms {input.hmms} --cutoff trusted "
        "--evalue {config[evalue]} --cpus {threads} -o {params.outdir} > {log} 2>&1"


rule screen_organelles:
    input:
        faa=OUT / "organelles" / "{kind}.protein.faa.gz",
        hmms=OUT / "resources" / "candidates.hmm",
    output:
        OUT / "screens" / "organelles" / "{kind}" / "families.tsv",
        OUT / "screens" / "organelles" / "{kind}" / "organisms.tsv",
    params:
        outdir=lambda wc, output: Path(output[0]).parent,
    threads: config.get("organelle_threads", 16)
    log:
        OUT / "logs" / "screen" / "organelles_{kind}.log",
    shell:
        "contam-filter family-screen {input.faa} --hmms {input.hmms} --evalue {config[evalue]} "
        "--organisms --cpus {threads} -o {params.outdir} > {log} 2>&1"


rule family_report:
    input:
        expand(OUT / "screens" / "bacteria" / "{acc}" / "families.tsv", acc=BACTERIA),
        expand(OUT / "screens" / "eukaryotes" / "{acc}" / "families.tsv", acc=EUKARYOTES),
        expand(OUT / "screens" / "organelles" / "{kind}" / "families.tsv", kind=ORGANELLES),
        expand(OUT / "screens" / "qc" / "{acc}" / "families.tsv", acc=EUKARYOTES),
        bacteria_panel=config["bacteria_panel"],
        eukaryote_panel=config["eukaryote_panel"],
    output:
        OUT / "report" / "families.tsv",
        OUT / "report" / "bacteria_only.tsv",
        OUT / "report" / "coverage.tsv",
        OUT / "report" / "panel_qc.tsv",
        OUT / "report" / "rarefaction.tsv",
        summary=OUT / "report" / "summary.txt",
    params:
        outdir=lambda wc, output: Path(output[0]).parent,
        exclude=" ".join(f"'{o}'" for o in config.get("organelle_exclude_organisms", [])),
    shell:
        "contam-filter family-report --bacteria-panel {input.bacteria_panel} "
        "--eukaryote-panel {input.eukaryote_panel} --screens {OUT}/screens "
        "--organelles {ORGANELLES} --exclude-organism {params.exclude} "
        "--min-bacteria-fraction {config[min_bacteria_fraction]} --min-margin {config[min_margin]} "
        "--qc-screens {OUT}/screens/qc --qc-min-markers {config[qc_min_markers]} "
        "-o {params.outdir} > {output.summary}"
