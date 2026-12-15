"""Marker validation: do the bac120 markers hit bacteria, organelles or clean
eukaryotic nuclear genomes?

Run from the repository root:
    snakemake -s workflow/validate.smk --configfile config/validate.yaml -c 8

Inputs are downloaded from NCBI: the TIGRFAM 15.0 HMM library, the RefSeq
organelle genome collections and the genomes listed in the panel table
(made once with `contam-filter pick-genomes`, then committed).
"""

import csv
from pathlib import Path

OUT = Path(config["outdir"])

with open(config["panel"]) as fh:
    PANEL = {r["accession"]: r for r in csv.DictReader(fh, delimiter="\t")}

ORGANELLE_URLS = {Path(u).name.replace(".genomic.fna.gz", ""): u for u in config["organelle_urls"]}

wildcard_constraints:
    acc=r"GC[AF]_[0-9]+\.[0-9]+",
    org="[A-Za-z0-9_.]+",


rule all:
    input:
        OUT / "marker_validation.tsv",


rule download_tigrfam:
    output:
        OUT / "resources" / Path(config["tigrfam_url"]).name,
    shell:
        "curl -fsSL -o {output} {config[tigrfam_url]}"


rule select_bac120:
    """All 120 markers in the curated table (Pfam ones are reported as missing)."""
    input:
        library=rules.download_tigrfam.output[0],
        table=config["markers_table"],
    output:
        OUT / "resources" / "bac120_tigrfam.hmm",
    log:
        OUT / "logs" / "select_bac120.log",
    shell:
        "contam-filter select-hmms {input.library} --markers-table {input.table} "
        "--recommendation keep check drop -o {output} 2> {log}"


rule download_organelles:
    output:
        OUT / "organelles" / "{org}.genomic.fna.gz",
    params:
        url=lambda wc: ORGANELLE_URLS[wc.org],
    shell:
        "curl -fsSL -o {output} {params.url}"


rule download_genome:
    """Genome FASTA and sequence report (organelle labels) via NCBI datasets.
    NCBI does not include a sequence report for every genome. It is required for
    eukaryotes (to skip organelle contigs); for bacteria an empty file is written."""
    output:
        fasta=OUT / "genomes" / "{acc}" / "genomic.fna.gz",
        report=OUT / "genomes" / "{acc}" / "sequence_report.jsonl",
    params:
        zipfile=lambda wc: OUT / "genomes" / wc.acc / "download.zip",
        report_required=lambda wc: int(PANEL[wc.acc]["group"] == "eukaryote"),
    log:
        OUT / "logs" / "download" / "{acc}.log",
    shell:
        """
        datasets download genome accession {wildcards.acc} --include genome,seq-report \
            --filename {params.zipfile} > {log} 2>&1
        unzip -p {params.zipfile} '*_genomic.fna' | gzip > {output.fasta}
        if unzip -l {params.zipfile} '*sequence_report.jsonl' > /dev/null 2>&1; then
            unzip -p {params.zipfile} '*sequence_report.jsonl' > {output.report}
        elif [ {params.report_required} -eq 1 ]; then
            echo "ERROR: no sequence report for {wildcards.acc}; needed to skip organelle contigs" >> {log}
            exit 1
        else
            echo "no sequence report in the NCBI package; writing an empty one" >> {log}
            : > {output.report}
        fi
        rm {params.zipfile}
        """


rule scan_genome:
    input:
        fasta=rules.download_genome.output.fasta,
        report=rules.download_genome.output.report,
        hmms=rules.select_bac120.output[0],
    output:
        hits=OUT / "scans" / "{acc}" / "hits.tsv",
        contigs=OUT / "scans" / "{acc}" / "contigs.tsv",
    params:
        outdir=lambda wc, output: Path(output.hits).parent,
        evalue=config.get("report_evalue", 1e-5),
        min_len=config.get("min_contig_len", 1000),
    threads: config.get("threads", 4)
    log:
        OUT / "logs" / "scan" / "{acc}.log",
    shell:
        "contam-filter scan {input.fasta} --hmms {input.hmms} --assembly-report {input.report} "
        "--report-evalue {params.evalue} --min-contig-len {params.min_len} "
        "--genome {wildcards.acc} --cpus {threads} -o {params.outdir} > {log} 2>&1"


rule scan_organelles:
    """Each record of an organelle collection is one organelle genome."""
    input:
        fasta=rules.download_organelles.output[0],
        hmms=rules.select_bac120.output[0],
    output:
        hits=OUT / "scans" / "organelle_{org}" / "hits.tsv",
        contigs=OUT / "scans" / "organelle_{org}" / "contigs.tsv",
    params:
        outdir=lambda wc, output: Path(output.hits).parent,
        evalue=config.get("report_evalue", 1e-5),
        min_len=config.get("min_contig_len", 1000),
    threads: config.get("threads", 4)
    log:
        OUT / "logs" / "scan" / "organelle_{org}.log",
    shell:
        "contam-filter scan {input.fasta} --hmms {input.hmms} "
        "--report-evalue {params.evalue} --min-contig-len {params.min_len} "
        "--genome {wildcards.org} --cpus {threads} -o {params.outdir} > {log} 2>&1"


rule manifest:
    input:
        genomes=expand(OUT / "scans" / "{acc}" / "hits.tsv", acc=PANEL),
        organelles=expand(OUT / "scans" / "organelle_{org}" / "hits.tsv", org=ORGANELLE_URLS),
    output:
        OUT / "manifest.tsv",
    run:
        with open(output[0], "w") as fh:
            fh.write("group\tlineage\tgenome\thits\tcontigs\torganism\n")
            for acc, r in PANEL.items():
                d = OUT / "scans" / acc
                fh.write(f"{r['group']}\t{r['lineage']}\t{acc}\t{d / 'hits.tsv'}\t{d / 'contigs.tsv'}\t{r['organism']}\n")
            for org in ORGANELLE_URLS:
                d = OUT / "scans" / f"organelle_{org}"
                fh.write(f"organelle\t{org}\t{org}\t{d / 'hits.tsv'}\t{d / 'contigs.tsv'}\t\n")


rule validation_report:
    input:
        manifest=rules.manifest.output[0],
        hmms=rules.select_bac120.output[0],
        table=config["markers_table"],
    output:
        report=OUT / "marker_validation.tsv",
        hits=OUT / "all_hits.tsv",
        presence=OUT / "bacteria_presence.tsv",
    params:
        min_sens=config.get("min_sensitivity", 0.95),
        min_margin=config.get("min_margin", 0.2),
        exclude=" ".join(config.get("organelle_exclude", [])),
    shell:
        "contam-filter validate-report --manifest {input.manifest} --hmms {input.hmms} "
        "--markers-table {input.table} --min-sensitivity {params.min_sens} "
        "--min-margin {params.min_margin} --exclude-organelle {params.exclude} "
        "-o {output.report} --hits-out {output.hits} --presence-out {output.presence}"
