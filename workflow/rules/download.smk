rule download_genome:
    """Genome FASTA and sequence report via NCBI datasets (at most `ncbi` downloads
    at once: NCBI rejects many simultaneous requests). The sequence report is
    required for eukaryote hosts, to skip organelle contigs."""
    output:
        fasta=GENOMES / "{acc}" / "genomic.fna.gz",
        report=GENOMES / "{acc}" / "sequence_report.jsonl",
    wildcard_constraints:
        acc=r"GC[AF]_[0-9]+\.[0-9]+",
    params:
        zipfile=lambda wc: GENOMES / wc.acc / "download.zip",
        report_required=lambda wc: int(wc.acc in REPORT_REQUIRED),
    resources:
        ncbi=1,
    retries: 3
    log:
        OUTDIR / "logs" / "download" / "{acc}.log",
    shell:
        """
        datasets download genome accession {wildcards.acc} --include genome,seq-report \\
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
