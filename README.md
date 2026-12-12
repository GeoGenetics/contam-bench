# contam-bench

Benchmarking and developing lightweight filters that find bacterial contamination
in eukaryotic genome assemblies, for the GeoGenetics
[DNA reference catalogue](https://github.com/GeoGenetics/dna-reference-catalogue).

The repository has two parts:

- `src/contam_filter/`: an installable Python package with the filters
  (`contam-filter` command). This is the code the catalogue will use.
- `workflow/`: a Snakemake benchmark that builds test assemblies with known
  contamination, runs the filters on them and scores the results.

## Methods

### Bacterial marker-gene scan (`contam-filter scan`)

Bacterial genes have no spliceosomal introns, so a prokaryotic gene caller
(Prodigal, via [pyrodigal](https://github.com/althonos/pyrodigal)) recovers them
accurately from any contig. The predicted proteins are searched with profile
HMMs of bacteria-specific marker genes
([pyhmmer](https://github.com/althonos/pyhmmer)).

- Contigs that NCBI labels as organelle sequences (mitochondrion, chloroplast,
  plastid, apicoplast, kinetoplast, cyanelle, chromatophore; read from the
  `*_assembly_report.txt`) are skipped, because organelle genomes are of
  bacterial origin.
- A contig with at least one marker hit is flagged.
- A genome is flagged when its flagged contigs carry at least `--min-markers`
  distinct markers.
- HMM trusted cutoffs (TC) are used when every HMM has them; otherwise an
  E-value threshold (`--evalue`).

Which markers to use is defined in
`resources/markers/bac120_organelle_screen.tsv`: all 120 GTDB bac120 markers
classified as `keep`, `check` or `drop` according to whether they are encoded
in organelle genomes or have homologs in eukaryotic nuclear genomes. This
classification is curated from the literature and still has to be validated on
real data (see Roadmap).

Outputs per assembly: `contigs.tsv` (per contig: status, genes, coding
density, markers, flag), `hits.tsv` (marker hits) and `genome.tsv` (summary).

## Benchmark design

`contam-filter spikein` adds fragments of bacterial genomes to a eukaryotic
assembly as extra contigs (log-normal lengths; total added length = a chosen
fraction of the assembly) and writes a truth table. A fraction of 0 gives the
clean genome, which measures false positives. `contam-filter evaluate` compares a
method's per-contig flags with the truth table (precision and recall, by contig
count and by bp).

## Layout

```
config/                 config.yaml (Dandy), toy.yaml (synthetic test run), panel tables
resources/markers/      curated marker table
src/contam_filter/      the filter package
workflow/               Snakefile and rules (testsets, methods/, evaluate)
tests/                  unit tests and synthetic toy data (make_toy_data.py)
```

Each method writes `contigs.tsv` with at least the columns `contig` and
`flagged`, so new methods plug into the same evaluation.

## Installation

```bash
git clone https://github.com/GeoGenetics/contam-bench.git
cd contam-bench
pip install -e ".[dev]"     # contam-filter + pytest + snakemake
```

Tested with Python 3.13, pyrodigal 3.7, pyhmmer 0.12 and Snakemake 9.

## Quick check on synthetic data

```bash
pytest                                                              # unit tests
snakemake -s workflow/Snakefile --configfile config/toy.yaml -c 2   # toy benchmark
```

The toy benchmark writes `results_toy/evaluation/summary.tsv`. The toy data are
synthetic (random sequences and simulated marker families) and only check that
the code works, not how well the method performs.

## Running on real data

Not yet tested on real genomes. Steps:

1. Fill `config/eukaryote_panel.tsv` (`genome_id`, `fasta`, `assembly_report`)
   and `config/contaminants.tsv` (`genome_id`, `fasta`).
2. Build the marker HMM file from the TIGRFAM and Pfam libraries:
   ```bash
   contam-filter select-hmms TIGRFAMs.HMM Pfam-A.hmm \
       --markers-table resources/markers/bac120_organelle_screen.tsv \
       --recommendation keep -o resources/markers/markers.hmm
   ```
3. `snakemake -s workflow/Snakefile --configfile config/config.yaml -c 8`

Results go to `outdir` in the config (scratch on Dandy), never into git.

## Roadmap

1. Validate the marker table: scan RefSeq organelle genomes and a panel of
   clean eukaryotic genomes, and move markers with hits to `drop` or to
   lineage-specific use.
2. Add bacteria-specific markers outside bac120 (e.g. dnaB, mur genes, lpx
   genes, tmRNA).
3. Add composition-based methods (GC and tetranucleotide outliers) and
   Tiara; compare and combine them.
4. Release a tagged version for the catalogue to install, e.g.
   `pip install git+https://github.com/GeoGenetics/contam-bench@v0.1.0`.
