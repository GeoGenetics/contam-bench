# contam-bench

Benchmarking and developing lightweight filters that find contamination in
genome assemblies (bacterial DNA in eukaryotes, human DNA in other genomes),
for the GeoGenetics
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
  plastid, apicoplast, kinetoplast, cyanelle, chromatophore) are skipped,
  because organelle genomes are of bacterial origin. Labels are read from the
  FTP `*_assembly_report.txt` or from the `sequence_report.jsonl` that
  `datasets download genome --include seq-report` provides.
- A contig with at least one marker hit is flagged.
- A genome is flagged when its flagged contigs carry at least `--min-markers`
  distinct markers.
- HMM trusted cutoffs (TC) are used when every HMM has them; otherwise an
  E-value threshold (`--evalue`).
- With `--report-evalue`, every hit down to that E-value is reported, with the
  model's TC and whether the hit passes it (`above_cutoff`). Flags still use
  only passing hits. This is for marker validation.
- Gene calling runs in parallel over contigs with `--cpus` (contigs are handed
  to the threads one by one, so chromosome-level assemblies also use all threads).

Which markers to use is defined in
`resources/markers/bac120_organelle_screen.tsv`, from the marker validation of
December 2026 (54 bacteria, 8 eukaryotes, 33,449 organelle genomes; column
`validation_2026_12` holds the measurements, `curated` the earlier
literature-based call):

- `core` (17): no passing hit in any organelle genome (the *Paulinella*
  chromatophore excluded) or eukaryote, and eukaryotic homologs, where any,
  below 20% of the trusted cutoff. Used by default.
- `extended` (6: gyrA, polA, ftsZ, recA, murD, mraY): clean, but plant, moss or
  *Plasmodium* homologs reach 36–52% of the cutoff. Not yet used for plants and
  algae.
- `drop` (97): organelle-encoded, passing in eukaryotes, too close to the
  cutoff, or not validated (the six Pfam markers).

Biological edge cases found so far (gene-rich organelles, nuclear genes of
bacterial origin, bacteria with few markers) are kept in a separate log.

Outputs per assembly: `contigs.tsv` (per contig: status, genes, coding
density, markers, flag), `hits.tsv` (marker hits) and `genome.tsv` (summary).

### Human DNA screen (`contam-filter human-scan`)

Human DNA is the most common contaminant of non-human assemblies, mostly on
small contigs and often from high-copy repeats (Breitwieser et al. 2019). The
contaminant is one known genome, so no database is needed: contigs are aligned
with minimap2 (Python binding mappy) to the human T2T genome (CHM13), which
contains the repeat-rich regions missing from GRCh38.

- A contig is flagged when at least `--min-coverage` (default 0.5) of its
  length aligns at `--min-identity` or more (default 0.95).
- `--max-contig-len` restricts the screen to small contigs (default: all).
- Build the index once with `contam-filter index-reference chm13.fa -o human.mmi`
  (about 8 GB of memory for the human genome) and pass the `.mmi` as `--reference`.
- Do not run it on primate genomes: they match human because they are related.

Outputs: `contigs.tsv` (aligned bp, coverage, identity, flag), `hits.tsv`
(all alignments) and `genome.tsv`.

## Benchmark design

The benchmark config defines **experiments**. Each has host genomes, a pool of
contaminant genomes, the methods to score and optional spike-in settings, e.g.
`bacteria_in_eukaryotes` (scored for `marker_scan`) and `human_in_bacteria`
(scored for `human_scan`). Test assemblies are named
`{experiment}__{host}__f{fraction}__s{seed}`.


`contam-filter spikein` adds fragments of contaminant genomes to a host
assembly as extra contigs (log-normal lengths; total added length = a chosen
fraction of the assembly) and writes a truth table. A fraction of 0 gives the
clean genome, which measures false positives. `contam-filter evaluate` compares a
method's per-contig flags with the truth table (precision and recall, by contig
count and by bp).

## Marker validation (`workflow/validate.smk`)

Tests whether each bac120 marker is specific to bacteria, by scanning with all
120 markers and reporting every hit:

- bacterial genomes from many phyla (sensitivity);
- all RefSeq mitochondrion and plastid genomes (any passing hit means the
  marker is organelle-encoded somewhere);
- clean eukaryotic nuclear genomes, one per lineage (organelle contigs
  skipped), to find nuclear homologs and how close they come to the cutoff.

The genomes are chosen once and committed:

```bash
contam-filter pick-genomes config/validation_request.tsv -o config/validation_panel.tsv
```

`config/validation_request.tsv` lists taxa (or accessions) and how many genomes
to take. For taxa, RefSeq reference genomes are shuffled with a fixed seed
(`--seed`, default 1) and taken one per genus, because NCBI returns them sorted
by name. The largest phyla are requested by class, so that for example
Alphaproteobacteria (the group mitochondria descend from) are included.
Review the resulting panel before committing it. Then:

```bash
snakemake -s workflow/validate.smk --configfile config/validate.yaml -c 8
```

On Dandy, run it as a SLURM job (`sbatch workflow/slurm/validate.sbatch`, from
the repository root with the environment active): shared sandbox nodes can be
too busy for the large eukaryote scans. NCBI rejects many simultaneous
`datasets` requests, so the job allows two downloads at a time and retries
failed jobs.

The workflow downloads TIGRFAM 15.0, the organelle collections and the panel
genomes (with NCBI `datasets`), scans them and writes `marker_validation.tsv`:
per marker the trusted cutoff, sensitivity in bacteria, organelle genomes with
a passing hit, the highest eukaryotic score and its lineage, the margin below
the cutoff, the table's current recommendation and a suggested one. `all_hits.tsv`
holds every hit for plotting score distributions, and `bacteria_presence.tsv`
shows which bacterial genome has which marker (reduced genomes of endosymbionts
lack some markers, which lowers sensitivity without the HMM being at fault).

Organelle records listed under `organelle_exclude` in the config do not count
against markers; their hits are shown in `excluded_organelle_hit`. Currently
this is only the *Paulinella micropora* chromatophore (NC_039737.1), filed by
RefSeq as a plastid but a recent endosymbiont that still carries most
bacterial genes.

Suggested recommendations: `drop` (passes the cutoff in an organelle genome or
in two or more eukaryotic lineages), `lineage_specific:<lineage>`,
`low_sensitivity` (found in fewer than 85% of bacteria), `check` (a eukaryotic
homolog within 20% of the cutoff) or `keep`. Thresholds are set in the config.

Tested on synthetic data only (unit tests, and the workflow run on toy files
placed where the downloads go); not yet run on real data. The six Pfam markers
of bac120 are not in the TIGRFAM library and are reported as missing.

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
conda install -c conda-forge ncbi-datasets-cli   # for the marker validation downloads
```

Tested with Python 3.13, pyrodigal 3.7, pyhmmer 0.12, mappy 2.31 and Snakemake 9;
`datasets` 18.9.0 installed on Dandy.

## Quick check on synthetic data

```bash
pytest                                                              # unit tests
snakemake -s workflow/Snakefile --configfile config/toy.yaml -c 2   # toy benchmark
```

The toy benchmark (two experiments: bacteria in a eukaryote, "human" in a
bacterium) writes `results_toy/evaluation/summary.tsv`. The toy data are
synthetic (random sequences and simulated marker families) and only check that
the code works, not how well the method performs.

## Running on real data

The real benchmark (`config/config.yaml`) runs on Dandy after the marker
validation, whose downloaded genomes and TIGRFAM library it reuses.

1. Choose the contaminant genomes: bacteria from the same groups as the
   validation panel, but none of the genomes used to validate the markers:
   ```bash
   contam-filter pick-genomes config/benchmark_contaminant_request.tsv --seed 2 \
       --exclude config/validation_panel.tsv -o config/benchmark_contaminants.tsv
   ```
   Review the table, then commit it.
2. Run (two downloads at a time, as NCBI rejects more):
   ```bash
   snakemake -s workflow/Snakefile --configfile config/config.yaml -c 32 --resources ncbi=2
   ```

Hosts and contaminants can be given by NCBI accession (downloaded into
`genomes_dir`, with the sequence report required for hosts) or by file. Each
method whose name starts with `marker_scan` is a variant with its own markers,
extracted once from `hmm_library` (here `marker_scan`: core;
`marker_scan_extended`: core + extended). `summary.tsv` reports precision and
recall per test assembly, and recall of contaminant contigs by length
(`recall_lt3kb`, `recall_3to10kb`, `recall_ge10kb`). Results go to `outdir`
(scratch on Dandy), never into git.

## Roadmap

1. Validate the marker table: done (December 2026), see Methods. Next: check
   the extended markers on PhyloNorway plant genomes.
2. Add bacteria-specific markers outside bac120 (e.g. dnaB, mur genes, lpx
   genes, tmRNA).
3. Add composition-based methods (GC and tetranucleotide outliers) and
   Tiara; compare and combine them.
4. Human screen: run `human_in_bacteria` on real bacterial genomes with CHM13,
   including repeat-rich human fragments.
5. Adapter, vector and phiX screen.
6. Release a tagged version for the catalogue to install, e.g.
   `pip install git+https://github.com/GeoGenetics/contam-bench@v0.1.0`.
