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
- Tandem repeats are not searched. Prodigal reads through satellites and
  microsatellites (no stop codon in the repeat unit), and the repetitive peptide
  can pass a family's gathering cutoff by chance. A gene whose own DNA has a
  16-mer uniqueness (distinct / all 16-mers) below `--min-gene-uniqueness`
  (default 0.5; real genes are close to 1) still counts in the gene-structure
  features but gets no HMM search; `n_repeat_genes` in `contigs.tsv` counts them.
  Found in *Suaeda* (PhyloNorway): 9 GC-rich contigs flagged by families were a
  42 bp satellite, an `ATGGCAG` microsatellite and a 12 bp repeat (contig
  uniqueness 0.003-0.09).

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

Outputs per assembly: `contigs.tsv` (per contig: status, GC, genes, coding
density, Shine-Dalgarno fraction, mean gene score, markers, flag), `hits.tsv`
(marker hits) and `genome.tsv` (summary).

**What the benchmark showed (December 2026).** No false positives in any
host, clean or spiked. But only ~3% of spiked contaminant contigs (~5% of the
bp) carry a marker: a bacterial genome has one core marker per ~250 kb, so a
5 kb fragment rarely holds one. The scan is therefore a reliable
genome-level alarm, not a cleaner. Its detection limit is set by the absolute
amount of bacterial DNA (roughly 250 kb or more), not the percentage: 1% of
yeast or Plasmodium was missed. Core + extended markers give ~30% more recall
than core alone, still without false positives.

### Known contaminated assemblies (`resources/contaminated_assemblies.tsv`)

One row per assembly found to be contaminated, by us or in the literature:
accession, organism, source, contaminant, evidence, extent, when and how it was
found, reference and handling. Meant to be read by the catalogue pipeline (as
an exclusion or cleaning list); the biology behind each case is in the
edge-case document. Add a row whenever a method or a paper finds a new case.

### Bacteria-only protein families (`workflow/families.smk`)

The 23 markers are phylogenetic markers: universal and single-copy, so a
bacterial genome carries one about every 250 kb. A contamination marker only
needs to be absent from eukaryotic nuclei and organelles and common in
bacteria. `families.smk` tests every Pfam family for this on NCBI's annotated
protein sets:

1. all of Pfam against the 54 validation bacteria (gathering cutoffs);
2. families passing in at least one bacterium against a broad eukaryote panel
   (`config/eukaryote_screen_request.tsv`: ~80 genomes over 58 lineages, picked
   with `pick-genomes --annotated`, the 8 calibration hosts excluded so they
   stay an independent test) and all RefSeq mitochondrion and plastid proteins;
3. `family-report`: a family is kept when it passes in at least 5% of the
   bacteria, in no eukaryote and no organelle (Paulinella excluded), and its
   best eukaryote and organelle scores stay below 80% of its cutoff.

Panel quality control: before the report, 11 core bac120 markers
(`resources/markers/panel_qc_markers.tsv`: dnaA, dnaN, dnaG, holA, trmD, ruvA,
ruvB, recR, nusA, nusG, tsaB) are searched in each panel eukaryote's proteins
(trusted cutoffs); any of them means bacterial contamination and the genome is
left out (`report/panel_qc.tsv`). The other 6 core markers are not used: tig,
yqgF and radA pass in the annotated proteins of every land plant (plastid-
targeted nuclear genes), and smpB, uvrB and uvrC in red algae, diatoms and
Guillardia. Our DNA-based marker validation missed this because Prodigal
splits intron-containing genes into low-scoring pieces; intron-poor genomes
(red algae, diatoms) would be wrongly flagged by these six on DNA too. In the first run (December 2026) the brown alga
*Ectocarpus* sp. (GCA_964200275.2) alone removed 1,386 families (DNA
polymerase III beta, NusA, RuvA/B, PriA...) and the moss *Sphagnum balticum*
(GCA_965153435.1) 107 (DnaA, ParB, FliD...); without them 2,655 families are
kept and median coverage rises from 6.7% to 14.7%.

`report/rarefaction.tsv`: families that would be kept after k eukaryotes in
random order (20 orders). A curve still falling at the full panel means more
eukaryote genomes would still find eukaryotic homologs.

The kept families are scanned on DNA as `marker_scan_families` (Pfam,
`cutoff: gathering`): on the calibration assemblies for false positives (the 8
hosts were left out of the screen) and on the benchmark for recall (its 52
contaminants were not used to choose the families). Recall on the calibration
contaminants is optimistic, since the families were chosen on those bacteria.

Outputs (`report/`): `families.tsv` (every family with its decision:
keep, eukaryote, organelle, near_cutoff, rare_in_bacteria), `bacteria_only.tsv`
(the kept families as a markers table) and `coverage.tsv` (per bacterium, the
fraction of its proteins carrying a kept family; with fraction f, a contig with
k genes carries at least one with probability about 1 - (1 - f)^k).

### Gated families (`contam-filter gated-families`)

Family scan result (December 2026): ~49% of bacterial contigs found (82% of
those >= 10 kb) on the 52 benchmark bacteria not used to choose the families,
but rare false hits on host DNA (0.006-0.1% of 5 kb host fragments) add up on
long contigs: 22 of 24 human chromosomes carry one, and 3 or more distinct
families hit every clean host but yeast. Half of the false hits come from three
families hitting the same host many times (PRD 64x in antelope and moss,
FtsQ_DivIB_C 23x in human, HflC_C 14x in moss), most likely repeated sequence.

So the two parts are combined:
1. **Gate:** a genome counts as contaminated only when at least
   `gate_min_markers` of the 11 strict core markers pass (from a marker scan's
   hits). In a clean genome nothing is flagged.
2. **Inside contaminated genomes:** a contig is flagged when at least
   `min_density` of its genes carry a bacteria-only family, so a long host
   contig with a stray hit among thousands of genes is kept.

Variants: `gated_families` (gate 3, density 5%), `gated_families_g1` (gate 1),
`gated_families_d10` (density 10%). They reuse the scans' hits; no new gene
calling.

### Fast gate on long ORFs (`contam-filter gate-bench`)

The gate only asks whether an assembly carries a strict core marker, and
bacterial genes have no introns, so it does not need Prodigal: every
stop-to-stop ORF of at least 100 codons in the six frames is translated and
searched with the marker HMMs (trusted cutoffs; organelle contigs, contigs
< 1 kb and tandem-repeat ORFs skipped as in the scan). Prodigal would then run
only on assemblies where the gate opens, for the family step.

First benchmark (20 Dec 2026, 12 assemblies, 32 cores): the ORF gate gives the
same verdict and the same markers as the Prodigal scan on all 12 (human, Arabidopsis
and Chlamydomonas clean and with 1% bacteria; 4 contaminated and 2 clean PhyloNorway
assemblies). Speed was the same order (human 14 vs 15-17 Gb/h): Prodigal is not the
bottleneck, as pyrodigal alone runs ~0.8 Mb/s per core. GC-rich genomes have far more
long ORFs (stops are AT-rich: Chlamydomonas 549,000 ORFs vs 156,000 genes). Since
then: the HMM search is split over sequence chunks when there are fewer HMMs than
threads (pyhmmer parallelises over HMMs: 11 markers kept at most 11 cores busy),
the repeat check runs on hits only, and bench.tsv reports the time spent reading
(t_read), calling genes or finding ORFs (t_genes, summed over threads) and
searching (t_hmm). Second run (human, Chlamydomonas, Claytonia): ORF gate 60, 41
and 8 Gb/h vs Prodigal scan 15, 6 and 6 Gb/h; with the HMM search fixed, Prodigal is
the costly step (10,262 vs 692 core-seconds on human). Short contigs are now scanned
in packs of ~4 Mb (one N between contigs, which ends every ORF, so the ORFs are
unchanged): 12x faster on a skim-like test of 20,000 contigs. FASTA files are read
in 64 MiB blocks (`read_fasta_bytes`), with line breaks removed per record.
Reading the human genome on Dandy took 70 s although `cat` reads it in 7 s: 63 s
went to the kernel handing out fresh memory for every large object. Every
`contam-filter` command now first tells glibc's malloc to reuse its memory
(`memory.tune_malloc`, through mallopt): 22 s, 9 s of it in the kernel. `gate-bench` measures this on
real assemblies and checks that both give the same markers:

```bash
# manifest: genome <tab> fasta <tab> assembly_report (may be empty)
contam-filter gate-bench manifest.tsv --hmms TIGRFAMs.hmm \
    --markers-table resources/markers/panel_qc_markers.tsv --recommendation qc \
    --cpus 32 -o gate_bench
```

ORFs longer than 40,000 residues are not searched (`n_long_orfs` in bench.tsv):
stop-free repeat arrays such as (AT)n or centromeric satellites in chromosome-level
assemblies otherwise give "ORFs" over pyhmmer's 100,000-residue limit, which ended
57 of 194 batches of the catalogue test build (Dec 2026); titin is ~35,000 aa, a
marker 300-900 aa. gate-bench prints each genome before scanning it, and a genome
that fails gets a row with its error instead of ending the run.

`bench.tsv`: seconds and Gb/h per assembly and method; `compare.tsv`: whether the
gate verdicts agree, markers and marker-carrying contigs found by one way only.

### Reviewing gate hits (`marker_contigs`, `contig-report`)

`bench.tsv` lists the contigs that carry markers (`marker_contigs`, e.g.
`contig1:TIGR00084,TIGR00635;contig7:TIGR00362`), for contig-level comparison with
other screens (e.g. FCS-GX EXCLUDE/TRIM/FIX/REVIEW). `contig-report` gives, for
those contigs (or any listed with `--contigs`), length, GC, the assembly's
length-weighted median GC, coding density in 5 kb windows and a class:
`bacterial` (>= 80% of full windows gene-dense, >= 0.7, or GC >= 0.05 from the
host's with the sparse windows at the dense windows' GC: bacterial genomes have
some sparse stretches such as rRNA operons and prophages; a free contaminant,
remove), `possible_integrant` (the marker sits in a block of >= 3 gene-dense
windows, >= 15 kb, and >= 20% of the contig is sparse windows at the host's GC,
as for Wolbachia inserted in Drosophila ananassae: flag, do not remove), `host_context` (the marker sits in a
short dense stretch inside a mostly host-like contig: one gene in host sequence, a
chance hit or a single transferred gene), `host_like` or `unclear`. The marker
positions (column `marker_positions`) come from `--hmms`; without them a mixed
contig is `unclear`. Windows shorter than half a window (contig ends) do not count,
and for contigs over 200 windows only the windows near the markers are written
(`start_kb:density`), so the report stays readable by csv. First run on the 529
open genomes of the FCS-GX sample (28 Dec 2026, earlier rule): 5,969 marker
contigs, 4,518 (76%) bacterial along their whole length; with the marker
neighbourhood rule 238 host_context and 447 possible_integrant, many of them whole
bacterial chromosomes (e.g. a 3.6 Mbp contig with all 11 markers, GC +0.16) with a
few sparse stretches, which led to the fraction and GC rule above (columns
dense_fraction, sparse_fraction, gc_dense, gc_sparse).

```bash
contam-filter contig-report genome.fna.gz --hmms TIGRFAMs.hmm \
    --markers-table resources/markers/panel_qc_markers.tsv -o contigs.tsv --cpus 32
contam-filter contig-report genome.fna.gz --marker-contigs "<marker_contigs from bench.tsv>" -o contigs.tsv
```

### Detection curve and length profile (`detection-curve`, `length-profile`)

The gate finds a marker when most of a marker gene (0.55-1.8 kb) lies in one
contig, so its sensitivity falls with contig length (at ~0.55 kb contigs it found
5% contamination but not 1%; at 5 kb, 1%). The aim is a catalogue filter on the
fraction of bases in contigs >= L, with L set by the gate, in place of the contig
N50 rule. `detection-curve` spikes fragments of chosen median lengths into a clean
host at several contamination levels and seeds and runs the gate; `curve.tsv` has
one row per run, `summary.tsv` the gate-open rate and markers per length and
level. `length-profile` gives N50, N90 and the fraction of bases in contigs >= L
for every assembly of a manifest.

```bash
contam-filter detection-curve host.fa --bacteria b1.fna.gz b2.fna.gz ... \
    --hmms TIGRFAMs.hmm --markers-table resources/markers/panel_qc_markers.tsv \
    --cpus 32 -o detection_curve
contam-filter length-profile manifest.tsv -o length_profile.tsv
```

### Real data: PhyloNorway with GENEX (`config/phylonorway.yaml`)

GENEX (Oskolkov et al. 2025) aligned microbial pseudo-reads (GTDB 214) to the
1,323 PhyloNorway contig-level assemblies and published the covered regions
(doi:10.17044/scilifelab.28380476, `phylonorway_cont_regions.bed.gz`). It used
the 20250127 snapshot (one bgzipped FASTA of ~311 million contigs named
AP_<number><8-digit contig>.1; every <number> belongs to one assembly).

Truth per contig >= 1 kb: >= 90% covered by GENEX = contaminant, 0% = plant,
otherwise ambiguous (left out of the scores, counted as n_ambiguous). GENEX
marks microbial-like sequence, so it is a reference, not ground truth.

GENEX misses bacteria with no close genome in GTDB 214. In *Suaeda*
(genome_126913) the gated method flags 472 contigs that GENEX calls clean (precision 0.66 against GENEX). By gene structure they look
bacterial (coding density 0.94, gene score 75, vs 0.90 / 68 for GENEX-confirmed
contaminant contigs and 0.78 / 49 for plant contigs); the longest (62 kb) carries
type IV prepilins and secretion/conjugation ATPases and a 13.9 kb intron-less
ORF. A small part were tandem repeats, now excluded (see the marker scan).

```bash
G=/projects/caeg/scratch/qct100/contam-bench/genex
contam-filter genex-index --bed $G/phylonorway_cont_regions.bed.gz \
    --fai /datasets/caeg_dataset/references/phylo_norway/phylo_norway.fas.gz.fai -o $G/assemblies.tsv
contam-filter genex-select $G/assemblies.tsv -o config/phylonorway_selection.tsv   # review, commit
snakemake -s workflow/Snakefile --configfile config/phylonorway.yaml -c 32
```

### Gene structure (`contam-filter gene-structure`)

Bacterial genomes are ~85-90% protein-coding, have no introns, and most genes
start a few bases after a Shine-Dalgarno motif (AGGAGG and variants), where the
ribosome binds the mRNA. Plant and animal DNA is mostly non-coding, genes are
split by introns, and eukaryotic ribosomes scan from the mRNA cap, so there is
no Shine-Dalgarno signal. Prodigal run on eukaryotic DNA finds few, short,
low-scoring genes. Every bacterial contig with a few genes shows this, not only
the rare contigs with a marker.

The features come from the gene calls of the marker scan (its `contigs.tsv`),
so no second gene calling is needed. A contig is flagged when it has at least
`--min-genes` genes, coding density of at least `--min-coding-density`, and a
Shine-Dalgarno fraction of at least `--min-rbs-fraction`. `--mode either`
flags marker OR structure (the combined method).

Expected edge cases: compact eukaryotes (yeast is ~70% coding with few
introns), bacteria that rarely use Shine-Dalgarno motifs (Bacteroidota,
Cyanobacteria, CPR), short contigs with one or two genes.

Thresholds are chosen on a calibration set (`config/calibration.yaml`): the
54 validation-panel bacteria spiked into the 8 hosts, with the hosts cut into
pieces like the contaminants, so false positives are measured on short host
contigs. `contam-filter feature-report` writes the feature distributions
(`quantiles.tsv`) and recall and false-positive rate over a threshold grid
(`grid.tsv`). The chosen thresholds are then tested on the benchmark
contaminants, which were not used to choose them.

**Calibration result (December 2026).** At the provisional thresholds the
method finds ~70% of contaminant contigs (~82% of bp), against 2-3% for the
markers, but it also flags 1.8-29% of host contigs: yeast is genuinely
gene-dense, GC-rich DNA (Chlamydomonas) has long chance open reading frames,
and in mammals the false positives are thought to be retrotransposons.

**Diagnosis result (December 2026)** (see below). False positives have three
causes: retrotransposons (moss 74%, fly 46%, Arabidopsis 37% of false
positives carry a transposon family, against 30%, 10% and 7% of unflagged host
contigs); real genes in gene-dense genomes (yeast, Plasmodium); and genes with
no known protein family (human, antelope, Chlamydomonas), likely chance open
reading frames in GC-rich DNA or in tandem repeats.

**Second set of features** (scan with `--transposon-hmms`), one for each cause:
- genes with a transposon family from `resources/markers/transposon_pfam.tsv`
  (Pfam, gathering cutoffs; bacterial insertion-sequence families excluded)
  are left out: `n_te_genes`, `coding_density_no_te`;
- `strong_rbs_fraction`: Shine-Dalgarno motifs of 4 or more consecutive bases
  only (in random 64% GC DNA even these are common, so expect little help there);
- operon features: `same_strand_fraction`, `tight_fraction` (same-strand
  neighbours at most 20 bp apart or overlapping) and `longest_strand_run`;
- `kmer_uniqueness`: distinct / all 16-mers in the first 100 kb, about 1 for
  ordinary DNA of any GC content and low for tandem repeats;
- `coding_density_excess` (in the feature report): coding density without
  transposons minus the median of the contig's own assembly.

The feature report adds `auc.tsv`: per host, how well each feature separates
bacterial from host contigs with at least 3 genes (1 = perfectly, 0.5 = not
at all), and `medians.tsv`.

### False-positive diagnosis (`contam-filter diagnose`)

Samples three groups of contigs from a test assembly: host contigs the method
flagged, host contigs it did not flag, and bacterial contigs it flagged. Their
genes are searched against all of Pfam (gathering cutoffs). `domains.tsv`
ranks Pfam families by how much more often they occur on false positives than
on unflagged host contigs (sampled with the same gene-count distribution as the
false positives); `summary.tsv` gives, per group, the fraction with a
transposon-related domain and the fraction that would still be flagged after
transposon genes are left out of the coding density. Enabled by the
`diagnose:` section of `config/calibration.yaml`.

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

With `fragment_host: true` (spike-in setting), the host assembly is first cut
into pieces with the same length distribution as the added fragments;
organelle sequences named in the sequence report are kept whole. This tests
per-contig methods on many short host contigs, as in draft assemblies.
An experiment can take only the rows of one `group` from a panel table
(`contaminant_group`), and can name a method (`features_from`) whose gene
features are summarised by `feature_report`.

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
3. Gene structure: calibrate thresholds (`config/calibration.yaml`), then
   test on the benchmark contaminants with fragmented hosts.
4. Composition: extend from marker- or structure-flagged contigs to contigs
   with the same GC and tetranucleotide signature; compare with Tiara.
5. Human screen: run `human_in_bacteria` on real bacterial genomes with CHM13,
   including repeat-rich human fragments.
6. Adapter, vector and phiX screen.
7. Release a tagged version for the catalogue to install, e.g.
   `pip install git+https://github.com/GeoGenetics/contam-bench@v0.1.0`.
