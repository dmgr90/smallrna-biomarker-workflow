# Small RNA-seq biomarker workflow: plasma miRNAs in colorectal cancer

A small, reproducible small RNA-seq workflow built with **Snakemake** and **Docker**. It
goes from public raw reads to a table of plasma miRNAs tested for differential abundance
between colorectal cancer patients and healthy controls, with multiple-testing correction.

It is a demonstration project, sized to run on a laptop (4 cores, 16 GB RAM) in about
20 minutes. Each step is documented with the reasoning behind its parameters.

**Result in one sentence:** with 12 patients and 12 controls, no miRNA passes a 5% false
discovery rate, but the two miRNAs highlighted by the original study (miR-1343-3p and
miR-125a-5p) rank 3rd and 4th of 382 and are lower in cancer, as published. Details are in
[Results](#results).

```mermaid
flowchart LR
    A[ENA FASTQ] --> B[download<br/>first 4 M reads]
    B --> C[cutadapt<br/>adapter, quality, length]
    B --> Q1[FastQC raw]
    C --> Q2[FastQC trimmed]
    M[miRBase] --> R[hairpin reference<br/>+ mature coordinates]
    R --> I[Bowtie index]
    C --> D[Bowtie 1 + count_mirnas.py]
    I --> D
    D --> E[count matrix]
    D --> N[reads that are not miRNA]
    O[Ensembl ncRNA + GtRNAdb] --> P[Bowtie 1 + classify_reads.py]
    N --> P
    P --> S[RNA-class breakdown]
    E --> F[DESeq2<br/>BH FDR, PCA, volcano]
    Q1 --> G[MultiQC report]
    Q2 --> G
    C --> G
    D --> G
```

## Repository layout

| Path | Content |
|---|---|
| `workflow/Snakefile` | The workflow: one rule per step |
| `workflow/scripts/` | Python scripts for reference building and counting, R script for statistics |
| `config/config.yaml` | All parameters (adapter, length filter, thresholds, design formula) |
| `config/samples.csv` | The 24 samples with condition, sex and age |
| `config/ena_runs.tsv` | Download addresses from the European Nucleotide Archive |
| `Dockerfile`, `environment.yml` | The software environment |
| `example_results/` | Count matrix, mapping statistics, DESeq2 table and RNA-class table from my run |
| `docs/figures/` | Figures shown below |

## The data

| | |
|---|---|
| Study | Yuan et al. 2016, *Sci Rep* 6:19413, [doi:10.1038/srep19413](https://doi.org/10.1038/srep19413) |
| Accession | GEO GSE71008, SRA SRP061240 |
| Material | RNA from plasma extracellular vesicles, 192 people |
| Library | NEBNext Multiplex Small RNA kit, gel size selection, single-end Illumina |
| Subset used here | 12 healthy controls, 12 colorectal cancer (CRC) patients, first 4 million reads each |

The 24 samples are listed in `config/samples.csv`. They were drawn at random with a fixed seed
from donors aged 40 to 75, six men and six women per group. The CRC samples come from the
groups titled `3S` and `4S` in GEO. The paper has 25 patients per stage I to IV and GEO has 25
samples per title group `1S` to `4S`, so these are assumed to be stages III and IV. GEO does
not state this explicitly.

## From blood draw to FASTQ: wet-lab steps that shape the analysis

Every choice at the bench leaves a trace in the data. This section lists the steps of the
original study that matter for the analysis decisions made here. All protocol details are
from the Methods of Yuan et al. 2016 unless stated otherwise.

| Wet-lab step | What was done | Consequence for the analysis |
|---|---|---|
| Blood collection | Plasma separator tubes, centrifuged at 2,000 x g within 2 h, stored at -80 °C | Delay and handling affect haemolysis and platelet contamination. Red blood cells release miR-16-5p and miR-451a, so their levels are a pre-analytical quality signal, not only biology. The authors note that miR-16-5p can rise 20 to 30 fold in haemolysed samples. |
| Vesicle enrichment | Thromboplastin D, then ExoQuick polymer precipitation of extracellular vesicles | The material is EV-enriched plasma RNA, not total cell-free RNA. Profiles are not directly comparable with studies on whole plasma or serum. Precipitation also co-isolates non-vesicular material. |
| RNase treatment | RNase A (10 µg/ml, overnight, 4 °C) before pelleting, to remove free RNA | RNA outside vesicles is depleted before extraction. This is a depletion of unprotected RNA in general, not a targeted removal of specific abundant miRNAs. It is one reason the top miRNAs here differ from typical whole-plasma lists. |
| RNA extraction | miRNeasy Micro kit with DNase I; 2 to 10 ng RNA input per library | Very low input. Libraries have low complexity and many adapter dimers: in the test sample 25% of reads were shorter than 17 nt after trimming. Extraction date was one of two batch variables the authors found. |
| Library preparation | NEBNext Multiplex Small RNA kit: 3' adapter ligation, RT primer hybridisation, 5' adapter ligation, 10 PCR cycles | Defines the adapter that cutadapt removes. Ligation requires a 5' phosphate and 3' hydroxyl, which enriches for Dicer products such as miRNAs and under-represents degradation fragments with other end chemistry. Ligation with fixed-sequence adapters is also sequence-biased, so read counts do not rank miRNAs by true abundance; comparisons of the same miRNA between samples remain valid (Giraldez et al. 2018, [doi:10.1038/nbt.4183](https://doi.org/10.1038/nbt.4183)). No unique molecular identifiers are described, so PCR duplicates cannot be told apart from independent molecules and reads are not deduplicated. |
| Size selection | 140 to 160 bp band cut from a 5% polyacrylamide gel (insert of about 20 to 40 nt) | Sets the insert length window, hence the 17 to 35 nt filter. Gel cutting is manual, and the gel date was the second batch variable: the miRNA share was higher in the first 19 of 40 gels. Longer RNA classes are excluded by design. |
| Pooling and sequencing | 12 libraries per lane, Illumina HiSeq 2000 (per the paper; the GEO record lists "Illumina Genome Analyzer"), single-end, 51 nt reads (read length measured from the downloaded data) | Reads are longer than the inserts, so nearly every read runs into the 3' adapter (98.9% in the test sample). Reads without adapter are discarded as non-small-RNA. Each library was sequenced in two runs. |
| Study design | The 192 subjects were randomised across extraction, library preparation, gel and pooling | Randomisation prevents batch from being fully confounded with disease, but the batch labels were not deposited, so batch adds unexplained variance here and cannot be modelled. |

Two points follow for interpretation. First, a difference between cancer and control in
this data is a difference in RNase-protected, precipitable plasma RNA as captured by one
ligation-based kit. Second, a candidate found here would need confirmation with an
independent method (for example RT-qPCR) and in samples handled under a fixed
pre-analytical protocol.

## How to run

Requirements: Docker, and about 6 GB of free disk space.

```bash
# 1. Build the image (once). All tools are installed inside it.
docker build -t mirna-pilot .

# 2. Run the whole workflow inside a container.
docker run --rm -v "$PWD":/work mirna-pilot snakemake --cores 6
```

Useful variations of step 2: add `-n` for a dry run that only lists what would be done, or
name a target file such as `results/multiqc/multiqc_report.html` to stop there.

Note for Windows drives mounted in WSL (`/mnt/d/...`): Snakemake cannot set permissions on
its bookkeeping folder there. Keeping that folder in a Docker volume solves it:

```bash
docker run --rm --user root -v "$PWD":/work -v smk_meta:/work/.snakemake mirna-pilot snakemake --cores 6
```

Versions used for the results below: Snakemake 9.27.2, Python 3.12.16, cutadapt 5.2,
FastQC 0.13.0; miRBase as downloaded on 2026-12-12 (1,861 human hairpins, 2,789 mature
miRNAs). Mature miRNA names follow that release, which adds the arm to names that older
releases wrote without it (for example `hsa-miR-451a-5p`, `hsa-miR-543-3p`).

## Design choices

- **Snakemake** over Nextflow: the workflow is file-based and small, the helper scripts are
  Python, and rules written from scratch show the logic more directly than a call to an
  existing pipeline. For production use on many cohorts, nf-core/smrnaseq (Nextflow) would be
  the established alternative to evaluate.
- **One Docker image** for all steps, built from `environment.yml`, with Snakemake running
  inside the container. Per-rule containers or conda environments scale better for large
  pipelines; a single image is simpler to build and reason about at this size.
- **Code and data outside the image.** The project folder is mounted at run time, so the
  image holds only software and does not need rebuilding when the workflow changes.
- **All parameters in `config/config.yaml`**, none hard-coded in rules.
- **`temp()` on raw FASTQ files**, so disk use stays at a few GB.

## The steps

| # | Rule | Tool | What it does |
|---|------|------|--------------|
| 1 | `download` | curl | Streams each FASTQ from ENA, keeps the first 4 M reads |
| 2 | `fastqc` | FastQC | Read quality before and after trimming |
| 3 | `cutadapt` | cutadapt | Removes the 3' adapter, filters by quality and length |
| 4 | `mirbase`, `build_reference`, `bowtie_index` | Python, Bowtie | Human miRNA hairpin reference |
| 5 | `map_and_count` | Bowtie 1, Python | Aligns reads, counts per mature miRNA |
| 6 | `merge_counts` | pandas | miRNA x sample count matrix |
| 7 | `multiqc` | MultiQC | One QC report for all samples |
| 8 | `deseq2` | DESeq2 (R) | Differential abundance, FDR, plots |
| 9 | `other_rna_download`, `build_other_reference`, `bowtie_index_other`, `classify_other`, `rna_class_breakdown` | Bowtie 1, Python, R | Assigns the reads that are not miRNA to other RNA classes |

### 1. Download
ENA mirrors SRA and serves plain FASTQ files over HTTPS, so no SRA toolkit is needed. Each
library was sequenced in two runs; only the first run is used, and of that at most the first
4 million reads, to fit a laptop. The original libraries have about 12.5
million reads, and the authors report that miRNA detection saturates near 10 million, so this
subset detects fewer low-abundance miRNAs. The first reads of a run are also not a random
sample of it. Raw files are marked `temp()` and deleted once trimmed.

### 2. Quality control
FastQC reports per-base quality, read length and adapter content. In small RNA-seq the raw
reads are *expected* to be full of adapter: a miRNA is about 22 nt and the read is longer, so
the sequencer runs into the 3' adapter. After trimming, the length distribution should peak
near 22 nt (miRNAs); the original study also saw a peak near 29 to 30 nt that it assigned to
piRNAs.

### 3. Adapter trimming
cutadapt removes the NEBNext 3' adapter and low-quality 3' ends (Q < 20). Reads in which no
adapter was found are discarded, because the insert was then longer than the read and cannot
be a complete miRNA. Reads shorter than 17 nt map ambiguously, and reads longer than 35 nt
are not miRNAs, so both are dropped.

### 4. Reference
Reads are aligned to human miRNA hairpins from miRBase, not to the genome. For a
miRNA-only question this is fast, needs megabytes instead of gigabytes, and is the classic
approach. The cost: reads from other RNA classes are ignored here, and a fragment of another
RNA that happens to match a hairpin could be miscounted. A genome-based tool such as
ShortStack would be the next step.

### 5. Mapping and counting
Bowtie 1 is an ungapped aligner made for short reads. Settings: at most one mismatch
(`-v 1`), sense strand only (`--norc`), and all equally good hits reported
(`-a --best --strata`). The script `count_mirnas.py` then assigns each read to the mature
miRNA it overlaps by at least 15 nt. Reads matching several hairpins that give the same
mature miRNA (let-7a-1, -2, -3) count once. Reads matching mature miRNAs that cannot be told
apart (miR-199a-3p and miR-199b-3p) count once for a merged feature `A|B`. Mapping to
hairpins lets isomiRs, which are a few nt longer or shifted, still align.

### 6 and 7. Count matrix and QC report
`results/counts/mirna_counts.tsv` is the input for statistics.
`results/counts/mapping_stats.tsv` shows how many reads were assigned per sample.
`results/multiqc/multiqc_report.html` collects all QC in one page.

### 8. Statistics
- **Filtering.** A miRNA is kept only if it has at least 10 reads in at least 6 samples.
  The rest carry no usable information and every extra test makes the correction stricter.
- **Normalisation.** Libraries differ in depth. DESeq2 estimates one size factor per sample
  (median of ratios), which is robust as long as most miRNAs do not change. In plasma, where
  a few miRNAs dominate the library, this assumption deserves a look, not blind trust.
- **Model.** Counts are modelled per miRNA with a negative binomial GLM and the design
  `~ sex + condition`: the cancer effect is tested after accounting for sex. Dispersion
  estimates borrow information across miRNAs, which matters with 12 samples per group.
- **Multiple testing.** A few hundred miRNAs are tested. At p < 0.05 about 5% of them would
  be called significant by chance alone. The Benjamini-Hochberg procedure controls the false
  discovery rate: among miRNAs with adjusted p < 0.05, at most 5% are expected to be false
  positives. Bonferroni, which controls the chance of even one false positive, is reported
  next to it for comparison.
- **Diagnostics.** PCA of variance-stabilised counts, a p-value histogram and a volcano plot.

### 9. RNA-class breakdown
Reads that did not align to a miRNA hairpin are aligned to a second reference: all human
non-coding RNA transcripts from Ensembl plus the tRNA genes from GtRNAdb, with CCA added to
the 3' end because mature tRNAs carry it and the genome does not. Each read gets one class.
A read that fits several classes goes to the first one in this order: rRNA, tRNA, Y RNA,
snRNA, snoRNA, misc RNA, other miRNA precursor, lncRNA. This step is a quality check of
library composition, not a quantification for testing. piRNAs and mRNA fragments are not in
the reference, so they end up as unassigned.

## Results

Numbers are from my run on 2026-12-13. The tables behind them are in `example_results/`.

### Quality control

| Metric (24 samples) | Minimum | Median | Maximum |
|---|---|---|---|
| Raw reads used (million) | 1.5 | 4.0 | 4.0 |
| Reads containing the 3' adapter | 94.0% | 98.5% | 99.7% |
| Reads shorter than 17 nt after trimming | 6.7% | 22.9% | 38.1% |
| Reads passing all filters | 54.9% | 72.8% | 89.2% |
| Trimmed reads assigned to a mature miRNA | 17.3% | 26.5% | 41.1% |

- Almost every read contains the adapter, as expected when the insert is shorter than the
  51 nt read. The adapter sequence and the library type are therefore right.
- A fifth of the reads are too short to use. These are adapter dimers and degraded
  fragments, typical for libraries made from 2 to 10 ng of RNA.
- About a quarter of the usable reads are miRNA. The other three quarters are described in
  the RNA-class breakdown below.
- One sample (GSM1825100) has only 1.5 million raw reads in its first sequencing run and
  0.8 million after trimming. It was kept; DESeq2 size factors account for depth.
- 1,223 miRNA features have at least one read. The ten most abundant take 55% of all miRNA
  reads, led by miR-99a-5p (13.7%), which is also the most abundant miRNA in the original
  study. The red blood cell miRNAs miR-451a-5p and miR-16-5p rank 35th and 64th. In whole
  plasma they are usually among the most abundant, so their low rank fits a preparation
  that enriches vesicles and removes unprotected RNA.

### What else is in the libraries

![RNA classes](docs/figures/rna_class_breakdown.png)

| RNA class (% of trimmed reads, 24 samples) | Minimum | Median | Maximum |
|---|---|---|---|
| tRNA | 15.1 | 35.4 | 49.5 |
| miRNA | 17.3 | 26.5 | 41.1 |
| lncRNA | 1.6 | 2.0 | 2.9 |
| Y RNA | 0.9 | 1.2 | 2.4 |
| rRNA | 0.6 | 1.0 | 1.4 |
| snRNA, snoRNA, misc RNA, other miRNA precursor (sum) | 0.4 | 0.7 | 1.2 |
| Unassigned | 23.4 | 31.5 | 45.6 |

- tRNA fragments are the largest class, larger than miRNA in most samples. So miRNAs are
  not the main content of these libraries, even after size selection for miRNA-sized inserts.
- Ribosomal RNA is about 1%. A high share would point to degraded cellular RNA, so this
  speaks for clean preparations.
- About a third of the reads match nothing in the reference. They can be piRNAs, mRNA or
  intron fragments, non-human sequences or reads with more than one mismatch. A genome
  alignment would be needed to tell these apart.
- The original study reports about 40% miRNA and a similar share of piRNA among its mapped
  reads. I did not use a piRNA database. Many database piRNAs found outside the germline
  are fragments of tRNAs and other non-coding RNAs (Tosar et al. 2018,
  [doi:10.1038/s42003-017-0001-7](https://doi.org/10.1038/s42003-017-0001-7)), so part of
  what is tRNA here may be counted as piRNA there. I did not test this.
- The composition varies a lot between samples (tRNA from 15% to 49%) but is similar in
  patients and controls. The variation therefore looks technical or individual, not
  disease related. It matters for the statistics: when another class takes more of the
  library, fewer reads are left for miRNAs in that sample.

### Differential abundance

| | |
|---|---|
| miRNA features detected | 1,223 |
| Tested after the count filter | 382 |
| Raw p < 0.05 | 73 (about 19 expected by chance) |
| Benjamini-Hochberg FDR < 0.05 | 0 (smallest adjusted p = 0.072) |
| Bonferroni < 0.05 | 0 |

Top ten by p-value (CRC against control, negative = lower in cancer):

| Rank | miRNA | Mean count | log2 fold change | p | BH-adjusted p |
|---|---|---|---|---|---|
| 1 | miR-199a-5p | 48 | -1.09 | 2.7e-04 | 0.072 |
| 2 | miR-130a-3p | 167 | +0.26 | 7.1e-04 | 0.072 |
| 3 | **miR-1343-3p** | 68 | -0.56 | 7.8e-04 | 0.072 |
| 4 | **miR-125a-5p** | 1,323 | -0.63 | 9.6e-04 | 0.072 |
| 5 | **miR-543-3p** | 344 | -0.65 | 1.3e-03 | 0.072 |
| 6 | miR-335-3p | 14 | -0.87 | 1.3e-03 | 0.072 |
| 7 | miR-22-3p | 43,482 | +0.52 | 1.3e-03 | 0.072 |
| 8 | miR-497-5p | 95 | +0.40 | 1.6e-03 | 0.076 |
| 9 | miR-181d-5p | 1,621 | +0.23 | 1.9e-03 | 0.076 |
| 10 | miR-30a-5p / miR-30e-5p (merged) | 20 | -1.46 | 2.0e-03 | 0.076 |

Bold: listed among the colorectal cancer miRNAs in Table 2 of Yuan et al. 2016 (miR-543-3p
appears there as miR-543).

| p-value histogram | Volcano plot |
|---|---|
| ![p-value histogram](docs/figures/pvalue_histogram.png) | ![volcano plot](docs/figures/volcano.png) |

### What the results mean

**No miRNA can be called a biomarker from this data.** 73 of the 382 miRNAs have p < 0.05.
That sounds like a lot, but when 382 tests are run, about 19 fall below 0.05 by chance even
if cancer changes nothing. After correcting for the number of tests (Benjamini-Hochberg),
no miRNA stays below a 5% false discovery rate.

**That does not mean the groups are the same.** There are far more small p-values than
chance alone would give (73 against 19, visible as the tall first bar of the histogram).
Some miRNAs very likely do differ between patients and controls. With 24 samples there is
not enough data to say with confidence which ones.

**Where it can be compared, the pipeline agrees with the original study.** The study's two
main miRNAs, miR-1343-3p and miR-125a-5p, come out 3rd and 4th of 382 here and are lower in
cancer, as published. Because these are the same samples, this confirms that the pipeline
works. It is not new evidence for the biology.

### Sample structure

![PCA](docs/figures/pca.png)

The first two principal components do not separate patients from controls or men from
women. PC2 splits the samples into two groups that neither recorded variable explains. An
unrecorded technical factor would look like this, and the original study reports batch
effects of RNA extraction date and gel date. Those labels are not public, so this stays a
suspicion.

## Limitations

- **Batch effects are not modelled.** The original paper shows a clear effect of RNA
  extraction date and gel size-selection date on the profiles. Those dates are not in the
  public metadata, so they cannot go into the design. Any hit may partly reflect batch.
- **Low power.** 12 against 12 samples at reduced depth. The original study had 25 patients
  per stage and found only one significant transcript in stage I.
- **Cancer stage is inferred** from sample titles, as described above.
- **miRNA only.** Other small RNAs are sorted into classes but not quantified or tested, and
  piRNAs are not annotated at all.
- **No validation cohort.** A real biomarker claim needs an independent sample set.

## Possible next steps

Running the full cohort (100 colorectal cancer and 50 control samples) at full depth;
genome mapping and annotation with ShortStack; isomiR-level counts; other small RNA classes;
a cross-validated classifier (penalised logistic regression) as a first look at
multi-miRNA signatures.

## How this was built

Built with AI assistance (Claude). I designed the analysis with it, ran and debugged the
pipeline on my own machine, and reviewed every step.
