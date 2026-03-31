# BRD4-condensate

Analysis code for the manuscript "Transcriptional condensates at super-enhancers mediate pH-dependent transcriptional control in innate immunity".

This repository is a cleaned, public-facing extraction of the major workflows used in the project. It focuses on reusable analysis steps rather than every intermediate or figure-specific one-off script that accumulated during manuscript preparation.

## Included workflow blocks

- Nextflow pipeline for ATAC-seq QC, alignment, filtering, and peak calling
- Nextflow pipeline for ChIP-seq QC, alignment, filtering, MACS2 narrow peak calling, and SICER broad peak calling
- Nextflow pipeline for RNA-seq QC, alignment, and quantification
- DEG analysis and volcano plot
- SICER differential region filtering for pH-sensitive or pH-insensitive loci
- Regulatory potential (RP) calculation for linking regions to target genes
- BART region-mode and gene-mode wrappers plus ranking plots
- Unsupervised clustering of union ATAC/ChIP regions with heatmap output
- Composite profile plotting from bigWig signal over genomic regions
- TF ChIP-style heatmap plotting from per-region signal matrices
- TCGA ATAC peak annotation and survival analysis

## Repository layout

- `NGS_processing_nextflow/`: Nextflow processing pipelines for ATAC-seq, ChIP-seq, and RNA-seq
- `data_analysis/`: flat collection of major downstream analysis scripts with descriptive names

## General notes

- All scripts use command-line arguments instead of hardcoded local directories.
- Input files are expected to be prepared by the user; large raw data files are not part of this repository.
- Several steps depend on third-party tools such as `bowtie2`, `samtools`, `bedtools`, `MACS2`, `SICER2`, `STAR`, `RSEM`, and `BART`.
- Some figure panels in the manuscript were generated from additional polishing scripts not included here; this repo keeps the major analytical steps that support those panels.

## Minimal setup

Python packages commonly used by the scripts:

```bash
pip install numpy pandas scipy matplotlib seaborn scikit-learn lifelines pyyaml
```

R packages commonly used by the scripts:

```r
install.packages(c("ggplot2", "pheatmap", "optparse"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("DESeq2", "apeglm"))
```

## Typical usage outline

1. Prepare your own sample sheet with at least `sample_id`, `read1`, and `read2`. For ChIP-seq, also include `control_bam`.
2. Run one of the Nextflow pipelines in `NGS_processing_nextflow/`.
3. Run DEG or differential-region analysis from `data_analysis/`.
4. Link regions to genes with `data_analysis/regulatory_potential_from_bedgraph.py`.
5. Run BART on region or gene sets with `data_analysis/bart_run_regions.sh` or `data_analysis/bart_run_gene_set.sh`.
6. For TCGA analyses, annotate peaks and then run peak-wise survival testing from `data_analysis/`.

## Workflow Map

Sequencing pipelines:

- ATAC-seq processing:
  - `NGS_processing_nextflow/atacseq_pipeline.nf`
- ChIP-seq processing:
  - `NGS_processing_nextflow/chipseq_pipeline.nf`
- RNA-seq processing:
  - `NGS_processing_nextflow/rnaseq_pipeline.nf`

Major analysis scripts:

- DEG analysis and volcano plot:
  - `data_analysis/deg_deseq2_and_volcano.R`
- SICER differential region filtering:
  - `data_analysis/sicer_region_set_filter.py`
- Regulatory potential:
  - `data_analysis/regulatory_potential_from_bedgraph.py`
- BART wrappers:
  - `data_analysis/bart_run_regions.sh`
  - `data_analysis/bart_run_gene_set.sh`
- BART plot:
  - `data_analysis/bart_plot_ranked_factors.py`
- K-means clustering of union sites:
  - `data_analysis/union_peak_kmeans_clustering.py`
- Composite profile plotting:
  - `data_analysis/composite_profile_plot.py`
- TF / ChIP signal heatmaps:
  - `data_analysis/chip_tf_signal_heatmap.py`
- TCGA peak annotation:
  - `data_analysis/tcga_peak_feature_matrix.py`
- TCGA survival analysis:
  - `data_analysis/tcga_peak_survival_logrank.py`
- TCGA feature enrichment summary:
  - `data_analysis/tcga_feature_enrichment_summary.py`

This repo intentionally excludes many duplicate local drafts, temporary figure-only scripts, and hardcoded cluster job generators. The goal is a readable public repository that still preserves the core workflow logic used in the study.

## Nextflow examples

ATAC-seq:

```bash
nextflow run NGS_processing_nextflow/atacseq_pipeline.nf \
  -profile slurm \
  --sample_sheet samples.atac.tsv \
  --bowtie2_index /path/to/bowtie2/mm10 \
  --blacklist_bed /path/to/mm10-blacklist.v2.bed \
  --picard_jar /path/to/picard.jar \
  --peak_caller macs2 \
  --outdir results/atacseq
```

ChIP-seq:

```bash
nextflow run NGS_processing_nextflow/chipseq_pipeline.nf \
  -profile slurm \
  --sample_sheet samples.chip.tsv \
  --bowtie2_index /path/to/bowtie2/mm10 \
  --blacklist_bed /path/to/mm10-blacklist.v2.bed \
  --picard_jar /path/to/picard.jar \
  --peak_caller sicer2 \
  --outdir results/chipseq
```

RNA-seq:

```bash
nextflow run NGS_processing_nextflow/rnaseq_pipeline.nf \
  -profile slurm \
  --sample_sheet samples.rna.tsv \
  --star_index /path/to/star/mm10 \
  --rsem_reference /path/to/rsem/mm10/rsem_reference \
  --picard_jar /path/to/picard.jar \
  --outdir results/rnaseq
```
