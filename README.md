# BRD4-condensate

Analysis code for the manuscript "Transcriptional condensates at super-enhancers mediate pH-dependent transcriptional control in innate immunity".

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
