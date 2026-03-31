#!/usr/bin/env Rscript

# Run a simple DESeq2 differential-expression analysis and write
# the usual outputs used in the paper workflow:
# 1. all DESeq2 results
# 2. up/down DEG tables
# 3. PCA plot
# 4. volcano plot

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)

usage <- function() {
  cat(
    "Usage:\n",
    "  deg_deseq2_and_volcano.R <counts_tsv> <metadata_tsv> <condition_column> <reference_level> <contrast_level> <outdir>\n",
    sep = ""
  )
}

if (length(args) < 6) {
  usage()
  quit(status = 1)
}

counts_tsv <- args[[1]]
metadata_tsv <- args[[2]]
condition_col <- args[[3]]
reference_level <- args[[4]]
contrast_level <- args[[5]]
outdir <- args[[6]]

alpha <- 0.05
lfc_thr <- 1.0

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

counts_df <- read.delim(counts_tsv, check.names = FALSE, stringsAsFactors = FALSE)
metadata <- read.delim(metadata_tsv, check.names = FALSE, stringsAsFactors = FALSE)

if (!"gene" %in% colnames(counts_df)) {
  stop("Counts table must contain a 'gene' column.")
}
if (!"sample" %in% colnames(metadata)) {
  stop("Metadata table must contain a 'sample' column.")
}
if (!(condition_col %in% colnames(metadata))) {
  stop(paste("Metadata is missing condition column:", condition_col))
}

rownames(counts_df) <- counts_df$gene
counts_df$gene <- NULL

# Keep only samples present in both tables so the script can be reused
# across multiple comparisons without editing the code.
common_samples <- intersect(colnames(counts_df), metadata$sample)
if (length(common_samples) < 2) {
  stop("Fewer than two overlapping samples found between counts and metadata.")
}

counts_mat <- as.matrix(counts_df[, common_samples, drop = FALSE])
storage.mode(counts_mat) <- "integer"

metadata <- metadata[match(common_samples, metadata$sample), , drop = FALSE]
rownames(metadata) <- metadata$sample
metadata[[condition_col]] <- factor(metadata[[condition_col]])
metadata[[condition_col]] <- relevel(metadata[[condition_col]], ref = reference_level)

dds <- DESeqDataSetFromMatrix(
  countData = counts_mat,
  colData = metadata,
  design = as.formula(paste("~", condition_col))
)
dds <- DESeq(dds)

res <- results(dds, contrast = c(condition_col, contrast_level, reference_level), alpha = alpha)

# Use shrunken fold changes when possible, but fall back gracefully if apeglm
# is not installed in the current R environment.
res_shrunk <- tryCatch({
  if (requireNamespace("apeglm", quietly = TRUE)) {
    lfcShrink(dds, contrast = c(condition_col, contrast_level, reference_level), type = "apeglm")
  } else {
    res
  }
}, error = function(e) {
  res
})

resdf <- as.data.frame(res_shrunk)
resdf$gene <- rownames(resdf)
resdf <- resdf[, c("gene", setdiff(colnames(resdf), "gene"))]

write.table(
  resdf,
  file = file.path(outdir, "DESeq2_results.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

sig <- subset(resdf, !is.na(padj) & padj < alpha)
up <- subset(sig, log2FoldChange >= lfc_thr)
down <- subset(sig, log2FoldChange <= -lfc_thr)

write.table(up, file = file.path(outdir, "DEGs_up.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(down, file = file.path(outdir, "DEGs_down.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

vsd <- vst(dds, blind = FALSE)
pca <- plotPCA(vsd, intgroup = condition_col, returnData = TRUE)
percentVar <- round(100 * attr(pca, "percentVar"))

p_pca <- ggplot(pca, aes(PC1, PC2, color = .data[[condition_col]])) +
  geom_point(size = 3, alpha = 0.9) +
  labs(
    title = paste("PCA:", contrast_level, "vs", reference_level),
    x = paste0("PC1: ", percentVar[1], "%"),
    y = paste0("PC2: ", percentVar[2], "%"),
    color = condition_col
  ) +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(), plot.title = element_text(hjust = 0.5))

ggsave(file.path(outdir, "PCA.png"), p_pca, width = 6, height = 5, dpi = 300)

vol <- resdf
vol$negLog10Padj <- -log10(pmax(vol$padj, .Machine$double.xmin))
vol$sig <- with(vol, !is.na(padj) & padj < alpha & abs(log2FoldChange) >= lfc_thr)

p_vol <- ggplot(vol, aes(x = log2FoldChange, y = negLog10Padj)) +
  geom_point(aes(color = sig), size = 1.2, alpha = 0.8) +
  scale_color_manual(values = c(`TRUE` = "#D55E00", `FALSE` = "grey70")) +
  geom_vline(xintercept = c(-lfc_thr, lfc_thr), linetype = "dashed", linewidth = 0.3) +
  geom_hline(yintercept = -log10(alpha), linetype = "dashed", linewidth = 0.3) +
  labs(
    title = paste("Volcano:", contrast_level, "vs", reference_level),
    x = paste("log2FC", contrast_level, "/", reference_level),
    y = expression(-log[10]("padj"))
  ) +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(), legend.position = "none", plot.title = element_text(hjust = 0.5))

ggsave(file.path(outdir, "Volcano.png"), p_vol, width = 6, height = 5, dpi = 300)
writeLines(c(capture.output(sessionInfo()), ""), con = file.path(outdir, "sessionInfo.txt"))
