#!/usr/bin/env Rscript
# Uniform DESeq2 differential expression, flight vs ground control.
# The same script and the same parameters are applied to all three missions.
#
# Usage:
#   Rscript 01_differential_expression.R <counts.csv> <groups.csv> <output.csv>
#
#   counts.csv  RSEM expected counts from OSDR: genes in rows, samples in columns,
#               first column = Ensembl gene ID.
#   groups.csv  two columns: sample,condition
#               condition must be exactly "Space Flight" or "Ground Control".
#
# Data are courtesy of the NASA Open Science Data Repository (OSDR).

suppressPackageStartupMessages(library(DESeq2))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("usage: 01_differential_expression.R <counts.csv> <groups.csv> <out.csv>")
counts_path <- args[1]; groups_path <- args[2]; out_path <- args[3]

# ---- load ------------------------------------------------------------------
cnt <- round(as.matrix(read.csv(counts_path, row.names = 1, check.names = FALSE)))

# RR-23 (GLDS-570) ships 92 ERCC spike-in rows. Left in, they dominate the top
# hits, because spike-ins are added at fixed amounts and so differ from the
# biological genes in their mean-variance behaviour.
n_ercc <- sum(grepl("^ERCC-", rownames(cnt)))
cnt <- cnt[!grepl("^ERCC-", rownames(cnt)), ]
message("removed ", n_ercc, " ERCC spike-in rows")

grp <- read.csv(groups_path, stringsAsFactors = FALSE)
g <- setNames(grp$condition, grp$sample)
stopifnot(all(colnames(cnt) %in% names(g)))

coldata <- data.frame(
  condition = factor(g[colnames(cnt)], levels = c("Ground Control", "Space Flight")),
  row.names = colnames(cnt)
)
print(table(coldata$condition))

# ---- filter ----------------------------------------------------------------
# Keep a gene if it has >= 10 counts in at least as many samples as the smaller
# group. This is group-size aware, so it does not silently favour the larger arm.
N <- min(table(coldata$condition))
dds <- DESeqDataSetFromMatrix(cnt, coldata, ~ condition)
keep <- rowSums(counts(dds) >= 10) >= N
message("genes kept: ", sum(keep), " of ", nrow(dds))
dds <- dds[keep, ]

# ---- test ------------------------------------------------------------------
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c("condition", "Space Flight", "Ground Control"), alpha = 0.05)

message("significant at padj < 0.05: ", sum(res$padj < 0.05, na.rm = TRUE),
        "  (up ", sum(res$padj < 0.05 & res$log2FoldChange > 0, na.rm = TRUE),
        ", down ", sum(res$padj < 0.05 & res$log2FoldChange < 0, na.rm = TRUE), ")")

write.csv(as.data.frame(res), out_path)
message("written: ", out_path)

# ---- PCA input for the figures ---------------------------------------------
# VST, top 500 most variable genes. Written beside the results file.
vsd <- vst(dds, blind = TRUE)
v <- head(order(rowVars(assay(vsd)), decreasing = TRUE), 500)
pca <- prcomp(t(assay(vsd)[v, ]))
pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
message("PC1 ", pct[1], "%  PC2 ", pct[2], "%")
write.csv(
  data.frame(sample = rownames(pca$x), PC1 = pca$x[, 1], PC2 = pca$x[, 2],
             condition = coldata$condition),
  sub("\\.csv$", "_pca_vst_top500.csv", out_path), row.names = FALSE
)
