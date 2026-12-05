# ---------------------------------------------------------------
# Dexamethasone and gene expression in airway smooth muscle cells
# Dataset: Bioconductor 'airway' package (GEO: GSE52778, Himes et al. 2014)
# Run from the project root:  Rscript analysis.R
# ---------------------------------------------------------------

suppressPackageStartupMessages({
  library(airway)
  library(DESeq2)
  library(ggplot2)
  library(pheatmap)
})

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
set.seed(1)

# ---- 1. Load and inspect ---------------------------------------
data("airway")
cat("Genes:", nrow(airway), " Samples:", ncol(airway), "\n")
print(as.data.frame(colData(airway))[, c("SampleName", "cell", "dex")])
print(table(colData(airway)$cell, colData(airway)$dex))  # design check

# ---- 2. Build DESeq2 object ------------------------------------
# Design: donor/cell line first, then treatment. Each cell line has one
# treated and one untreated sample, so this is a paired design.
dds <- DESeqDataSet(airway, design = ~ cell + dex)
dds$dex <- relevel(dds$dex, ref = "untrt")

# Pre-filter: keep genes with >= 10 total reads
n_before <- nrow(dds)
dds <- dds[rowSums(counts(dds)) >= 10, ]
cat("Genes before filter:", n_before, " after filter:", nrow(dds), "\n")

# ---- 3. Differential expression --------------------------------
dds <- DESeq(dds)
res <- results(dds, contrast = c("dex", "trt", "untrt"), alpha = 0.05)
res <- res[order(res$padj), ]
summary(res)

# Optional gene symbols (needs org.Hs.eg.db; script still works without it)
res_df <- as.data.frame(res)
res_df$ensembl <- rownames(res_df)
if (requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
  res_df$symbol <- AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db, keys = res_df$ensembl,
    keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")
} else {
  res_df$symbol <- NA_character_
}

# ---- 4. Multiple-testing summary -------------------------------
n_tested  <- sum(!is.na(res_df$pvalue))
n_padj    <- sum(!is.na(res_df$padj))   # tested after DESeq2 independent filtering
n_raw_sig <- sum(res_df$pvalue < 0.05, na.rm = TRUE)
n_sig     <- sum(res_df$padj < 0.05, na.rm = TRUE)
n_up      <- sum(res_df$padj < 0.05 & res_df$log2FoldChange > 0, na.rm = TRUE)
n_down    <- sum(res_df$padj < 0.05 & res_df$log2FoldChange < 0, na.rm = TRUE)

summary_tbl <- data.frame(
  metric = c("Genes after low-count filter", "Genes with a p-value",
             "Genes with an adjusted p-value (after independent filtering)",
             "Raw p < 0.05 (NOT used for conclusions)",
             "BH-adjusted p (FDR) < 0.05", "  upregulated by dex", "  downregulated by dex"),
  value = c(nrow(dds), n_tested, n_padj, n_raw_sig, n_sig, n_up, n_down))
print(summary_tbl)
write.csv(summary_tbl, "results/summary_counts.csv", row.names = FALSE)

write.csv(res_df, "results/differential_expression_all.csv", row.names = FALSE)
write.csv(subset(res_df, padj < 0.05), "results/significant_genes_fdr05.csv", row.names = FALSE)

# ---- 5. Figures -------------------------------------------------
# 5a. P-value histogram (sanity check: expect a spike near 0, flat elsewhere)
p_hist <- ggplot(res_df[!is.na(res_df$pvalue), ], aes(pvalue)) +
  geom_histogram(bins = 50, boundary = 0, fill = "grey60", colour = "white") +
  labs(title = "Distribution of raw p-values", x = "p-value", y = "Genes") +
  theme_minimal()
ggsave("figures/fig0_pvalue_histogram.png", p_hist, width = 6, height = 4, dpi = 200)

# 5b. PCA on variance-stabilised data
vsd <- vst(dds, blind = TRUE)
pca <- plotPCA(vsd, intersectionGroup = NULL, returnData = TRUE,
               intgroup = c("dex", "cell"))
pct <- round(100 * attr(pca, "percentVar"))
p_pca <- ggplot(pca, aes(PC1, PC2, colour = dex, shape = cell)) +
  geom_point(size = 4) +
  labs(title = "PCA of samples (VST counts)",
       x = paste0("PC1: ", pct[1], "% variance"),
       y = paste0("PC2: ", pct[2], "% variance")) +
  theme_minimal()
ggsave("figures/fig1_pca.png", p_pca, width = 6.5, height = 5, dpi = 200)

# 5c. Volcano plot
vol <- res_df[!is.na(res_df$padj), ]
vol$status <- ifelse(vol$padj < 0.05 & vol$log2FoldChange > 0, "Up (FDR<0.05)",
              ifelse(vol$padj < 0.05 & vol$log2FoldChange < 0, "Down (FDR<0.05)", "Not significant"))
p_vol <- ggplot(vol, aes(log2FoldChange, -log10(padj), colour = status)) +
  geom_point(alpha = 0.5, size = 0.8) +
  scale_colour_manual(values = c("Up (FDR<0.05)" = "firebrick",
                                 "Down (FDR<0.05)" = "steelblue",
                                 "Not significant" = "grey70")) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(title = "Dexamethasone vs untreated", x = "log2 fold change (trt / untrt)",
       y = "-log10 adjusted p-value", colour = NULL) +
  theme_minimal()
ggsave("figures/fig2_volcano.png", p_vol, width = 7, height = 5, dpi = 200)

# 5d. Heatmap of top 30 genes by adjusted p-value
top <- head(res_df$ensembl[!is.na(res_df$padj)], 30)
mat <- assay(vsd)[top, ]
mat <- mat - rowMeans(mat)  # centre each gene
labs_row <- ifelse(is.na(res_df[top, "symbol"]), top, res_df[top, "symbol"])
rownames(mat) <- make.unique(labs_row)
ann <- as.data.frame(colData(vsd)[, c("cell", "dex")])
png("figures/fig3_heatmap_top30.png", width = 1400, height = 1600, res = 200)
pheatmap(mat, annotation_col = ann, main = "Top 30 genes (centred VST)")
dev.off()

# ---- 6. Consistency across cell lines (paired check) -----------
# For each top gene, is the trt - untrt difference in the same direction
# in every cell line?
v <- assay(vsd)[top, ]
cd <- as.data.frame(colData(vsd))
diffs <- sapply(levels(cd$cell), function(cl) {
  v[, cd$cell == cl & cd$dex == "trt"] - v[, cd$cell == cl & cd$dex == "untrt"]
})
consistent <- apply(diffs, 1, function(x) all(x > 0) || all(x < 0))
cat("Top 30 genes with the same direction in all", ncol(diffs), "cell lines:",
    sum(consistent), "/ 30\n")
write.csv(data.frame(gene = rownames(diffs), diffs, consistent_direction = consistent),
          "results/top30_per_cellline_differences.csv", row.names = FALSE)

# ---- 7. Positive-control check ---------------------------------
# Well-known glucocorticoid-responsive genes. Not proof of anything,
# but a sanity check that the analysis behaves sensibly.
known <- c("FKBP5", "DUSP1", "PER1", "TSC22D3", "KLF15", "CRISPLD2", "ZBTB16")
if (any(!is.na(res_df$symbol))) {
  print(res_df[res_df$symbol %in% known, c("symbol", "log2FoldChange", "padj")])
}

# ---- 8. Reproducibility ----------------------------------------
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
cat("Done. See results/ and figures/\n")
