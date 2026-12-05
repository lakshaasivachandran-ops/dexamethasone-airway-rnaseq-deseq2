# Interpretation

> Fill every section from YOUR output. Do not copy numbers from anywhere else.

## 1. What was tested
- Genes after filtering: __ (from `results/summary_counts.csv`)
- Genes with an adjusted p-value: __
- Genes with FDR < 0.05: __ (up: __, down: __)
- For comparison, raw p < 0.05: __ (not used for conclusions, shown to illustrate why correction matters)

## 2. Strongest signals
Table of the top ~10 genes: symbol, log2 fold change, adjusted p-value.
Comment on effect size as well as significance.

## 3. Biological context (cautious)
Which processes do the top genes seem to be associated with? Did known glucocorticoid-responsive genes (e.g. FKBP5, DUSP1, PER1, TSC22D3) show up? Frame this as consistent with prior knowledge, not as confirmation of new biology. Use "is associated with" / "suggests".

## 4. Quality checks
- PCA: does treatment or cell line drive most variance? What does PC1/PC2 show?
- P-value histogram: spike near 0 and roughly flat elsewhere?
- Direction consistent across all 4 cell lines for how many of the top 30 genes?

## 5. Limitations and confounders
- **Sample size:** only 4 cell lines, 1 sample per condition per line. Low power and limited generalisability.
- **Cell lines vs donors:** cell lines are derived from donors but are cultured models; baseline differences are absorbed by `~ cell`, but interaction (donor-specific responses) cannot be estimated with n = 1 per cell/condition.
- **In vitro system:** one cell type, one dose and time point; may not reflect in vivo airway.
- **Association, not causation:** expression change does not show a gene drives any phenotype.
- **Multiple testing:** FDR 5% means some fraction of called genes are expected false positives.
- **Analysis choices:** the low-count filter, DESeq2's independent filtering, and the FDR threshold all change the gene list. Genes with very low counts are excluded.
- **Unmeasured factors:** culture batch, library prep, sex/age of donors beyond what is recorded.
- **No validation:** results come from one dataset only.

## 6. Next steps
E.g. qPCR on top hits in independent cultures; compare with another glucocorticoid dataset; pathway enrichment with an appropriate background gene set.
