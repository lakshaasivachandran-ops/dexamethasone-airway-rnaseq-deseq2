# Public Dataset Analysis: Dexamethasone and Gene Expression

## Project Overview
Differential expression analysis of a public RNA-seq dataset: human airway smooth muscle cell lines treated with dexamethasone (a glucocorticoid) versus untreated controls.

## Biological Question
Which genes change expression in airway smooth muscle cells after dexamethasone treatment, once differences between cell lines are accounted for?

## Dataset
- Source: NCBI GEO, accession **GSE52778** (Himes et al. 2014), loaded through the Bioconductor `airway` package
- Organism: *Homo sapiens*
- Design: 4 cell lines x (untreated, dexamethasone) = 8 samples, raw gene counts
- Details: see [data/README.md](data/README.md)

## Methods
1. Loaded and inspected counts and sample metadata.
2. Removed genes with fewer than 10 total reads.
3. Ran DESeq2 with design `~ cell + dex` (paired by cell line).
4. Controlled the false discovery rate with the Benjamini-Hochberg procedure; significance is **adjusted p < 0.05**.
5. Made a p-value histogram, PCA, volcano plot and heatmap.
6. Checked that top genes change in the same direction in every cell line, and that known glucocorticoid-responsive genes behave as expected.

## Results
RESULTS_PLACEHOLDER: fill in from `results/summary_counts.csv` after running the script (genes tested, genes with FDR < 0.05, top hits).

## Limitations
See [INTERPRETATION.md](INTERPRETATION.md).

## How to Run
Requires R (>= 4.2 recommended).
```bash
git clone <this-repo-url>
cd public-dataset-analysis
Rscript install_packages.R   # once
Rscript analysis.R
```
Outputs: tables in `results/`, figures in `figures/`, package versions in `results/sessionInfo.txt`.

## Repository Contents
- `analysis.R`: complete analysis
- `install_packages.R`: package installation
- `results/`: DE tables, summary counts, session info
- `figures/`: PCA, volcano, heatmap, p-value histogram
- `data/README.md`: dataset source
- `INTERPRETATION.md`: written interpretation and limitations

## References
- GEO: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778
- Himes BE et al. (2014) PLoS ONE 9(6):e99625
- Love MI, Huber W, Anders S (2014) Genome Biology 15:550 (DESeq2)
