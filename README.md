# Macrophage response to LPS: RNA-seq reanalysis in R (DESeq2 + GO enrichment)

A small, finished reanalysis of public bulk RNA-seq data: how do mouse bone-marrow-derived macrophages (BMDMs) change after 6 hours of LPS, a component of bacterial cell walls?

**This is a reanalysis of public data, not a new experiment.** I did not generate the data. I did not find new biology. The goal is a clean, reproducible differential-expression workflow with honest quality checks.

## Question

Which genes and biological processes change in wild-type mouse BMDMs between untreated cells (0 h) and 6 h after LPS?

## Data

- GEO accession: [GSE124410](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE124410), "LPS time-course in WT and Stk40 KO BMDMs" (Genentech, 2018).
- 23 samples: wild-type (WT) and Stk40 knockout (KO) BMDMs, 0, 6, 16 and 32 h after LPS (100 ng/ml), 3 replicates per group (WT at 16 h has 2).
- Poly-A RNA-seq, single-end 50 bp (HiSeq 2500). The authors' raw count table has 52,636 genes (Ensembl IDs).
- **Used here:** the 6 WT samples at 0 h and 6 h (3 vs 3). The KO samples and the 16 h / 32 h samples are used only for quality checks.
- The raw data are not stored in this repository. `scripts/00_download_data.sh` fetches them from GEO.

## Methods

All code is in `scripts/`, run in order. R 4.6.2.

1. `00_download_data.sh`: download the count table and sample table from GEO.
2. `01_load_data.R`: read the counts, align them with the sample table, check the counts are whole numbers and the gene IDs are mouse Ensembl IDs.
3. `02_qc_positive_control.R`: filter (at least 10 reads in at least 3 samples), size factors, variance-stabilised PCA, sample distance heatmap, and a positive-control check on known LPS-response genes.
4. `03_deseq2_WT_T0_vs_T6.R`: DESeq2 (`~ time`) on the 6 WT samples, apeglm shrinkage of fold changes. Significant = adjusted p < 0.05 and |log2 fold change| > 1.
5. `04_volcano.R`: volcano plot and top-gene tables (genes with mean normalised count above 100).
6. `05_go_enrichment.R`: GO Biological Process enrichment (clusterProfiler), up and down genes separately, with all tested genes as the background; near-duplicate terms merged with `simplify()`.

## Results

**Quality control.** Positive-control genes behave as expected in both genotypes: Il1b, Tnf, Il6, Nos2, Cxcl10, Cxcl2 and Ptgs2 are low at 0 h, strongly up at 6 h, and lower again by 16 and 32 h. In the PCA, time after LPS is the dominant signal (PC1 = 70% of variance separates 0 h from 6 h; PC2 = 20% separates early from late time points). The three WT replicates at 0 h and at 6 h each cluster tightly, with no outlier. Library size factors range from 0.52 to 1.60.

![PCA](figures/01_PCA.png)
![Sample distances](figures/02_sample_distance_heatmap.png)

**Differential expression (WT, 6 h LPS vs 0 h).** 13,982 genes were tested. 8,562 have adjusted p < 0.05; 5,273 of those also change more than 2-fold (2,804 up, 2,469 down). The most strongly induced genes include well-known inflammatory genes: Nos2 (log2FC +10.5), Ptgs2 (+9.2), Il6 (+9.0), Il1b (+7.5), Cxcl10 (+6.5), Tnf (+5.9) and Cxcl2 (+4.5). Full table: `results/DE_WT_T6_vs_T0_all_genes.csv`; top 20 up and down: `results/top20_*.csv`.

![Volcano](figures/03_volcano_WT_T6_vs_T0.png)

**GO enrichment.** Genes up at 6 h are enriched for immune and defence processes, for example positive regulation of defense response (adj. p = 6e-35), cytokine-mediated signaling pathway (5e-33), regulation of innate immune response (2e-31), response to molecule of bacterial origin (5e-28) and response to type II interferon (6e-23). In total 255 GO terms passed the cutoff (`results/GO_BP_up_at_6h.csv`). **No GO term passed the cutoff for the genes that went down** (`results/GO_BP_down_at_6h.csv` is empty).

![GO up](figures/04_GO_up.png)

**Summary.** Six hours of LPS switches on a large inflammatory and interferon-response program in these macrophages, as expected for this treatment.

## Limitations

- Public data, one cell type, 3 vs 3 replicates. No new experiment and no validation.
- No paper is linked on the GEO record, so I could not compare my gene lists with the original authors' analysis.
- Gapdh has 0 to 6 counts in every sample, which is implausibly low for a highly expressed gene. My working guess is that reads mapping to several places in the genome were not counted in this table, but I did not verify this. Gapdh is therefore not usable as a reference gene here. Actb is present but rises about 4.8-fold (log2FC +2.3) after LPS, so it is not a stable reference either.
- With such strong replicate agreement and a large effect, thousands of genes are significant; p-values for the largest GO terms are extremely small and should be read as a ranking, not as exact probabilities.
- Some of the largest fold changes are in genes with low counts (for example Gm15056); the top tables are therefore restricted to genes with mean normalised count above 100.
- WT at 16 h has only 2 replicates; it is not used in the main comparison.
- 1,231 of the tested genes have no gene symbol in `org.Mm.eg.db`; they stay in the statistics but are unlabelled in plots.
- Wild-type samples were compared at 0 h and 6 h only; the Stk40 knockout effect was not analysed.
- An earlier dataset (GSE162497) was tried first and dropped because the same positive-control genes did not respond, so it could not be trusted for differential expression.
- KEGG and STRING network analyses were left out to keep the project small.

## How to reproduce

```bash
git clone https://github.com/NOSHITHA774174/macrophage-rnaseq-deseq2.git
cd macrophage-rnaseq-deseq2
bash scripts/00_download_data.sh
```

Then, in R (working directory = this folder), run `scripts/01_load_data.R` through `scripts/05_go_enrichment.R` in order. The scripts use `setwd("~/rnaseq_project2")`; change that line to your own project folder. Required packages: DESeq2, apeglm, clusterProfiler, enrichplot, org.Mm.eg.db, ggplot2, ggrepel, pheatmap.

## Folder layout

```
scripts/   numbered R scripts (run in order)
figures/   PNG figures used above
results/   differential-expression and GO tables (CSV)
data/      downloaded GEO files (not tracked by git)
```
