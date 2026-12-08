# One-page summary: macrophage LPS RNA-seq reanalysis

**Question.** Which genes and processes change in wild-type mouse macrophages 6 h after LPS (a bacterial cell-wall component), compared with untreated cells?

**Data.** Public dataset GEO GSE124410 (Genentech). I used 3 untreated and 3 LPS-6 h wild-type samples (poly-A RNA-seq, single-end 50 bp). This is a reanalysis; I did not generate the data.

**What I did.**
1. Loaded the raw count table (52,636 genes x 23 samples) and checked that sample labels matched.
2. Quality control: PCA and a sample-distance heatmap (replicates cluster by time point, no outliers), plus a positive-control check that known LPS genes (Il1b, Tnf, Il6, Nos2, Cxcl10, Cxcl2, Ptgs2) switch on after LPS. They did. A first dataset I tried failed this check, so I dropped it.
3. Differential expression with DESeq2 (13,982 genes tested).
4. Volcano plot and GO enrichment (clusterProfiler).

**Findings.**
- 5,273 genes changed more than 2-fold at adjusted p < 0.05: 2,804 up, 2,469 down.
- Top up-regulated genes include Nos2, Ptgs2, Il6, Il1b, Cxcl10 and Tnf.
- Up-regulated genes are enriched for defence, cytokine-signalling and interferon-response processes. The down-regulated genes showed no significantly enriched GO term.

**Limits.** Public data, one cell type, 3 vs 3 replicates, no validation. Gapdh counts are near zero in this table (cause not verified), so no standard reference gene was usable. No linked paper to compare against.

**Tools.** R, DESeq2, clusterProfiler, ggplot2. Code and figures: GitHub repo `macrophage-rnaseq-deseq2`.
