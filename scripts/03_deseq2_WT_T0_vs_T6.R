# 03_deseq2_WT_T0_vs_T6.R: DESeq2, wild-type BMDMs, 6 h LPS vs untreated
setwd("~/rnaseq_project2")
library(DESeq2)
library(org.Mm.eg.db)
if (!requireNamespace("apeglm", quietly = TRUE)) BiocManager::install("apeglm")

counts <- readRDS("data/counts.rds")
info   <- readRDS("data/info.rds")

# ---- 1. keep only WT samples at 0 h and 6 h (3 vs 3) ----
use  <- info$genotype == "WT" & info$time %in% c("T0", "T6")
cts  <- counts[, use]
meta <- info[use, ]
meta$time <- factor(as.character(meta$time), levels = c("T0", "T6"))  # T0 = reference
print(table(meta$time))

# ---- 2. DESeq2 ----
dds <- DESeqDataSetFromMatrix(countData = as.matrix(cts), colData = meta, design = ~ time)
dds <- dds[rowSums(counts(dds) >= 10) >= 3, ]
cat("Genes tested:", nrow(dds), "\n")
dds <- DESeq(dds)
print(resultsNames(dds))

res    <- results(dds, name = "time_T6_vs_T0", alpha = 0.05)
resLFC <- lfcShrink(dds, coef = "time_T6_vs_T0", type = "apeglm")  # tamed fold changes for plots/ranking
summary(res)

# ---- 3. results table with gene names ----
tab <- data.frame(
  ensembl = rownames(res),
  symbol  = AnnotationDbi::mapIds(org.Mm.eg.db, keys = rownames(res), keytype = "ENSEMBL",
                                  column = "SYMBOL", multiVals = "first"),
  baseMean = res$baseMean,
  log2FC_shrunk = resLFC$log2FoldChange,
  pvalue = res$pvalue,
  padj = res$padj
)
tab <- tab[order(tab$padj), ]
write.csv(tab, "results/DE_WT_T6_vs_T0_all_genes.csv", row.names = FALSE)

sig <- subset(tab, !is.na(padj) & padj < 0.05 & abs(log2FC_shrunk) > 1)
cat("Significant (padj < 0.05 and |log2FC| > 1):", nrow(sig),
    " up:", sum(sig$log2FC_shrunk > 0), " down:", sum(sig$log2FC_shrunk < 0), "\n")
print(head(tab, 15))
saveRDS(dds, "results/dds_WT_T6_vs_T0.rds")
