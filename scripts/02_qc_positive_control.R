# 02_qc_positive_control.R: filter, PCA, sample distances, LPS-response genes
setwd("~/rnaseq_project2")
library(DESeq2)
library(ggplot2)
library(pheatmap)
library(org.Mm.eg.db)

counts <- readRDS("data/counts.rds")
info   <- readRDS("data/info.rds")
info$condition <- factor(as.character(info$condition),
                         levels = c("WT_T0", "WT_T6", "WT_T16", "WT_T32", "KO_T0", "KO_T6", "KO_T16", "KO_T32"))

# ---- 1. DESeq2 object and filter (>= 10 reads in >= 3 samples) ----
dds <- DESeqDataSetFromMatrix(countData = as.matrix(counts), colData = info, design = ~ condition)
keep <- rowSums(counts(dds) >= 10) >= 3
cat("Genes before filter:", nrow(dds), " after filter:", sum(keep), "\n")
dds <- dds[keep, ]
dds <- estimateSizeFactors(dds)
print(round(sizeFactors(dds), 2))

# ---- 2. PCA (variance-stabilised counts, for plots only) ----
vsd <- vst(dds, blind = TRUE)
pca <- plotPCA(vsd, intgroup = c("genotype", "time"), returnData = TRUE)
pv  <- round(100 * attr(pca, "percentVar"))
p <- ggplot(pca, aes(PC1, PC2, colour = time, shape = genotype)) +
  geom_point(size = 4) +
  xlab(paste0("PC1: ", pv[1], "% variance")) +
  ylab(paste0("PC2: ", pv[2], "% variance")) +
  ggtitle("PCA of 23 BMDM samples (GSE124410)") +
  theme_bw()
print(p)
ggsave("figures/01_PCA.png", p, width = 7, height = 5, dpi = 300)

# ---- 3. sample-to-sample distance heatmap ----
sd_mat <- as.matrix(dist(t(assay(vsd))))
ann <- as.data.frame(colData(dds)[, c("genotype", "time")])
pheatmap(sd_mat, annotation_col = ann, main = "Sample-to-sample distance")
pheatmap(sd_mat, annotation_col = ann, main = "Sample-to-sample distance",
         filename = "figures/02_sample_distance_heatmap.png", width = 8, height = 7)

# ---- 4. positive control: LPS-response genes, group means of normalised counts ----
syms <- c("Il1b", "Tnf", "Il6", "Nos2", "Cxcl10", "Cxcl2", "Ptgs2", "Actb", "Gapdh")
ids  <- AnnotationDbi::mapIds(org.Mm.eg.db, keys = syms, keytype = "SYMBOL", column = "ENSEMBL")
ok   <- ids %in% rownames(dds)
nc   <- counts(dds, normalized = TRUE)[ids[ok], , drop = FALSE]
rownames(nc) <- syms[ok]
grp_means <- sapply(levels(info$condition), function(g) rowMeans(nc[, info$condition == g, drop = FALSE]))
print(round(grp_means, 0))