# 01_load_data.R: GSE124410 (mouse BMDMs, LPS time course, WT vs Stk40 KO)
setwd("~/rnaseq_project2")
library(org.Mm.eg.db)

# ---- 1. read the two files we downloaded ----
counts <- read.csv(gzfile("data/GSE124410_raw_counts.csv.gz"), row.names = 1, check.names = FALSE)
info   <- read.csv(gzfile("data/GSE124410_sample_info.csv.gz"), row.names = 1)

# ---- 2. line the sample table up with the count columns ----
info <- info[colnames(counts), ]
stopifnot(!anyNA(info$label), identical(rownames(info), colnames(counts)))
info$genotype  <- factor(info$group, levels = c("WT", "KO"))
info$time      <- factor(info$time,  levels = c("T0", "T6", "T16", "T32"))
info$condition <- factor(paste(info$genotype, info$time, sep = "_"))
colnames(counts) <- info$label
rownames(info)   <- info$label

# ---- 3. checks ----
cat("Genes x samples:", nrow(counts), "x", ncol(counts), "\n")
cat("All counts whole numbers:", all(counts == round(counts)), "\n")
print(table(info$genotype, info$time))
cat("Share of gene IDs the mouse database recognises:",
    round(mean(rownames(counts) %in% keys(org.Mm.eg.db, keytype = "ENSEMBL")), 2), "\n")
syms <- c("Il1b", "Tnf", "Il6", "Nos2", "Cxcl10", "Actb", "Gapdh")
ids  <- AnnotationDbi::mapIds(org.Mm.eg.db, keys = syms, keytype = "SYMBOL", column = "ENSEMBL")
print(data.frame(symbol = syms, ensembl_id = ids, in_table = ids %in% rownames(counts)))
cat("Reads per sample (millions):\n")
print(round(colSums(counts) / 1e6, 1))

# ---- 4. save for the next script ----
saveRDS(counts, "data/counts.rds")
saveRDS(info,   "data/info.rds")