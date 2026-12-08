# 05_go_enrichment.R: GO biological-process enrichment, WT 6 h LPS vs 0 h
setwd("~/rnaseq_project2")
pk <- c("clusterProfiler", "enrichplot")
need <- pk[!sapply(pk, requireNamespace, quietly = TRUE)]
if (length(need)) BiocManager::install(need, update = FALSE, ask = FALSE)
library(clusterProfiler)
library(enrichplot)
library(org.Mm.eg.db)
library(ggplot2)

tab <- read.csv("results/DE_WT_T6_vs_T0_all_genes.csv")
tab <- tab[!is.na(tab$padj), ]
universe <- tab$ensembl                                   # every gene we tested
up   <- tab$ensembl[tab$padj < 0.05 & tab$log2FC_shrunk >  1]
down <- tab$ensembl[tab$padj < 0.05 & tab$log2FC_shrunk < -1]
cat("Up genes:", length(up), " Down genes:", length(down), " Background:", length(universe), "\n")

run_go <- function(genes) {
  e <- enrichGO(gene = genes, universe = universe, OrgDb = org.Mm.eg.db,
                keyType = "ENSEMBL", ont = "BP", pAdjustMethod = "BH",
                pvalueCutoff = 0.05, qvalueCutoff = 0.05, readable = TRUE)
  simplify(e)    # merges near-duplicate GO terms
}
go_up   <- run_go(up)
go_down <- run_go(down)

write.csv(as.data.frame(go_up),   "results/GO_BP_up_at_6h.csv",   row.names = FALSE)
write.csv(as.data.frame(go_down), "results/GO_BP_down_at_6h.csv", row.names = FALSE)

p1 <- dotplot(go_up,   showCategory = 15) + ggtitle("GO biological process: UP at 6 h LPS")
p2 <- dotplot(go_down, showCategory = 15) + ggtitle("GO biological process: DOWN at 6 h LPS")
print(p1); print(p2)
ggsave("figures/04_GO_up.png",   p1, width = 8, height = 7, dpi = 300)
ggsave("figures/05_GO_down.png", p2, width = 8, height = 7, dpi = 300)

print(head(as.data.frame(go_up)[,   c("Description", "GeneRatio", "p.adjust", "Count")], 10))
print(head(as.data.frame(go_down)[, c("Description", "GeneRatio", "p.adjust", "Count")], 10))