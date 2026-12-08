# 04_volcano.R: volcano plot + top-gene tables, WT 6 h LPS vs 0 h
setwd("~/rnaseq_project2")
library(ggplot2)
if (!requireNamespace("ggrepel", quietly = TRUE)) install.packages("ggrepel")
library(ggrepel)

tab <- read.csv("results/DE_WT_T6_vs_T0_all_genes.csv")
tab <- tab[!is.na(tab$padj), ]
tab$neglogp <- -log10(pmax(tab$padj, 1e-300))   # cap so tiny padj still plot
tab$group <- "Not significant"
tab$group[tab$padj < 0.05 & tab$log2FC_shrunk >  1] <- "Up at 6 h"
tab$group[tab$padj < 0.05 & tab$log2FC_shrunk < -1] <- "Down at 6 h"
print(table(tab$group))

# label: classic LPS genes + the 6 biggest up and 6 biggest down among well-expressed genes
classic <- c("Il1b", "Tnf", "Il6", "Nos2", "Cxcl10", "Cxcl2", "Ptgs2")
well <- subset(tab, group != "Not significant" & baseMean > 500 & !is.na(symbol))
well <- well[order(well$log2FC_shrunk), ]
lab_syms <- unique(c(classic, head(well$symbol, 6), tail(well$symbol, 6)))
lab <- subset(tab, symbol %in% lab_syms)

p <- ggplot(tab, aes(log2FC_shrunk, neglogp, colour = group)) +
  geom_point(alpha = 0.5, size = 0.8) +
  scale_colour_manual(values = c("Up at 6 h" = "firebrick", "Down at 6 h" = "steelblue",
                                 "Not significant" = "grey70")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_text_repel(data = lab, aes(label = symbol), colour = "black", size = 3,
                  max.overlaps = Inf, min.segment.length = 0) +
  labs(title = "WT BMDMs: 6 h LPS vs untreated (GSE124410)",
       x = "log2 fold change (shrunken)", y = "-log10 adjusted p-value", colour = NULL) +
  theme_bw()
print(p)
ggsave("figures/03_volcano_WT_T6_vs_T0.png", p, width = 7, height = 6, dpi = 300)

# top-gene tables (well-expressed genes only: baseMean > 100)
ok <- subset(tab, baseMean > 100 & padj < 0.05 & !is.na(symbol))
up   <- head(ok[order(-ok$log2FC_shrunk), ], 20)
down <- head(ok[order( ok$log2FC_shrunk), ], 20)
write.csv(up,   "results/top20_up_WT_T6_vs_T0.csv",   row.names = FALSE)
write.csv(down, "results/top20_down_WT_T6_vs_T0.csv", row.names = FALSE)
print(up[,   c("symbol", "baseMean", "log2FC_shrunk", "padj")], digits = 3)
print(down[, c("symbol", "baseMean", "log2FC_shrunk", "padj")], digits = 3)

