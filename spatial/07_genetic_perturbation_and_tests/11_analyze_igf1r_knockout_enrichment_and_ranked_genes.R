# Purpose: Analyze knockout enrichment, GSEA, and ranked genes with original plots.

library(clusterProfiler)
library(tidyverse)
library(org.Mm.eg.db)
library(ggdendro)
library(msigdbr)
library(enrichplot)
library(ggrepel)
library(ggrastr)

setwd("/home/fengtang/DuanX/ovary/")

data <- read.csv("/home/fengtang/DuanX/ovary/scknkn.csv")

sub_data <- data %>% subset(abs(Z) > 1)

sub_data_down <- sub_data %>% subset(Z < 0)
sub_data_up <- sub_data %>% subset(Z > 0)


# get hallmarks gene set
hallmark <- msigdbr::msigdbr(db_species = "MM", species = "Mus musculus", collection = "M2")

go_down <- enrichGO(
  sub_data_down$Gene,
  org.Mm.eg.db,
  keyType = "SYMBOL",
  universe = data$Gene
)


go_up <- enrichGO(
  sub_data_up$Gene,
  org.Mm.eg.db,
  keyType = "SYMBOL",
  universe = data$Gene
)

hallmark_down <- enricher(
  sub_data_down$Gene,
  TERM2GENE = hallmark %>% dplyr::select(gs_name, gene_symbol),
  TERM2NAME = hallmark %>% dplyr::select(gs_name, gs_description),
  universe = data$Gene
)


values <- data$Z
names(values) <- data$Gene
values <- sort(values, decreasing = T)
gsea_go <- gseGO(geneList = values, keyType = "SYMBOL", OrgDb = org.Mm.eg.db, ont = "ALL")

gsea_go_simp <- clusterProfiler::simplify(gsea_go)

gsea_go_simp@result %>%
  subset(NES < 0) %>%
  arrange(desc(NES)) 

gsea_go_simp@result %>%
  subset(NES < 0) %>%
  arrange(NES) 


gsea_down_pathways <- c("GO:0007059", "GO:0090068", "GO:0042446", "GO:0061458", "GO:0140014")

up_colors <- c("#3DA873FF", "#DF8F44FF", "#EE0000FF", "#631879FF", "#CF4EC9FF")
down_colors <- c("#DBDB8DFF", "black", "#0F425CFF", "#767676FF", "#c49C94FF", "#82581FFF")

p <- gseaplot2(gsea_go_simp, geneSetID = gsea_down_pathways, subplots = 1:2)
p[[1]] <- p[[1]] + scale_color_manual(values = c(down_colors)) +
  theme(legend.text = element_text(size = 16))
p[[1]]$layers[[1]]$aes_params$size <- 0.3
p[[2]] <- p[[2]] + scale_color_manual(values = c(down_colors))
p[[2]]$layers[[1]]$aes_params$size <- 0.3
p

ggsave(plot = p, filename = "gsea enrichment of down-regulated genes after in silico KO Igf1r in aged granulosa A cells.pdf", width = 12, height = 6)


values_df <- as.data.frame(values)
values_df$rank <- seq_len(nrow(values_df))
highlight_df <- values_df %>%
  subset(rownames(.) %in% c("Cyp19a1", "Igf1r", "Wnt4", "Hsd17b1")) %>%
  rownames_to_column("gene")


p2 <- ggplot(aes(x = rank, y = values), data = values_df) +
  geom_point(position = position_jitter(), alpha = 0.5, colour = "black") +
  geom_point(color = "red", size = 5, data = highlight_df) +
  geom_label_repel(aes(label = gene), data = highlight_df, min.segment.length = 0) +
  theme_bw() +
  geom_hline(aes(yintercept = 0), colour = "red", linetype = "dashed") +
  theme(
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black")
  ) +
  ylab("Z score")

p2 <- rasterize(p2, layers = "Point", dpi = 600)

ggsave(plot = p2, filename = "Genes ranked by Z score in in silico ko Igf1r of aged granulosa A cells.pdf", width = 12, height = 6)