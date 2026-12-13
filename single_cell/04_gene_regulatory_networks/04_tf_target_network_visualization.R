# Purpose: Visualize shared and selected TF-target regulatory networks

library(tidyverse)
library(igraph)
library(ggraph)
library(tidygraph)
library(ggforce)
library(Seurat)

top50_onecut2_target_genes <- read.csv("/mnt/disk2/feng/Duan/gene_regulatory_analysis/data/top50_Onectu2_target_genes_from_raw_GRN.csv")
top50_onecut2_target_genes <- top50_onecut2_target_genes %>% dplyr::select(from = TF, to = target, weight = importance)

top50_runx2_target_genes <- read.csv("/mnt/disk2/feng/Duan/gene_regulatory_analysis/data/top50_Runx2_target_genes_from_raw_GRN.csv")
top50_runx2_target_genes <- top50_runx2_target_genes %>% dplyr::select(from = TF, to = target, weight = importance)

top50_ybx1_target_genes <- read.csv("/mnt/disk2/feng/Duan/gene_regulatory_analysis/data/top50_Ybx1_target_genes_from_raw_GRN.csv")
top50_ybx1_target_genes <- top50_ybx1_target_genes %>% dplyr::select(from = TF, to = target, weight = importance)


input <- bind_rows(top50_onecut2_target_genes, top50_runx2_target_genes, top50_ybx1_target_genes)

g <- graph_from_data_frame(input, directed = TRUE)

# g <- g %>%
#   as_tbl_graph() %>%
#   to_undirected() %>%
#   activate(nodes) %>%
#   mutate(cluster = as.character(group_louvain()))


V(g)$node_type <- case_when(
  V(g)$name %in% c("Onecut2", "Runx2", "Ybx1") ~ "TF",
  V(g)$name %in% c("Cyp11a1", "Fdx1 ", "Star") ~ "Steroidogenesis",
  V(g)$name %in% c("Scarb1", "Lipg", "Gpam") ~ "Lipid Metabolism",
  V(g)$name %in% c("Ptgfr", "Runx2", "Ephx2") ~ "Signal Transduction and Cellular Communication",
  V(g)$name %in% c("Gpx3", "Mgst1", "Idh1") ~ "Antioxidant Defense",
  V(g)$name %in% c("Trpm6 ", "Kcnma1") ~ "Ion Transport and Homeostasis",
  V(g)$name %in% c("Cdkn2b", "Ccn5") ~ "Cell Cycle Regulation and Proliferation",

  V(g)$name %in% c("Cyp11a1", "Star", "Tspo") ~ "Steroidogenesis",
  V(g)$name %in% c("Fdps", "Gpam", "Lipg") ~ "Lipid Metabolism",
  V(g)$name %in% c("Gpx3 ", "Fdx1") ~ "Antioxidant Defense",
  V(g)$name %in% c("Timp1", "Tnc") ~ "Extracellular Matrix Remodeling",
  V(g)$name %in% c("Idh1 ", "Me1") ~ "Lipid Metabolism",

  V(g)$name %in% c("Cyp11a1", "Star", "Scarb1") ~ "Steroidogenesis",
  V(g)$name %in% c("Gpx3", "Ephx2", "Lipg") ~ "Antioxidant Defense",
  V(g)$name %in% c("Tnc", "Aebp1", "Pcolce") ~ "Extracellular Matrix Remodeling",
  V(g)$name %in% c("Wnt10b", "Sfrp4") ~ "Signal Transduction and Cellular Communication",
  V(g)$name %in% c("Trpm6", "Kcnj16") ~ "Ion Transport and Homeostasis",
  V(g)$name %in% c("Saa2", "Colec12") ~ "Immune and inflammatory responses",
  V(g)$name %in% c("Fkbp5", "S100a4", "S100a6") ~ "Protein Folding and Stress Responses",
  .default = "other"
)

V(g)$node_size <- case_when(
  V(g)$node_type == "TF" ~ 8,
  V(g)$node_type != "other" ~ 2,
  .default = 1
)


V(g)$cluster <- case_when(
  V(g)$name %in% top50_onecut2_target_genes$to & V(g)$name %in% top50_runx2_target_genes$to[-1] &  V(g)$name %in% top50_ybx1_target_genes$to ~ "shared target genes by Onecut2 Runx2 and Ybx1",
  V(g)$name %in% top50_onecut2_target_genes$to & V(g)$name %in% top50_runx2_target_genes$to[-1] ~ "shared target genes by Onecut2 and Runx2",
  V(g)$name %in% top50_onecut2_target_genes$to & V(g)$name %in% top50_ybx1_target_genes$to ~ "shared target genes by Onecut2 and Ybx1",
  V(g)$name %in% top50_runx2_target_genes$to[-1] & V(g)$name %in% top50_ybx1_target_genes$to ~ "shared target genes by Runx2 and Ybx1",
  V(g)$name %in% top50_onecut2_target_genes$to ~ "Only Onecut2 targetgenes",
  V(g)$name %in% top50_runx2_target_genes$to[-1] ~ "Only Runx2 target genes",
  V(g)$name %in% top50_ybx1_target_genes$to ~ "Only Ybx1 target genes",
  .default = NA
)

p1 <- ggraph(g, layout = "nicely") +
  geom_edge_link(aes(width = weight), colour = "grey", alpha = 0.2) +
  geom_node_point(aes(color = node_type, size = node_size)) +
  geom_mark_hull(aes(x = x, y = y, group = cluster, fill = cluster),
    alpha = 0.1, expand = unit(4, "mm"), show.legend = TRUE) +
  # scale_size_manual(values = c(TF = 3, Cis = 2, other = 1)) +
  # scale_color_manual(values = c(TF = 'red', `Motif-to-TF associated genes` = 'blue', other = "black", `Stereogenic genes` = "yellow")) +
  scale_color_manual(values = c(TF = "#780000", Steroidogenesis = "#fdf0d5", `Lipid Metabolism` = "#003049",
    `Signal Transduction and Cellular Communication` = "#669bbc",
    `Antioxidant Defense` = "#94d2bd", `Ion Transport and Homeostasis` = "#e9d8a6",
    `Cell Cycle Regulation and Proliferation` = "#0a9396",
    `Extracellular Matrix Remodeling` = "#005f73",
    `Immune and inflammatory responses` = "#ee9b00",
    `Protein Folding and Stress Responses` = "#001219")) +
  geom_node_text(aes(label = name), repel = TRUE) +
  theme_graph()


# load GRN-results based on corresponding cell type
# specific DE genes in each cell type
luteal_grn <- read.csv("/mnt/disk2/feng/Duan/gene_regulatory_analysis/data/Luteal_all_adj.csv")
luteal_tf_count <- luteal_grn %>% count(TF) %>% arrange(desc(n))

theca_grn <- read.csv("/mnt/disk2/feng/Duan/gene_regulatory_analysis/data/Theca_all_adj.csv")

luteal_grn_sub <- luteal_grn %>%
  subset(TF %in% c("Onecut2", "Esr1")) %>%
  dplyr::rename(from = TF, to = target, weight = importance)

g <- as_tbl_graph(luteal_grn_sub)

V(g)$node_type <- case_when(
  V(g)$name %in% unique(luteal_grn$TF) ~ "TF",
  .default = "target genes"
)

V(g)$node_size <- map_int(
  V(g)$name,
  function(x) {
    if (x %in% luteal_tf_count$TF) {
      luteal_tf_count %>% subset(TF == x) %>% pull(n)
    } else {
      return(200)
    }
  }
)

V(g)$node_label <- case_when(
  V(g)$name %in% c("Onecut2") ~ "Onecut2",
  V(g)$name %in% c("Esr1") ~ "Esr1",
  V(g)$name %in% c("Igf1") ~ "Igf1",
  .default = NULL
)

V(g)$node_color <- case_when(
  V(g)$name %in% c("Esr1", "Igf1", "Onecut2") ~ "on",
  .default = "off"
)

focus_node <- which(V(g)$name == "Onecut2")


g <- g %>%
  as_tbl_graph() %>%
  activate(edges) %>%
  mutate(highlight = (from == 1 & to == 2) | (from == 2 & to == 367))

p1 <- ggraph(g, layout = "sugiyama") +
  geom_edge_diagonal(aes(width = weight), colour = "grey70", alpha = 0.1) +
  geom_edge_diagonal(aes(filter = highlight), colour = "blue", linewidth = 2, arrow = arrow(length = unit(3, "mm"), type = "closed")) +
  geom_node_point(aes(shape = node_type, size = node_size, color = node_color), position = position_jitter(height = 0.001)) +
  geom_node_text(aes(label = node_label), repel = T) +
  coord_flip() +
  theme_light() +
  scale_color_manual(
    values = c("on" = "red", "off" = "black")
  ) +
  scale_shape_manual(values = c("TF" = 18, "target genes" = 1))

ggsave(plot = p1, filename = "Onecut2-Esr1-Igf1 gene regulatory network.pdf", width = 3000, height = 2000, units = "px")
