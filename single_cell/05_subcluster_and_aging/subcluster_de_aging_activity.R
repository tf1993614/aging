# Purpose: Rasterized subcluster and aging visualization variant with DE read-back

library(ggplot2, lib.loc = "/usr/local/lib/R/site-library")
library(Seurat)
library(tidyverse)
library(RColorBrewer)
library(patchwork)
library(pheatmap)
library(circlize)
library(ggExtra)
library(ggforce)
library(ggrastr)

setwd("/mnt/disk2/feng/Duan/sub_cluster_analysis/data")

obj_per_cell_type <- readRDS("/mnt/disk2/feng/Duan/preprocess_annotation/data/obj_per_cell_type2025-02-23.rds")

obj_only_yo <- map(obj_per_cell_type[c(3, 4, 8)],
  \(x) {
    x[["group2"]] <- str_extract(unlist(x[["group"]]), "[^_]+")
    x <- subset(x, group2 %in% c("Young", "Age"))
  })

# output clustering udner resolution 0.2 for granulosa cell
write.csv(obj_only_yo[["Granulosa"]]$RNA_snn_res.0.2, "/mnt/disk2/feng/Duan/preprocess_annotation/data/granulosa_clustering_under_resolution_0.2.csv")

# load pseudotime score
files <- list.files(path = "/mnt/disk2/feng/Duan/RNA_velocity/data", pattern = ".+_pseudotime_score.csv", full.names = T)
filenames <- basename(files) %>% str_extract("[^_]+")
pseudotime <- map(files, ~ read.csv(.x))
names(pseudotime) <- filenames

# incorporate pseudotime score into Seurat object
obj_only_yo <- map(
  names(obj_only_yo),
  \(x) {
    meta1 <- obj_only_yo[[x]]@meta.data %>% rownames_to_column("X")
    meta2 <- pseudotime[[x]]
    meta3 <- meta1 %>% left_join(meta2 %>% dplyr::select("X", "dpt_pseudotime"), by = "X") %>% column_to_rownames("X")
    obj_only_yo[[x]]@meta.data <- meta3
    obj_only_yo[[x]]
  }
)

names(obj_only_yo) <- c("Theca", "Granulosa", "Luteal")


# calculate the frequency of young and aged samples per clustering
freq_yo_cells <- map(
  obj_only_yo,
  ~ .x@meta.data %>%
    group_by(RNA_snn_res.0.2, group2) %>%
    tally() %>%
    group_by(RNA_snn_res.0.2) %>%
    summarise(freq = n / sum(n), group2 = group2)
)

p1 <- freq_yo_cells[[2]] %>%
  ggplot(aes(RNA_snn_res.0.2, freq, fill = group2)) +
  geom_bar(width = 0.5, stat = "identity") +
  # coord_polar(theta = "y") +
  scale_fill_manual(values = c("Young" = "#DC0000FF", "Age" = "#3C5488FF")) +
  theme_bw() +
  theme(legend.position = "none")

ggsave(filename = "/mnt/disk2/feng/Duan/sub_cluster_analysis/data/sample frequency.pdf", p1, width = 2000, height = 2000, units = "px")

map(
  obj_only_yo,
  ~ FeaturePlot(.x, "dpt_pseudotime") +
    scale_color_continuous(type = "viridis") +
    DimPlot(.x, group.by = "RNA_snn_res.0.2", label = T) +
    plot_layout(ncol = 2)
)


# do DE analysis between young and aged samples in starting or ending cluster
# based on dpt-pseudotime

# for graunulosa cells

# start cluster
de_res_granulosa_start <- obj_only_yo[["Granulosa"]] %>%
  subset(RNA_snn_res.0.2 == 0) %>%
  FindMarkers(ident.1 = "Young", ident.2 = "Age", group.by = "group2")

write.csv(de_res_granulosa_start, "/mnt/disk2/feng/Duan/RNA_velocity/data/de_res_granulosa_start.csv")
de_res_granulosa_start <- read.csv("/mnt/disk2/feng/Duan/RNA_velocity/data/de_res_granulosa_start.csv", row.names = 1)

granulosa_start_down_genes <- de_res_granulosa_start %>% subset(avg_log2FC < -0.5 & p_val_adj < 0.05) %>% arrange(p_val_adj)

granulosa_start_up_genes <- de_res_granulosa_start %>% subset(avg_log2FC > 0.5 & p_val_adj < 0.05) %>% arrange(p_val_adj)

# end1 cluster
de_res_granulosa_end <- obj_only_yo[["Granulosa"]] %>%
  subset(RNA_snn_res.0.2 == 4) %>%
  FindMarkers(ident.1 = "Young", ident.2 = "Age", group.by = "group2")

write.csv(de_res_granulosa_end, "/mnt/disk2/feng/Duan/RNA_velocity/data/de_res_granulosa_end.csv")
de_res_granulosa_end <- read.csv("/mnt/disk2/feng/Duan/RNA_velocity/data/de_res_granulosa_end.csv", row.names = 1)

granulosa_end_down_genes <- de_res_granulosa_end %>% subset(avg_log2FC < -0.5 & p_val_adj < 0.05) %>% arrange(p_val_adj)

granulosa_end_up_genes <- de_res_granulosa_end %>% subset(avg_log2FC > 0.5 & p_val_adj < 0.05) %>% arrange(p_val_adj)


# end2 cluster
de_res_granulosa_end2 <- obj_only_yo[["Granulosa"]] %>%
  subset(RNA_snn_res.0.2 == 3) %>%
  FindMarkers(ident.1 = "Young", ident.2 = "Age", group.by = "group2")

write.csv(de_res_granulosa_end2, "/mnt/disk2/feng/Duan/RNA_velocity/data/de_res_granulosa_end2.csv")
de_res_granulosa_end2 <- read.csv("/mnt/disk2/feng/Duan/RNA_velocity/data/de_res_granulosa_end2.csv", row.names = 1)

granulosa_end2_down_genes <- de_res_granulosa_end2 %>% subset(avg_log2FC < -0.5 & p_val_adj < 0.05) %>% arrange(p_val_adj)

granulosa_end2_up_genes <- de_res_granulosa_end2 %>% subset(avg_log2FC > 0.5 & p_val_adj < 0.05) %>% arrange(p_val_adj)

# chord diagram to show the shared de genes between comparisons
de_genes <- list(granulosa_start_up_genes, granulosa_start_down_genes,
  granulosa_end_up_genes, granulosa_end_down_genes,
  granulosa_end2_up_genes, granulosa_end2_down_genes)

names(de_genes) <- c("start_up", "start_down", "end_up", "end_down", "end2_up", "end2_down")

de_genes_up <- de_genes[c(1, 3, 5)]
de_genes_down <- de_genes[c(2, 4, 6)]

chord_input_up <- map_dfr(
  seq(3),
  \(x) {
    geneset1 <- de_genes_up[[x]] %>% rownames()
    name1 <- names(de_genes_up)[[x]]
    map_dfr(
      seq(3),
      \(y) {
        geneset2 <- de_genes_up[[y]] %>% rownames()
        name2 <- names(de_genes_up)[[y]]
        tibble(
          from = name1,
          to = name2,
          value = length(dplyr::intersect(geneset1, geneset2))
        )
      }
    )
  }
) %>%
  pivot_wider(names_from = to, values_from = value) %>%
  column_to_rownames("from") %>%
  as.matrix()

chord_input_down <- map_dfr(
  seq(3),
  \(x) {
    geneset1 <- de_genes_down[[x]] %>% rownames()
    name1 <- names(de_genes_down)[[x]]
    map_dfr(
      seq(3),
      \(y) {
        geneset2 <- de_genes_down[[y]] %>% rownames()
        name2 <- names(de_genes_down)[[y]]
        tibble(
          from = name1,
          to = name2,
          value = length(dplyr::intersect(geneset1, geneset2))
        )
      }
    )
  }
) %>%
  pivot_wider(names_from = to, values_from = value) %>%
  column_to_rownames("from") %>%
  as.matrix()

chord_diagrm <- function(data, category_colors = c("#9F78D1", "#E67F33", "#71B76A"), link_color = "salmon", alpha = 1) {
  diag_mat <- data
  diag(diag_mat) <- 0

  total_shared <- rowSums(diag_mat)

  unique_genes <- map_dbl(seq(dim(data)[1]), ~ data[.x, .x]) - total_shared
  names(unique_genes) <- rownames(data)

  total_genes <- unique_genes + total_shared

  labels_with_counts <- paste0(rownames(data), " (", total_genes, ")")
  names(labels_with_counts) <- rownames(data)

  category_colors <- category_colors
  names(category_colors) <- rownames(data)

  circos.clear()

  n <- dim(data)[1]
  circos.par(start.degree = 80)

  categories <- rownames(data)
  circos.initialize(factors = categories,
    xlim = cbind(rep(0, n), total_genes))

  circos.track(ylim = c(0, 1), track.height = 0.1, bg.border = NA,
    panel.fun = function(x, y) {

      sector.name <- get.cell.meta.data("sector.index")
      xlim <- get.cell.meta.data("xlim")

      circos.rect(xlim[1], 0, xlim[2], 1,
        col = category_colors[sector.name],
        border = NA)

      circos.text(mean(xlim), 1.6, labels_with_counts[sector.name],
        niceFacing = TRUE, adj = c(0.5, 0), cex = 0.9)
    })

  circos.track(ylim = c(0, 1), track.height = 0.05, bg.border = NA,
    panel.fun = function(x, y) {

      sector.name <- get.cell.meta.data("sector.index")
      u_genes <- unique_genes[sector.name]
      t_genes <- total_genes[sector.name]

      circos.rect(0, 0, u_genes, 1, col = "#f0f0f0", border = NA)


      circos.rect(u_genes, 0, t_genes, 1, col = "#666666", border = NA)
    })


  current_pos <- unique_genes
  link_col <- scales::alpha(link_color, alpha = alpha) 

  for (i in 1:(n - 1)) {
    for (j in (i + 1):n) {

      if (diag_mat[i, j] > 0) { 

        sector1 <- categories[i]
        sector2 <- categories[j]
        value <- diag_mat[i, j]

        start1 <- current_pos[sector1]
        end1 <- start1 + value

        start2 <- current_pos[sector2]
        end2 <- start2 + value

      
        circos.link(sector1, c(start1, end1),
          sector2, c(start2, end2),
          col = link_col, border = NA)

        current_pos[sector1] <- end1
        current_pos[sector2] <- end2
      }
    }
  }
}

pdf("/mnt/disk2/feng/Duan/sub_cluster_analysis/data/chord diagram showing the shared down-regulated genes between young and aged samples in each start and end cluster.pdf", width = 10, height = 10)
colors <- c("#A2005699", "#8491B499", "#F39B7F99")
names(colors) <- c("end2_down", "start_down", "end_down")
chord_diagrm(chord_input_down, link_color = "#D2D5FA", category_colors = colors)
dev.off()

pdf("/mnt/disk2/feng/Duan/sub_cluster_analysis/data/chord diagram showing the shared up-regulated genes between young and aged samples in each start and end cluster.pdf", width = 10, height = 10)
colors <- c("#8491B499", "#F39B7F99", "#A2005699")
chord_diagrm(chord_input_up, link_color = "#FAD9D2", category_colors = colors)
dev.off()


# for theca cells
de_res_theca_start <- obj_only_yo[["Theca"]] %>%
  subset(RNA_snn_res.0.2 == 4) %>%
  FindMarkers(ident.1 = "Young", ident.2 = "Age", group.by = "group2")

write.csv(de_res_theca_start, "/mnt/disk2/feng/Duan/RNA_velocity/data/de_res_theca_start.csv")


de_res_theca_end <- obj_only_yo[["Theca"]] %>%
  subset(RNA_snn_res.0.2 == 2) %>%
  FindMarkers(ident.1 = "Young", ident.2 = "Age", group.by = "group2")

write.csv(de_res_theca_end, "/mnt/disk2/feng/Duan/RNA_velocity/data/de_res_theca_end.csv")


# do DE analysis to compare cells between ending and starting cluster per aging condition

# end1 young vs start young
de_end1_start_granulosa_young <- obj_only_yo[["Granulosa"]] %>%
  subset(
    group2 == "Young" & RNA_snn_res.0.2 %in% c(0, 4)
  ) %>%
  FindMarkers(ident.1 = 4, ident.2 = 0, group.by = "RNA_snn_res.0.2")

write.csv(de_end1_start_granulosa_young, "/mnt/disk2/feng/Duan/RNA_velocity/data/de_end1_vs_start_granulosa_young.csv")
de_end1_start_granulosa_young <- read.csv("/mnt/disk2/feng/Duan/RNA_velocity/data/de_end1_vs_start_granulosa_young.csv", row.names = 1)

granulosa_young_end1_start <- de_end1_start_granulosa_young %>% subset(abs(avg_log2FC) > 0.5 & p_val_adj < 0.05) %>% mutate(group = "young_end1_start")


# end1 old vs start old
de_end1_start_granulosa_old <- obj_only_yo[["Granulosa"]] %>%
  subset(
    group2 == "Age" & RNA_snn_res.0.2 %in% c(0, 4)
  ) %>%
  FindMarkers(ident.1 = 4, ident.2 = 0, group.by = "RNA_snn_res.0.2")

write.csv(de_end1_start_granulosa_old, "/mnt/disk2/feng/Duan/RNA_velocity/data/de_end1_vs_start_granulosa_old.csv")
de_end1_start_granulosa_old <- read.csv("/mnt/disk2/feng/Duan/RNA_velocity/data/de_end1_vs_start_granulosa_old.csv", row.names = 1)

granulosa_old_end1_start <- de_end1_start_granulosa_old %>% subset(abs(avg_log2FC) > 0.5 & p_val_adj < 0.05) %>% mutate(group = "old_end1_start")

# end2 young vs start young
de_end2_start_granulosa_young <- obj_only_yo[["Granulosa"]] %>%
  subset(
    group2 == "Young" & RNA_snn_res.0.2 %in% c(0, 3)
  ) %>%
  FindMarkers(ident.1 = 3, ident.2 = 0, group.by = "RNA_snn_res.0.2")


write.csv(de_end2_start_granulosa_young, "/mnt/disk2/feng/Duan/RNA_velocity/data/de_end2_start_granulosa_young.csv")
de_end2_start_granulosa_young <- read.csv("/mnt/disk2/feng/Duan/RNA_velocity/data/de_end2_start_granulosa_young.csv", row.names = 1)

granulosa_young_end2_start <- de_end2_start_granulosa_young %>% subset(abs(avg_log2FC) > 0.5 & p_val_adj < 0.05) %>% mutate(group = "young_end2_start")


# end2 old vs start old
de_end2_start_granulosa_old <- obj_only_yo[["Granulosa"]] %>%
  subset(
    group2 == "Age" & RNA_snn_res.0.2 %in% c(0, 3)
  ) %>%
  FindMarkers(ident.1 = 3, ident.2 = 0, group.by = "RNA_snn_res.0.2")


write.csv(de_end2_start_granulosa_old, "/mnt/disk2/feng/Duan/RNA_velocity/data/de_end2_start_granulosa_old.csv")
de_end2_start_granulosa_old <- read.csv("/mnt/disk2/feng/Duan/RNA_velocity/data/de_end2_start_granulosa_old.csv", row.names = 1)

granulosa_old_end2_start <- de_end2_start_granulosa_old %>% subset(abs(avg_log2FC) > 0.5 & p_val_adj < 0.05) %>% mutate(group = "old_end2_start")


# load aging atlas
files <- list.files(path = "/mnt/disk2/feng/Duan/aging_score/data", pattern = "Mouse.+", recursive = T, full.names = T)
aging_atlas <- map(files, read.csv)
aging_atlas <- map(aging_atlas, ~ .x %>% mutate(across(everything(), as.character))) %>% bind_rows()

aging_start_up <- dplyr::intersect(rownames(granulosa_start_up_genes), aging_atlas$Symbol)
aging_start_down <- dplyr::intersect(rownames(granulosa_start_down_genes), aging_atlas$Symbol)

aging_end_up <- dplyr::intersect(rownames(granulosa_end_up_genes), aging_atlas$Symbol)
aging_end_down <- dplyr::intersect(rownames(granulosa_end_down_genes), aging_atlas$Symbol)

aging_end2_up <- dplyr::intersect(rownames(granulosa_end2_up_genes), aging_atlas$Symbol)
aging_end2_down <- dplyr::intersect(rownames(granulosa_end2_down_genes), aging_atlas$Symbol)

aging_genes <- unique(c(aging_start_up, aging_start_down, aging_end_up, aging_end_down, aging_end2_up, aging_end2_down))


aging_granulosa_start_up_genes <- granulosa_start_up_genes %>% subset(rownames(.) %in% aging_genes) %>%
  mutate(group = "start_up") %>%
  rownames_to_column("gene")

aging_granulosa_start_down_genes <- granulosa_start_down_genes %>% subset(rownames(.) %in% aging_genes) %>%
  mutate(group = "start_down") %>%
  rownames_to_column("gene")

aging_granulosa_end_up_genes <- granulosa_end_up_genes %>% subset(rownames(.) %in% aging_genes) %>%
  mutate(group = "end_up") %>%
  rownames_to_column("gene")

aging_granulosa_end_down_genes <- granulosa_end_down_genes %>% subset(rownames(.) %in% aging_genes) %>%
  mutate(group = "end_down") %>%
  rownames_to_column("gene")

aging_granulosa_end2_up_genes <- granulosa_end2_up_genes %>% subset(rownames(.) %in% aging_genes) %>%
  mutate(group = "end2_up") %>%
  rownames_to_column("gene")

aging_granulosa_end2_down_genes <- granulosa_end2_down_genes %>% subset(rownames(.) %in% aging_genes) %>%
  mutate(group = "end2_down") %>%
  rownames_to_column("gene")


# for comparing aging and young samples in each start and end cluster
aging_heatmap_input <- bind_rows(aging_granulosa_start_up_genes, aging_granulosa_start_down_genes, aging_granulosa_end_up_genes,
  aging_granulosa_end_down_genes, aging_granulosa_end2_up_genes, aging_granulosa_end2_down_genes)

aging_heatmap_input2 <- aging_heatmap_input %>%
  mutate(
    group2 = case_when(
      str_detect(group, "start") ~ "start",
      str_detect(group, "end2") ~ "end2",
      str_detect(group, "end") ~ "end",
    )
  ) %>%
  pivot_wider(id_cols = group2, names_from = gene, values_from = avg_log2FC) %>%
  mutate(across(everything(), ~ replace_na(.x, 0))) %>%
  column_to_rownames("group2")

aging_heatmap_input3 <- as.matrix(aging_heatmap_input2)

ComplexHeatmap::Heatmap(aging_heatmap_input3, cluster_rows = F)

pdf("/mnt/disk2/feng/Duan/sub_cluster_analysis/data/aging_heatmap_in_start_end_clusters.pdf", width = 8, height = 8)
# pdf("/home/tangfeng/aging_heatmap_in_start_end_clusters.pdf", width = 8, height = 8)
circos.par(gap.degree = 10)
circos.heatmap(aging_heatmap_input3 %>% t(),
  split = NULL,
  cell.border = "black",
  col = colorRamp2(c(-4, 0, 4), c("#3C5488FF", "lightgrey", "#DC0000FF")),
  rownames.side = "inside")
dev.off()


# for comparing young/old samples between end and start cluster
aging_granulosa_young_end1_start <- granulosa_young_end1_start %>% subset(rownames(.) %in% aging_atlas$Symbol) %>% rownames_to_column("gene")
aging_granulosa_old_end1_start <- granulosa_old_end1_start %>% subset(rownames(.) %in% aging_atlas$Symbol) %>% rownames_to_column("gene")

aging_granulosa_young_end2_start <- granulosa_young_end2_start %>% subset(rownames(.) %in% aging_atlas$Symbol) %>% rownames_to_column("gene")
aging_granulosa_old_end2_start <- granulosa_old_end2_start %>% subset(rownames(.) %in% aging_atlas$Symbol) %>% rownames_to_column("gene")

aging_heatmap_input <- bind_rows(aging_granulosa_young_end1_start, aging_granulosa_old_end1_start, aging_granulosa_young_end2_start, aging_granulosa_old_end2_start)

aging_up <- aging_heatmap_input %>% subset(avg_log2FC > 0) %>% pull(gene) %>% unique() %>% str_flatten(collapse = ",")
aging_down <- aging_heatmap_input %>% subset(avg_log2FC < 0) %>% pull(gene) %>% unique() %>% str_flatten(collapse = ",")


aging_heatmap_input2 <- aging_heatmap_input %>%
  pivot_wider(id_cols = group, names_from = gene, values_from = avg_log2FC) %>%
  mutate(across(everything(), ~ replace_na(.x, 0))) %>%
  column_to_rownames("group")

aging_heatmap_input3 <- as.matrix(aging_heatmap_input2)

pdf("/mnt/disk2/feng/Duan/sub_cluster_analysis/data/aging_heatmap_compare_start_end_clusters_in_each_condition.pdf", width = 8, height = 8)
circos.par(gap.degree = 10)
circos.heatmap(aging_heatmap_input3 %>% t(),
  split = NULL,
  cell.border = "black",
  col = colorRamp2(c(-5, 0, 8), c("#3C5488FF", "lightgrey", "#DC0000FF")),
  # dend.side = "outside",
  # dend.track.height = 0.2,
  rownames.side = "inside")

circos.clear()

dev.off()

# geneset scoring to distinguish young and old granulosa cells in each start and end cluster
start_geneset1 <- de_res_granulosa_start %>% subset(avg_log2FC > 0.5 & p_val_adj < 0.05) %>% arrange(p_val_adj) %>% head(50) %>% rownames()
start_geneset2 <- de_res_granulosa_start %>% subset(avg_log2FC < -0.5 & p_val_adj < 0.05) %>% arrange(p_val_adj) %>% head(50) %>% rownames()

end_geneset1 <- de_res_granulosa_end %>% subset(avg_log2FC > 0.5 & p_val_adj < 0.05) %>% arrange(p_val_adj) %>% head(50) %>% rownames()
end_geneset2 <- de_res_granulosa_end %>% subset(avg_log2FC < -0.5 & p_val_adj < 0.05) %>% arrange(p_val_adj) %>% head(50) %>% rownames()

end2_geneset1 <- de_res_granulosa_end2 %>% subset(avg_log2FC > 0.5 & p_val_adj < 0.05) %>% arrange(p_val_adj) %>% head(50) %>% rownames()
end2_geneset2 <- de_res_granulosa_end2 %>% subset(avg_log2FC < -0.5 & p_val_adj < 0.05) %>% arrange(p_val_adj) %>% head(50) %>% rownames()

genesets <- list(start_geneset1, start_geneset2, end_geneset1, end_geneset2, end2_geneset1, end2_geneset2)
geneset_name <- c("start_up", "start_down", "end_up", "end_down", "end2_up", "end2_down")

for (i in seq(6)) {
  obj_only_yo[[2]] <- AddModuleScore(obj_only_yo[[2]], features = list(genesets[[i]]), name = geneset_name[[i]])
}

p4 <- map(
  c(0, 3, 4),
  \(z) {
    if (z == 0) {
      x <- "start_up1"
      y <- "start_down1"
    } else if (z == 4) {
      x <- "end_up1"
      y <- "end_down1"
    } else {
      x <- "end2_up1"
      y <- "end2_down1"
    }
    p <- obj_only_yo[[2]]@meta.data %>%
      subset(RNA_snn_res.0.2 == z) %>%
      ggplot(aes(!!sym(x), !!sym(y), color = group2)) +
      geom_point(size = 0.2) +
      geom_mark_ellipse(aes(fill = group2),
        alpha = 0.15,   # 填充透明度
        color = "black",
        expand = unit(1, "mm"),
        linetype = "dashed") +
      scale_color_manual(values = c("Young" = "#DC0000FF", "Age" = "#3C5488FF")) +
      scale_fill_manual(values = c("Young" = "#DC0000FF", "Age" = "#3C5488FF")) +
      theme_bw() +
      theme(legend.position = "none") +
      theme(
        axis.text = element_text(color = "black", family = "serif")
      )

    p <- rasterise(p, "Point", dpi = 600)
    p <- ggMarginal(p, type = "densigram", fill = "lightgrey", color = "black")
  }
)

names(p4) <- c("C0", "C3", "C4")

imap(
  p4,
  ~ ggsave(filename = paste0("/mnt/disk2/feng/Duan/sub_cluster_analysis/data/", .y, "_gene activty score.pdf"), plot = .x, width = 3000, height = 1500, units = "px")
)
