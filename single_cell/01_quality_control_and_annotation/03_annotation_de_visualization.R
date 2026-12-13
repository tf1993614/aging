# Purpose: Expanded annotation marker and DE visualization

library(ggplot2, lib.loc = "/usr/local/lib/R/site-library")
library(tidyverse)
library(Seurat)
library(arrow)
library(circlize)
library(pheatmap)

setwd("/mnt/disk2/feng/Duan/preprocess_annotation/plot")

# load seurat object
obj_after_anno_only_y_o <- readRDS("../data/obj_after_anno_2025-02-20.rds")
obj_after_anno_only_y_o$group2 <- str_extract(obj_after_anno_only_y_o$group, "[^_]+")

colors <- c("#E64B3599", "#4DBBD599", "#00A08799", "#3C548899", "#F39B7F99", "#8491B499", "#91D1C299", "#DC000099", "#7E614899", "#B09C8599", "#A2005699", "#007B3D99", "#31B7BC99", "#EFD50099", "pink")
names(colors) <- unique(obj_after_anno_only_y_o$final_cell_label)

p1 <- DimPlot(obj_after_anno_only_y_o, label = T, group.by = "final_cell_label", pt.size = NULL, label.color = "black", repel = T) +
  theme_void() +
  scale_color_manual(
    values = colors
  ) +
  theme(
    legend.position = "none",
    text = element_text(family = "serif", size = 2, face = "bold"),
    title = element_blank()
  )

ggsave(p1, filename = "p1-1.pdf", width = 2000, height = 2000, units = "px")

p1_2 <- obj_after_anno_only_y_o@meta.data %>%
  subset(group %in% paste0("Age_", seq(3))) %>%
  ggplot(aes(x = "", fill = factor(final_cell_label))) +
  geom_bar(width = 1) +
  scale_fill_manual(values = colors) +
  coord_polar(theta = "y") +
  theme_void() +
  theme(legend.position = "none")

ggsave(p1_2, filename = "p1-2.png", width = 2000, height = 2000, units = "px")

p1_3 <- obj_after_anno_only_y_o@meta.data %>%
  subset(group %in% paste0("Young_", seq(3))) %>%
  ggplot(aes(x = "", fill = factor(final_cell_label))) +
  geom_bar(width = 1) +
  scale_fill_manual(values = colors) +
  coord_polar(theta = "y") +
  theme_void() +
  theme(legend.position = "none")

ggsave(p1_3, filename = "p1-3.png", width = 2000, height = 2000, units = "px")


oocyte_markers <- c("Gdf9", "Bmp15", "Zp3")
endothelial_markers <- c("Pecam1", "Vwf", "Rnase1", "Cd34")
stromal_markers <- c("Col1a1", "Notch3")
theca_markers <- c("Srd5a1", "Star", "Cyp17a1")
granulosa_markers <- c("Cyp19a1", "Inha", "Amh")
epithelial_markers <- c("Upk1b", "Gpm6a")
luteal_markers <- c("Ptgfr")
t_markers <- c("Cd3d", "Gnly")
b_markers <- c("Cd79a", "Ms4a1")
macrophage_markers <- c("Cd14", "Cd163", "C1qa")
nk_markers <- c("Klrd1", "Cd68", "Nkg7", "Fcgr3a")
erythroid <- c("Hba-a1", "Alas2", "Hbb-bs")

show_markers <- list(
  b_markers,
  endothelial_markers,
  epithelial_markers,
  erythroid,
  granulosa_markers,
  luteal_markers,
  macrophage_markers,
  nk_markers,
  stromal_markers,
  t_markers,
  theca_markers
)


p1_4 <- DotPlot(obj_after_anno_only_y_o, features = unlist(show_markers), group.by = "final_cell_label", dot.scale = 8) +
  # scale_colour_gradient2(low = "#2A7B9B", mid = "#57C785", high = "#EDDD53") +
  scale_colour_gradient2(low = "#1E4147", mid = "#AAC789", high = "#F34A53") +
  theme(
    axis.text.x.bottom = element_text(angle = 45, vjust = 1, hjust = 1),
    axis.title.x.bottom = element_blank(),
    axis.title.y.left = element_blank(),
    axis.ticks.x.bottom = element_blank(),
    axis.ticks.y.left = element_blank(),
    axis.line.x.bottom = element_line(linewidth = 0),
    axis.line.y.left = element_line(linewidth = 0),
    panel.border = element_rect(colour = "black", size = 1)
  )

ggsave(p1_4, filename = "p1-4.pdf", width = 3000, height = 2000, units = "px")

de_genes <- readRDS("../data/seurat_de_res.rds")

top50_genes <- map(
  de_genes,
  function(x) {
    x %>%
      subset(avg_log2FC > 1 & p_val_adj < 0.05) %>%
      arrange(desc(avg_log2FC)) %>%
      head(50)  %>%
      rownames()
  }
)

p <- imap(
  top50_genes,
  \(x, y) {
    sub_obj <- subset(obj_after_anno_only_y_o, final_cell_label == y)
    sub_obj <- ScaleData(sub_obj, features = x)
    DoHeatmap(sub_obj, features = x, group.by = "group2")
  }
)
ggsave(p[[1]], filename = "test.pdf", width = 2000, height = 4000, units = "px")


unique_top_50_genes <- map(
  seq(length(top50_genes)),
  function(x) {
    data <- top50_genes[[x]]
    data2 <- top50_genes[seq(length(top50_genes)) != x]
    for (i in data2) {
      data <- dplyr::setdiff(data, i)
    }
    data
  },
  .progress = T
)

names(unique_top_50_genes) <- names(top50_genes)

for (i in seq(length(unique_top_50_genes))) {
  message(paste0("processing with ", i))
  obj_after_anno_only_y_o <- AddModuleScore(obj_after_anno_only_y_o, features = list(unique_top_50_genes[[i]]), name = names(unique_top_50_genes)[[i]])
}

meta <- obj_after_anno_only_y_o@meta.data

obj_after_anno_only_y_o <- ScaleData(obj_after_anno_only_y_o, features = unlist(unique_top_50_genes))

p1_5 <- DoHeatmap(obj_after_anno_only_y_o,
  features = unlist(unique_top_50_genes),
  group.by = "final_cell_label") 

ggsave(p1_5, filename = "p1-5.pdf", width = 2000, height = 6000, units = "px")

heatmap_data <- obj_after_anno_only_y_o@meta.data %>%
  dplyr::select(final_cell_label, ends_with("1"))

rownames(heatmap_data) <- NULL

heatmap_data <- heatmap_data %>% dplyr::select(-final_cell_label)

p1_6 <- pheatmap(
  heatmap_data,
  scale = "column",
  cluster_rows = F,
  cluster_cols = F,
  show_rownames = F
)

DotPlot(obj_after_anno_only_y_o, features = c("Granulosa A1"), group.by = "final_cell_label")

# find markers for each cell type
Idents(obj_after_anno_only_y_o) <- obj_after_anno_only_y_o$final_cell_label
cell_markers <- FindAllMarkers(obj_after_anno_only_y_o)
write.csv(cell_markers, "../data/cell_markers_20260421.csv")
cell_markers <- read.csv("../data/cell_markers_20260421.csv")

top50_markers <- cell_markers %>%
  subset(pct.1 > 0.5 & avg_log2FC > 1) %>%
  group_by(cluster) %>%
  top_n(n = 50, wt = pct.1)

obj_after_anno_only_y_o <- ScaleData(obj_after_anno_only_y_o, features = top50_markers$gene)

obj_after_anno_only_y_o$final_cell_label <- factor(obj_after_anno_only_y_o$final_cell_label,
  levels = c("Stroma A", "Endothelium", "Epithelium", "Erythroid",
    "Stroma B", "Theca", "Granulosa A",
    "Granulosa B", "Granulosa C", "NK cell",
    "Macrophage", "Lymphocytes", "B cell",
    "T cell", "Luteal"))

top50_markers_reorder <- map_dfr(
  c("Stroma A", "Endothelium", "Epithelium", "Erythroid",
    "Stroma B", "Theca", "Granulosa A",
    "Granulosa B", "Granulosa C", "NK cell",
    "Macrophage", "Lymphocytes", "B cell",
    "T cell", "Luteal"),
  \(x) {
    top50_markers %>%
      subset(cluster == x)
  }
)

p <- DoHeatmap(obj_after_anno_only_y_o,
  features = top50_markers_reorder$gene, 
  group.colors = colors,
  label = F
) +
  scale_fill_gradient2(low = "#c621e5", mid = "black", high = "#6ef195") +
  theme_void() +
  theme(
    axis.text.y = element_blank()
  )

ggsave(plot = p, filename = "cell marker heatmap.pdf", width = 10, height = 15, units = "cm", dpi = 600)

# load DE genes
de_genes <- readRDS("/mnt/disk2/feng/Duan/preprocess_annotation/data/seurat_de_res.rds")

de_genes <- map(
  de_genes,
  function(x) {
    x %>% subset(abs(avg_log2FC) > 1 & p_val_adj < 0.05) %>% rownames_to_column("SYMBOL")
  }
)

de_genes_up <- map(
  de_genes,
  \(x) {
    x %>% subset(avg_log2FC > 0)
  }
)

de_genes_down <- map(
  de_genes,
  \(x) {
    x %>% subset(avg_log2FC < 0)
  }
)

steroidogenesis_de_genes_up <- de_genes_up[c("Theca", "Luteal", "Granulosa A", "Granulosa B", "Granulosa C")]
steroidogenesis_de_genes_down <- de_genes_down[c("Theca", "Luteal", "Granulosa A", "Granulosa B", "Granulosa C")]

chord_input_up <- map_dfr(
  c("Theca", "Luteal", "Granulosa A", "Granulosa B", "Granulosa C"),
  \(x) {
    geneset1 <- steroidogenesis_de_genes_up[[x]] %>% pull(SYMBOL)
    name1 <- x
    map_dfr(
      c("Theca", "Luteal", "Granulosa A", "Granulosa B", "Granulosa C"),
      \(y) {
        geneset2 <- steroidogenesis_de_genes_up[[y]] %>% pull(SYMBOL)
        name2 <- y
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
  c("Theca", "Luteal", "Granulosa A", "Granulosa B", "Granulosa C"),
  \(x) {
    geneset1 <- steroidogenesis_de_genes_down[[x]] %>% pull(SYMBOL)
    name1 <- x
    map_dfr(
      c("Theca", "Luteal", "Granulosa A", "Granulosa B", "Granulosa C"),
      \(y) {
        geneset2 <- steroidogenesis_de_genes_down[[y]] %>% pull(SYMBOL)
        name2 <- y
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

pdf("chord diagram showing the shared up-regulated genes between luteal and theca.pdf", width = 10, height = 10)
chord_diagrm(chord_input_up[1:2, 1:2],
  category_colors = c("#3C548899", "#B09C8599"), link_color =  "#FAD9D2")
dev.off()

pdf("chord diagram showing the shared down-regulated genes between luteal and theca.pdf", width = 10, height = 10)
chord_diagrm(chord_input_down[1:2, 1:2],
  category_colors = c("#3C548899", "#B09C8599"), link_color = "#D2D5FA")
dev.off()
