# Purpose: Per-cell-type age differential expression analysis with Seurat

library(ggplot2, lib.loc = "/usr/local/lib/R/site-library")
library(tidyverse)
library(Seurat)
library(edgeR)
library(ggrepel)

setwd("/mnt/disk2/feng/Duan/preprocess_annotation/plot")

colors <- c("#E64B3599", "#4DBBD599", "#00A08799", "#3C548899", "#F39B7F99", "#8491B499", "#91D1C299", "#DC000099", "#7E614899", "#B09C8599", "#A2005699", "#007B3D99", "#31B7BC99", "#EFD50099", "pink")
colors <- c("#4DBBD599", "#00A08799", "#3C548899",  "#F39B7F99", "#8491B499", "#91D1C299",  "#B09C8599", "#A2005699", "#007B3D99")

# load data
obj_after_anno <- readRDS("/mnt/disk2/feng/Duan/preprocess_annotation/data/obj_after_anno_2025-02-20.rds")
obj_after_anno@meta.data <- obj_after_anno@meta.data %>%
  mutate(sample = str_extract(rownames(.), "[^_]+_\\d+"),
    sample2 = str_remove(sample, "_\\d+"))


# do DE analysis using Seurat default method
obj_after_anno@meta.data["de_group"] <- paste0(obj_after_anno@meta.data$sample2, "_", obj_after_anno$final_cell_label)
seurat_de_res <- map(
  obj_after_anno$final_cell_label %>% unique(),
  function(x) {
    message(paste0("Processing with ", x))
    FindMarkers(
      obj_after_anno,
      ident.1 = paste0("Young_", x),
      ident.2 = paste0("Age_", x),
      group.by = "de_group"
    )
  }
)

names(seurat_de_res) <- obj_after_anno$final_cell_label %>% unique()
saveRDS(seurat_de_res, "seurat_de_res.rds")

seurat_de_res_df <- imap_dfr(
  seurat_de_res,
  \(x, y) {
    x %>%
      rownames_to_column("gene") %>%
      mutate(
        DE = case_when(
          avg_log2FC > 0.5 & p_val_adj < 0.05 ~ "Up",
          avg_log2FC < -0.5 & p_val_adj < 0.05 ~ "Down",
          .default = "No difference"
        ),
        cell_type = y
      )
  }
)

# get top 50 up/down regulated genes for each cell type
seurat_de_res_sub <- seurat_de_res_df %>%
  subset(DE != "No difference") %>%
  subset(cell_type %in% c("Granulosa A", "Granulosa B", "Granulosa C", "Luteal", "Theca")) %>%
  group_by(cell_type, DE) %>%
  arrange(.by_group = TRUE) %>%
  slice_head(n = 50)

luteal_de_genes <- seurat_de_res_sub %>% subset(cell_type == "Luteal") %>% pull(gene)
theca_de_genes <- seurat_de_res_sub %>% subset(cell_type == "Theca") %>% pull(gene)

up_genes <- seurat_de_res_sub %>% subset(DE == "Up")
up_lt <- up_genes %>% subset(cell_type == "Luteal") %>% pull(gene)
up_ltgb <- up_genes %>% subset(cell_type %in% c("Luteal", "Theca", "Granulosa B")) %>% pull(gene)
up_ltgc <- up_genes %>% subset(cell_type %in% c("Luteal", "Theca", "Granulosa C")) %>% pull(gene)

down_genes <- seurat_de_res_sub %>% subset(DE == "Down")
down_ltga <- down_genes %>% subset(cell_type %in% c("Luteal", "Theca", "Granulosa A")) %>% pull(gene)
down_ltgb <- down_genes %>% subset(cell_type %in% c("Luteal", "Theca", "Granulosa B")) %>% pull(gene)
down_ltgc <- down_genes %>% subset(cell_type %in% c("Luteal", "Theca", "Granulosa C")) %>% pull(gene)

# get expression data
only_y_obj <- obj_after_anno %>% subset(sample2 == "Young")
only_o_obj <- obj_after_anno %>% subset(sample2 == "Age")
only_yo_obj <- obj_after_anno %>% subset(sample2 %in% c("Young", "Age"))


# create a function to calculate silhouette score
avg_sil <- function(k, data, scale = T) {
  km <- kmeans(data, centers = k, nstart = 25)
  data <- scale(data)
  sil <- cluster::silhouette(km$cluster, dist(data))
  plot(sil)
  mean(sil[, 3])
}

# create a funtion to obtain the feature pattern
avg_expr_pattern <- function(obj, features, group.by, sub_group, centers = NULL, scale = F, use_knn = F) {

  exp_mat <- AverageExpression(obj, features = features, group.by = group.by)$RNA %>%
    as.data.frame() %>%
    rownames_to_column("gene") %>%
    # pivot_longer(cols = -gene, names_to = "cell_type", values_to = "value") %>%
    pivot_longer(cols = -gene, names_to = c("cell_type", "group"), names_sep = "_") %>%
    subset(cell_type %in% sub_group) # %>%
  # mutate(cell_type = factor(cell_type, levels = sub_group))

  k_exp_mat <- exp_mat %>%
    pivot_wider(names_from = c("cell_type", "group"), values_from = "value") %>%
    column_to_rownames("gene")

  if (use_knn == F) {
    if (is.null(centers)) {
      k_values <- 2:12
      sil_values <- sapply(k_values, avg_sil, data = dist(k_exp_mat), scale = scale)
      best_k <- k_values[which.max(sil_values)]
      centers <-  best_k
      print(paste0("the best k is ", centers, ", the silhouette score is ", max(sil_values)))
    } else {
      centers <- centers
      k_exp_mat <- exp_mat %>%
        pivot_wider(names_from = c("cell_type", "group"), values_from = "value") %>%
        column_to_rownames("gene")
    }

    kmeans_res <- kmeans(k_exp_mat, centers = centers)

  } else {
    knn <- FindNeighbors(as.matrix(k_exp_mat))
    kmeans_res <- kmeans(scale(as.matrix(knn[["nn"]])), centers = centers)
  }

  kmeans_cluster <- kmeans_res$cluster %>% as.data.frame() %>% rownames_to_column("gene")
  colnames(kmeans_cluster)[2] <- "type"
  kmeans_cluster$type <- as.character(kmeans_cluster$type)

  exp_mat %>% left_join(kmeans_cluster, by = "gene")
}

set.seed(1234)

luteal_gene_pattern <- avg_expr_pattern(only_yo_obj,
  features = luteal_de_genes,
  group.by = c("final_cell_label", "sample2"),
  sub_group = "Luteal",
  centers = 9,
  scale = F,
  use_knn = T)


p <- luteal_gene_pattern %>%
  ggplot(aes(group, value, group = gene)) +
  geom_line(color = "lightgrey") +
  geom_line(aes(color = gene), size = 1, data = luteal_gene_pattern %>% subset(gene %in% c("Onecut2", "Igf1", "Esr1"))) +
  geom_point() +
  geom_point(aes(color = gene), data = luteal_gene_pattern %>% subset(gene %in% c("Onecut2", "Igf1", "Esr1"))) +
  theme_bw() +
  # scale_y_continuous(trans = "log2") +
  stat_summary(geom = "line", fun = mean, colour = "black", aes(group = 1), size = 0.7) +
  stat_summary(geom = "point", fun = mean, colour = "red", aes(group = 1)) +
  facet_wrap(~type, scale = "free_y") +
  theme(
    strip.text = element_text(margin = margin(t = 20, unit = "pt"))
  )

ggsave(plot = p, filename = "feature pattern based on kmeans of KNN graph.pdf",
  width = 3000, height = 3000, units = "px")


# volcano plot
theca_down_genes <- c("Amh", "Nr5a2", "Inhbb", "Hsd17b1", "Inhba")
luteal_down_genes <- c("Esr1", "Cyp19a1", "Amh", "Inha", "Igf1") 
granulosa_B_down_genes <- c("Lhcgr", "Cyp19a1", "Vegfa", "Pappa", "Inhba")

all_down_genes <- list(Theca = theca_down_genes, Luteal = luteal_down_genes, "Granulosa B" = granulosa_B_down_genes)

# seurat_de_res <- readRDS("/mnt/disk2/feng/Duan/preprocess_annotation/data/seurat_de_res.rds")

imap(
  seurat_de_res[c(4, 10, 11)],
  \(x, y) {
    print(y)
    data <- x %>% subset(rownames(.) %in% all_down_genes[[y]]) %>% rownames_to_column("gene")
    p <- x %>%
      mutate(
        DE = case_when(
          avg_log2FC > 1 & p_val_adj < 0.05 ~ "Up",
          avg_log2FC < -1 & p_val_adj < 0.05 ~ "Down",
          .default = "No difference"
        )
      ) %>%
      ggplot(aes(avg_log2FC, -log10(p_val_adj), color = DE)) +
      geom_point(alpha = 0.5, size = 2) +
      geom_label_repel(aes(label = gene), data = data) +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
      geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
      scale_color_manual(values = c("Down" = "#3C5488FF", "Up" = "#DC0000FF", "No difference" = "grey")) +
      ggtitle(y) +
      theme_bw() +
      theme(legend.position = "none")

    ggsave(p, filename = paste0(y, "_volcano_plot.pdf"), width = 1500, height = 1500, units = "px")

  }
)

p1 <- DotPlot(obj_after_anno %>% subset(de_group %in% c("Young_Theca", "Age_Theca")),
  features = theca_down_genes, group.by = "de_group", cols = c("lightgrey", "red"), dot.scale = 24) +
  theme(panel.border = element_rect(colour = "black", size = 1.5),
    axis.line.x.bottom = element_blank(),
    axis.line.y.left = element_blank()) +
  theme(axis.title.y.left = element_blank()) + coord_flip()

p2 <- DotPlot(obj_after_anno %>% subset(de_group %in% c("Age_Luteal", "Young_Luteal")),
  features = luteal_down_genes, group.by = "de_group", cols = c("lightgrey", "red"),  dot.scale = 12) +
  theme(panel.border = element_rect(colour = "black", size = 1.5),
    axis.line.x.bottom = element_blank(),
    axis.line.y.left = element_blank()) +
  theme(axis.title.y.left = element_blank()) + coord_flip()

p3 <- DotPlot(obj_after_anno %>% subset(de_group %in% c("Young_Granulosa B", "Age_Granulosa B")),
  features = granulosa_B_down_genes, group.by = "de_group", cols = c("lightgrey", "red"), dot.scale = 12) +
  theme(panel.border = element_rect(colour = "black", size = 1.5),
    axis.line.x.bottom = element_blank(),
    axis.line.y.left = element_blank()) +
  theme(axis.title.y.left = element_blank()) + coord_flip()

p4 <- p1 + p2 + p3

ggsave(p1, filename = "DE genes in Theca.pdf", width = 3000, height = 4000, units = "px")
ggsave(p2, filename = "DE genes in Luteal.pdf", width = 3000, height = 4000, units = "px")
ggsave(p3, filename = "DE genes in granulosa B.pdf", width = 3000, height = 4000, units = "px")


# bar plot showing the number of DE gene per cell type
seurat_de_summary <- imap_dfr(
  seurat_de_res,
  function(x, y) {
    x <- x %>% mutate(DE = case_when(avg_log2FC > 1 & p_val_adj < 0.05 ~ "Up",
      avg_log2FC < -1 & p_val_adj < 0.05 ~ "Down",
      .default = "No difference")) %>%
      count(DE) %>%
      mutate(cell_type = y)
  }
)


p1 <- seurat_de_summary %>%
  subset(DE != "No difference") %>%
  ggplot(aes(fct_reorder(cell_type, -n, sum), n, fill = DE)) +
  geom_bar(stat = "identity", colour = "black") +
  # geom_text(aes(label = n, y = n + 30)) +
  scale_fill_manual(values = c("Down" = "#3C5488FF", "Up" = "#DC0000FF")) +
  theme_bw() +
  theme(axis.text.x.bottom = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.title.x.bottom = element_blank(),
    text = element_text(colour = "black"))

ggsave(p1, filename = "the number of DE genes (2).pdf", width = 2000, height = 1000, units = "px")

# cell identity score calculation
up_regulated_in_young <- map(
  seurat_de_res,
  ~ .x %>%
    subset(avg_log2FC > 1 & p_val_adj < 0.05) %>%
    arrange(p_val_adj) %>%
    head(10) %>%
    rownames()
)

down_regulated_in_young <- map(
  seurat_de_res,
  ~ .x %>%
    subset(avg_log2FC < -1 & p_val_adj < 0.05) %>%
    arrange(p_val_adj) %>%
    head(10) %>%
    rownames()
)


obj_after_anno_only_yo <- obj_after_anno %>% subset(sample2 %in% c("Age", "Young"))
obj_per_cell_type <- SplitObject(obj_after_anno_only_yo, split.by = "final_cell_label")

for (i in seq(length(up_regulated_in_young))[1:13]) {
  cell_type <- names(up_regulated_in_young)[[i]]
  up_features <- up_regulated_in_young[[cell_type]]
  down_features <- down_regulated_in_young[[cell_type]]
  tryCatch(
    expr = {
      obj_per_cell_type[[cell_type]] <- AddModuleScore(obj_per_cell_type[[cell_type]], features = list(up_features), name = paste0("Up_", cell_type))
      obj_per_cell_type[[cell_type]] <- AddModuleScore(obj_per_cell_type[[cell_type]], features = list(down_features), name = paste0("Down_", cell_type))
    },
    error = function(e) print(e)
  )
}

cell_identity_score <- map_dfr(
  names(up_regulated_in_young)[1:13],
  \(x) {
    data <- obj_per_cell_type[[x]]@meta.data
    young_value <- data %>% subset(sample2 == "Young") %>% pull(!!sym(paste0("Up_", x, "1")))
    age_value <- data %>% subset(sample2 == "Age") %>% pull(!!sym(paste0("Up_", x, "1")))
    print(c(x, mean(young_value), mean(age_value)))
    data.frame(cell_type = x, log2FC = log2(mean(young_value) - mean(age_value)))
  }
)

cell_identity_score <- map_dfr(
  names(down_regulated_in_young)[1:13],
  \(x) {
    data <- obj_per_cell_type[[x]]@meta.data
    young_value <- data %>% subset(sample2 == "Young") %>% pull(!!sym(paste0("Down_", x, "1")))
    age_value <- data %>% subset(sample2 == "Age") %>% pull(!!sym(paste0("Down_", x, "1")))
    print(c(x, mean(young_value), mean(age_value)))
    data.frame(cell_type = x, log2FC = log2(mean(age_value) - mean(young_value)))
  }
)
