# Purpose: Compile aging genes and score modules with extra plots

library(ggplot2, lib.loc = "/usr/local/lib/R/site-library") 
library(Matrix, lib.loc = "/usr/lib/R/library")
library(tidyverse)
library(Seurat)
library(arrow)
library(qs)

setwd("/mnt/disk2/feng/Duan/aging_score/")

# get the aging gene sey from Aging atlas
# https://ngdc.cncb.ac.cn/aging/age_related_genes
files <- list.files(path = "./data", pattern = "Mouse.+", recursive = T, full.names = T)
aging_atlas <- map(files, read.csv)
aging_atlas <- map(aging_atlas, ~ .x %>% mutate(across(everything(), as.character))) %>% bind_rows()


# get DE genes per cell type
seurat_de_res <- readRDS("/mnt/disk2/feng/Duan/preprocess_annotation/data/seurat_de_res.rds")

seurat_de_genes_up <- map(
  seurat_de_res,
  function(x) {
    x %>% subset(avg_log2FC > 0.5 & p_val_adj < 0.05) %>% rownames_to_column("SYMBOL")
  }
)

seurat_de_genes_down <- map(
  seurat_de_res,
  function(x) {
    x %>% subset(avg_log2FC < -0.5 & p_val_adj < 0.05) %>% rownames_to_column("SYMBOL")
  }
)

mouse_id2symbol <- read.csv("/mnt/disk2/feng/Duan/aging_score/data/mouse_id2symbol.csv")

seurat_de_genes_up <- map(
  seurat_de_genes_up,
  function(x) {
    x <- x %>% left_join(
      mouse_id2symbol,
      join_by(SYMBOL == SYMBOL),
      multiple = "first"
    )

    x[["ENTREZID"]] %>% as.character()
  }
)


seurat_de_genes_down <- map(
  seurat_de_genes_down,
  function(x) {
    x <- x %>% left_join(
      mouse_id2symbol,
      join_by(SYMBOL == SYMBOL),
      multiple = "first"
    )

    x[["ENTREZID"]] %>% as.character()
  }
)


de_aging_genes_up <- map(
  seurat_de_genes_up,
  function(x) {
    data <- dplyr::intersect(x, as.character(aging_atlas$Gene_ID)) %>% as.numeric() %>%  as.data.frame()
    colnames(data) <- "ENTREZID"

    data %>% left_join(mouse_id2symbol, join_by(ENTREZID == ENTREZID), multiple = "first") %>% pull(SYMBOL)
  }
)

de_aging_genes_down <- map(
  seurat_de_genes_down,
  function(x) {
    data <- dplyr::intersect(x, as.character(aging_atlas$Gene_ID)) %>% as.numeric() %>%  as.data.frame()
    colnames(data) <- "ENTREZID"

    data %>% left_join(mouse_id2symbol, join_by(ENTREZID == ENTREZID), multiple = "first") %>% pull(SYMBOL)
  }
)

de_aging_genes_up <- de_aging_genes_up[map_lgl(de_aging_genes_up, ~ length(.x) != 0)]
de_aging_genes_down <- de_aging_genes_down[map_lgl(de_aging_genes_down, ~ length(.x) != 0)]

saveRDS(de_aging_genes_down, "de_aging_genes_down.rds")
saveRDS(de_aging_genes_up, "de_aging_genes_up.rds")

# de_aging_genes_down <- readRDS("de_aging_genes_down.rds")
# de_aging_genes_up <- readRDS("de_aging_genes_up.rds")

de_aging_genes_down <- map(
  de_aging_genes_down,
  function(x) {
    size <- length(x)
    range <- 50 - size
    c(x, rep(NA, range))
  }
)


de_aging_genes_up <- map(
  de_aging_genes_up,
  function(x) {
    size <- length(x)
    range <- 50 - size
    c(x, rep(NA, range))
  }
)

write.csv(as.data.frame(de_aging_genes_down), "de_aging_genes_down.csv")
write.csv(as.data.frame(de_aging_genes_up), "de_aging_genes_up.csv")

# import Seurta object
obj_after_anno <- readRDS("/mnt/disk2/feng/Duan/preprocess_annotation/data/obj_after_anno_2025-02-20.rds")
obj_after_anno_only_y_o <- subset(obj_after_anno, group %in% c(paste0("Young_", seq(3)), paste0("Age_", seq(3))))
obj_after_anno_only_y_o$group2 <- str_extract(obj_after_anno_only_y_o$group, "[^_]+")

example <- DimPlot(obj_after_anno_only_y_o, cols = c("#E64B3599", "#4DBBD599", "#00A08799", "#3C548899", "#F39B7F99", "#8491B499", "#91D1C299", "#DC000099", "#7E614899", "#B09C8599", "#A2005699", "#007B3D99", "#31B7BC99", "#EFD50099")) +
  theme_dark() +
  theme(
    axis.line.x.bottom  = element_blank(),
    axis.line.y.left = element_blank(),
    axis.title.x.bottom = element_blank(),
    axis.title.y.left = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "black"),
    # legend.position = "none",
    axis.text.x.bottom = element_blank(),
    axis.text.y.left = element_blank(),
    axis.ticks.x.bottom = element_blank(),
    axis.ticks.y.left = element_blank()
  )

ggsave(example, filename = "example.png", width = 2000, height = 1500, units = "px")


# gene set score for de_up_aging_genes
for (i in seq(length(de_aging_genes_up))) {
  message(str_glue("Processing with {names(de_aging_genes_up)[i]}"))
  obj_after_anno_only_y_o <- AddModuleScore(obj_after_anno_only_y_o, features = list(de_aging_genes_up[[i]]), name = paste0("Up_", names(de_aging_genes_up)[i]))
}

# gene set score for de_down_aging_genes
for (i in seq(length(de_aging_genes_down))) {
  message(str_glue("Processing with {names(de_aging_genes_down)[i]}"))
  obj_after_anno_only_y_o <- AddModuleScore(obj_after_anno_only_y_o, features = list(de_aging_genes_down[[i]]), name = paste0("Down_", names(de_aging_genes_down)[i]))
}

# wilcox test to check whether there is difference
# between young and age samples regarding gene set score
gene_set_score <- obj_after_anno_only_y_o@meta.data %>%
  dplyr::select(starts_with("Up"),
    starts_with("Down"),
    "final_cell_label",
    "group2")

gene_set_name <- colnames(gene_set_score)[c(1:(dim(gene_set_score)[2] - 2))]

gene_set_wilcox_test <- imap(
  gene_set_name,
  function(x, y) {
    data <- gene_set_score[, c(x, "final_cell_label", "group2")]
    data <- data %>% subset(final_cell_label == str_remove_all(x, "Up_|Down_|1"))
    comp1 <- data %>% subset(group2 == "Young") %>% pull(x)
    comp2 <- data %>% subset(group2 == "Age") %>% pull(x)
    print(comp1)
    print(comp2)
    wilcox.test(comp1, comp2, alternative = "greater")
  }
)

gene_set_score_plot <- gene_set_score %>%
  pivot_longer(1:22, names_sep = "_", names_to = c("state", "cell_type"), values_to = "value")

# visualize the module score of DE aging down-regulated genes in aged samples
gene_set_score_plot %>%
  subset(state == "Down") %>%
  ggplot(aes(cell_type, value, fill = group2)) +
  geom_boxplot() +
  stat_summary(fun = mean, geom = "point",
    size = 2, color = "red",
    aes(x = cell_type, group = group2),
    position = position_dodge(width = 0.7)) +
  scale_x_discrete(labels = ~ str_remove(.x, "\\d+")) +
  theme_bw() +
  theme(
    axis.text.x.bottom = element_text(angle = 45, hjust = 1, vjust = 1)
  )

# visualize the module score of DE aging up-regulated genes in aged samples
gene_set_score_plot %>%
  subset(state == "Up") %>%
  ggplot(aes(cell_type, value, fill = group2)) +
  geom_boxplot() +
  stat_summary(fun = mean, geom = "point",
    size = 2, color = "red",
    aes(x = cell_type, group = group2),
    position = position_dodge(width = 0.7)) +
  scale_x_discrete(labels = ~ str_remove(.x, "\\d+")) +
  theme_bw() +
  theme(
    axis.text.x.bottom = element_text(angle = 45, hjust = 1, vjust = 1)
  )

# module score on each cell type
obj_after_anno_only_y_o <- readRDS("/mnt/disk2/feng/Duan/preprocess_annotation/data/obj_after_anno_2025-02-20.rds")
obj_after_anno_only_y_o$group2 <- str_extract(obj_after_anno_only_y_o$group, "[^_]+")

obj_per_cell_type <- map(
  unique(obj_after_anno_only_y_o$final_cell_label),
  ~ subset(obj_after_anno_only_y_o, final_cell_label == .x)
)

names(obj_per_cell_type) <- unique(obj_after_anno_only_y_o$final_cell_label)

obj_per_cell_type <- map(
  names(de_aging_genes_down),
  \(x) {
    obj_per_cell_type[[x]] <- AddModuleScore(obj_per_cell_type[[x]], features = list(de_aging_genes_down[[x]]), name =  paste0("Down_", x))
  }
)

names(obj_per_cell_type) <- names(de_aging_genes_down)

summary_res <- imap_dfr(
  obj_per_cell_type,
  \(x, y) {
    meta <- x@meta.data %>% dplyr::select(group2, !!sym(paste0("Down_", y, 1))) %>%
      rename(score := !!sym(paste0("Down_", y, 1))) %>%
      mutate(cell_type = y)
  }
)

summary_mean <- summary_res %>%
  group_by(cell_type, group2) %>%
  summarise(score = mean(score))

summary_density_mean <- summary_res %>%
  group_by(cell_type, group2) %>%
  group_split() %>%
  map_dfr(
    \(x) {
      density_df <- data.frame(score = density(x$score)$x[which(max(density(x$score)$y) == density(x$score)$y)]) %>%
        mutate(cell_type = unique(x$cell_type),
          group2 = unique(x$group2))
    }
  )


p1 <- summary_res %>%
  subset(cell_type %in% c("Granulosa A", "Granulosa B", "Granulosa C", "Theca", "Luteal")) %>%
  ggplot(aes(score, fill = group2)) +
  geom_density(alpha = 0.5) +
  facet_wrap(~cell_type, scales = "free") +
  geom_vline(
    data = summary_density_mean %>%
      subset(cell_type %in% c("Granulosa A", "Granulosa B", "Granulosa C", "Theca", "Luteal")),
    aes(xintercept = score, color = group2),
    linewidth = 0.5,
    linetype = "dashed"
  )  +
  theme_bw() +
  theme(panel.grid.minor = element_blank()) +
  scale_color_manual(values = c("Young" = "#DC0000FF",  "Age" = "#3C5488FF")) +
  scale_fill_manual(values = c("Young" = "#DC0000FF",  "Age" = "#3C5488FF"))

ggsave(p1, filename = "aging_module_score_per_cell_type(density plot).pdf", width = 3000, height = 1500, units = "px")


p1 <- summary_res %>%
  ggplot(aes(cell_type, score, fill = group2)) +
  geom_boxplot(colour = "black", outlier.size = 0.5) +
  # geom_point(aes(cell_type, score, fill = group2), color = "lightgrey", data = summary_mean) +
  stat_summary(fun = mean, geom = "point",
    color = "lightgrey", size = 2, shape = 18,
    position =  position_dodge2(width = 0.75, padding = 0.3, preserve = "single")) +
  scale_fill_manual(values = c("Young" = "#DC0000FF",  "Age" = "#3C5488FF")) +
  theme_bw()

ggsave(p1, filename = "aging_module_score_per_cell_type.pdf", width = 3000, height = 1500, units = "px")
