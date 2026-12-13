# Purpose: Augur cell-type prioritization and related DE visualization

library(Augur, lib.loc =  "/home/tangfeng/R/x86_64-pc-linux-gnu-library/4.4")
library(Seurat)
library(tidyverse)
library(ggrepel)
library(snowfall)

setwd("/mnt/disk2/feng/Duan/composition_analysis")

# Use Augur to check whether cell type is affected most by shifting conditions
# Augur:  https://www.nature.com/articles/s41587-020-0605-1#Fig1
obj_after_anno_only_y_o <- readRDS("/mnt/disk2/feng/Duan/preprocess_annotation/data/obj_after_anno_2025-02-20.rds")
obj_after_anno_only_y_o$group2 <- str_extract(obj_after_anno_only_y_o$group, "[^_]+")

augur <- calculate_auc(obj_after_anno_only_y_o, label_col = "group2", cell_type_col = "final_cell_label")
auc_df <- as.data.frame(augur$AUC)
auc_df$position <- seq(dim(auc_df)[1])

colors <- c("#E64B3599", "#4DBBD599", "#00A08799", "#3C548899", "#F39B7F99", "#8491B499", "#91D1C299", "#DC000099", "#7E614899", "#B09C8599", "#A2005699", "#007B3D99", "#31B7BC99", "#EFD50099", "pink")
names(colors) <- unique(obj_after_anno_only_y_o$final_cell_label)

p1 <- auc_df %>%
  ggplot(aes(position, auc, fill = cell_type)) +
  geom_text(aes(label = cell_type, y = 0, hjust = 1), family = "serif", color = "black") +
  geom_col(width = 0.9, alpha = 0.5) +
  geom_col(show.legend = FALSE) +
  ylim(0, 1) +
  coord_polar(theta = "y") +
  scale_fill_manual(values = colors) +
  theme_void()

ggsave(p1, filename = "augur_composition_analysis.pdf", dpi = 300, width = 2000, height = 2000, unit = "px")

# load DE 
seurat_de_res <- readRDS("/mnt/disk2/feng/Duan/preprocess_annotation/data/seurat_de_res.rds")
seurat_de_res <- map(
  seurat_de_res,
  function(x) {
    x %>% mutate(DE = abs(avg_log2FC) > 1 & p_val_adj < 0.05)
  }
)
number_DE_genes <- map(seurat_de_res, ~ .x %>% subset(DE == T) %>% nrow())
number_DE_genes <- as.data.frame(number_DE_genes) %>%
  pivot_longer(everything(), names_to = "cell_type", values_to = "number_of_de_genes") %>%
  arrange(desc(number_of_de_genes))


# calculate coefficient of variation to double check agugur-based
# cell composition analysis
# the formula is from the publication
# https://www.nature.com/articles/s43587-025-01020-y
coef_of_var <- function(obj, split.by, label_column, layer = "data", hvg = TRUE, cpus = 16) {
  # # get the HVGs
  hvgs <- VariableFeatures(obj)

  # get all cell types
  cell_types <- unique(obj@meta.data[[label_column]])

  # split obj by conditions
  objs <- SplitObject(obj, split.by = split.by)

  geometric_mean <- function(x) exp(mean(log(x)))

  # process each cell type
  process_each_cell_type <- function(cell_type) {

    filter1 <- objs[[1]]@meta.data %>% subset(get(label_column) == cell_type) %>% rownames()
    value1 <- GetAssayData(objs[[1]] %>% subset(cells = filter1), layer = layer) %>% as.data.frame() %>% subset(rownames(.) %in% hvgs)

    filter2 <- objs[[2]]@meta.data %>% subset(get(label_column) == cell_type) %>% rownames()
    value2 <- GetAssayData(objs[[2]] %>% subset(cells = filter2), layer = layer) %>% as.data.frame() %>% subset(rownames(.) %in% hvgs)

    shared_genes <- dplyr::intersect(rownames(value1), rownames(value2))


    value1 <- value1 %>% subset(rownames(.) %in% shared_genes)
    value1 <- value1[map_int(shared_genes, ~ which(rownames(value1) %in% .x)), ]
    print(rownames(value1)[1:5])
    avg_value1 <- apply(value1, 1, mean)


    value2 <- value2 %>% subset(rownames(.) %in% shared_genes)
    value2 <- value2[map_int(shared_genes, ~ which(rownames(value2) %in% .x)), ]
    avg_value2 <- apply(value2, 1, mean)

    distance <- abs(avg_value1 - avg_value2)
    df <- data.frame(cell_type = cell_type,
      avg = mean(distance),
      sd = sd(distance),
      cell_number = length(filter1) + length(filter2)
    )

  }

  results <- purrr::map_dfr(
    cell_types,
    process_each_cell_type,
    .progress = T
  )
}


res1 <- coef_of_var(obj_after_anno_only_y_o,
  split.by = "group2",
  layer = "data",
  label_column = "final_cell_label")


res2 <- res1 %>%
  mutate(ratio = cell_number / sum(cell_number)) %>%
  mutate(cov1 = sd / avg * ratio) %>%
  mutate(cov2 = sd / avg) %>%
  mutate(position = row_number())

p2 <- res2 %>%
  ggplot(aes(position, cov1, fill = cell_type)) +
  geom_text(aes(label = cell_type, y = 0, hjust = 1), family = "serif", color = "black") +
  geom_col(width = 0.9, alpha = 0.5) +
  geom_col(show.legend = FALSE) +
  ylim(0, 1) +
  coord_polar(theta = "y") +
  scale_fill_manual(values = colors) +
  theme_void()

ggsave(p2, filename = " coefficient_of_variation_analysis.pdf", dpi = 300, width = 2000, height = 2000, unit = "px")
