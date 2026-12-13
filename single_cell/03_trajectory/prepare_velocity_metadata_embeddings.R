# Purpose: Export per-cell-type subcluster metadata and UMAP embeddings

library(clustree)
library(Seurat)
library(tidyverse)

setwd("/mnt/disk2/feng/Duan/preprocess_annotation/data")

# load seurat object
obj_after_anno <- readRDS("../data/obj_after_anno_2025-02-20.rds")

# only remain young and aged samples
obj_after_anno_only_y_o <- obj_after_anno %>% subset(group %in% c(paste0("Age_", seq(3)), paste0("Young_", seq(3))))
obj_after_anno_only_y_o$group2 <- str_extract(obj_after_anno_only_y_o$group, "[^_]+")

obj_after_anno_only_y_o <-  obj_after_anno_only_y_o %>%
  NormalizeData() %>%
  FindVariableFeatures() %>%
  ScaleData() %>%
  RunPCA()  %>%
  FindNeighbors(dims = 1:30, reduction = "integrated.cca") %>%
  FindClusters() %>%
  RunUMAP(dims = 1:30, reduction = "integrated.cca")

obj_after_anno_only_y_o@meta.data <- obj_after_anno_only_y_o@meta.data %>%
  mutate(
    new_label = case_when(
      final_cell_label == "Granulosa A" ~ "Granulosa",
      final_cell_label == "Granulosa B" ~ "Granulosa",
      final_cell_label == "Granulosa C" ~ "Granulosa",
      .default = final_cell_label
    )
  )


obj_per_cell_type <- map(
  unique(obj_after_anno_only_y_o$new_label),
  ~ subset(obj_after_anno_only_y_o, new_label == .x)
)

names(obj_per_cell_type) <- unique(obj_after_anno_only_y_o$new_label)

obj_per_cell_type <- obj_per_cell_type[names(obj_per_cell_type) %in% c("Granulosa", "Theca", "Luteal")]

obj_per_cell_type <- map(
  obj_per_cell_type,
  ~ .x %>%
    NormalizeData() %>%
    FindVariableFeatures() %>%
    ScaleData() %>%
    RunPCA()  %>%
    FindNeighbors(dims = 1:30, reduction = "integrated.cca") %>%
    FindClusters() %>%
    RunUMAP(dims = 1:30, reduction = "integrated.cca")
)

for (resolution in seq(0, 1, length.out = 11)) {
  for (name in names(obj_per_cell_type)) {
    print(paste0("resolution ", resolution, " in ", name))
    obj_per_cell_type[[name]] <- FindClusters(obj_per_cell_type[[name]], resolution = resolution, cluster.name = paste0("resolution_", resolution))
  }
}


# write ideal cluster meta for cell type Granulosa Theca Luteal
map(
  names(obj_per_cell_type),
  ~ write.csv(obj_per_cell_type[[.x]]@meta.data, paste0(.x, " ideal cluster metadata.csv"))
)

# write umap embeddings
map(
  names(obj_per_cell_type),
  ~ write.csv(obj_per_cell_type[[.x]]@reductions$umap@cell.embeddings, paste0(.x, " umap embeddings.csv"))
)

# granulosa 0.2
# theca 0.3
# Luteal 0.4

clustree(obj_per_cell_type[["Luteal"]], prefix = "resolution_")
clustree(obj_per_cell_type[["Granulosa"]], prefix = "resolution_")
clustree(obj_per_cell_type[["Theca"]], prefix = "resolution_")
