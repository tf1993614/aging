# Purpose: Clustering reference label transfer SingleR and manual annotation

library(ggplot2, lib.loc = "/usr/local/lib/R/site-library") 
library(tidyverse)
library(Seurat)
library(arrow)
library(SingleCellExperiment)

setwd("/mnt/disk2/feng/Duan/preprocess_annotation/")

# load data
obj_integration <- readRDS("data/obj_final_integration.rds")

# re join layers after integration
obj_integration[["RNA"]] <- JoinLayers(obj_integration[["RNA"]])

obj_integration <- obj_integration %>%
  NormalizeData() %>%
  FindVariableFeatures() %>%
  ScaleData() %>%
  RunPCA()  %>%
  FindNeighbors(dims = 1:30, reduction = "integrated.cca") %>%
  FindClusters() %>%
  RunUMAP(dims = 1:30, reduction = "integrated.cca")

# save the object after standard pipeline again
saveRDS(obj_integration, "obj_integration_2024_12_10.rds")

# read object
obj_integration <- readRDS("obj_integration_2024_12_10.rds")

# load reference data
reference <- readRDS("/data/beifen/feng/Data/label_transfer_reference/GSE232309_age.combined.RDS")
reference[["RNA"]] <- as(reference[["RNA"]], "Assay5")

# check whether batch effect exists
# in the reference
DimPlot(reference, group.by = c("orig.ident", "cluster.names")) # seem there is no apparent batch effect, so no need to do data integration

# do traditional pipeline
reference <- reference %>%
  NormalizeData() %>%
  FindVariableFeatures() %>%
  ScaleData() %>%
  RunPCA()

DimPlot(reference, group.by = "cluster.names")

# find anchors in reference data
anchors <- FindTransferAnchors(reference = reference,
  query = obj_integration,
  dims = 1:30,
  reference.reduction = "pca")

# do label transfer
predictions <- TransferData(anchorset = anchors, refdata = reference$cluster.names, dims = 1:30)
names(predictions)[1] <- "seurat_pred"

# add label result to
obj_integration <- AddMetaData(obj_integration, metadata = predictions)

# show the clustering and transfer labels
p1 <- DimPlot(obj_integration, group.by = "seurat_clusters", label = T)
p2 <- DimPlot(obj_integration, group.by = "seurat_pred", label = T)

p1 + p2

# try label transfer using SingleR
sce_ref <- SingleCellExperiment(list(counts = GetAssayData(reference, layer = "counts")))
sce_test <- SingleCellExperiment(list(counts = GetAssayData(obj_integration, layer = "counts")))

sce_ref <- scuttle::logNormCounts(sce_ref)
sce_test <- scuttle::logNormCounts(sce_test)

# load SingleR
# need to terminate R session since GenomeInfoDb version required by SingleR conflicts with Seurat
# Session -> Terminate R
.libPaths(c("/home/tangfeng/R/x86_64-pc-linux-gnu-library/4.3", .libPaths()))
library(SingleR)

singler_pred <- SingleR(test = sce_test, ref = sce_ref, labels = reference@meta.data[["cluster.names"]], de.method = "wilcox")
saveRDS(singler_pred, "singler_pred.rds")
singler_pred <- readRDS("singler_pred.rds")

# add singleR prediction into object
obj_integration <- AddMetaData(obj_integration, metadata = singler_pred$pruned.labels, col.name = "singleR_pred")
p3 <- DimPlot(obj_integration, group.by = "singleR_pred", label = T)

# # using singleR for label transfer on each sample
obj_lists = SplitObject(obj_integration, "group")
obj_lists = map(
  obj_lists,
  function(x) {
    sce = SingleCellExperiment(list(counts = GetAssayData(x, layer = "counts")))
    sce = scuttle::logNormCounts(sce)
  }
)

singler_pred_per_sample = map(
  obj_lists,
  ~ SingleR(test = .x, ref = sce_ref, labels = reference@meta.data[["cluster.names"]], de.method = "wilcox")
)
saveRDS(singler_pred_per_sample, "singler_pred_per_sample.rds")
singler_pred_per_sample = readRDS("singler_pred_per_sample.rds")

# add singleR prediction per sample into each object
obj_lists = SplitObject(obj_integration, "group")
obj_lists = map2(
  obj_lists,
  singler_pred_per_sample,
  ~ AddMetaData(.x, .y$pruned.labels, col.name = "singleR_pred")
)

imap(
  obj_lists,
  ~ .x %>% DimPlot(group.by = "singleR_pred") + ggtitle(paste0(.y, "_singleR_pred"))
)

# use clustree to find an ideal resolution for clustering
library(ggplot2) 
library(clustree)
obj_integration <- FindClusters(obj_integration, resolution = 0.2)
df <- obj_integration@meta.data %>% dplyr::select(starts_with("RNA"))
colnames(df) <- str_replace(colnames(df), "_snn_res\\.", "")
clustree::clustree(df, prefix = "RNA")

DimPlot(obj_integration, group.by = "RNA_snn_res.0.2", label = T)

# find shared labels between singleR and Seurat predictions
predictions <- obj_integration@meta.data %>%
  mutate(selection = singleR_pred == seurat_pred) %>%
  dplyr::select(singleR_pred, seurat_pred, selection) %>%
  mutate(selection = if_else(is.na(selection), FALSE, selection)) %>%
  mutate(new_label = if_else(selection == TRUE, singleR_pred, "doubt"))

obj_integration$robust_pred <- predictions$new_label

highlight_label <- function(data, label_column, label) {
  colors1 <- rep("lightgrey", 15)
  colors2 <- "red"
  names(colors1) <- unique(data[[label_column, drop = T]])[unique(data[[label_column, drop = T]]) != label]
  names(colors2) <- label

  DimPlot(data, group.by = label_column) +
    scale_color_manual(
      values = c(colors1, colors2)
    )
}


robust_pred <- predictions %>% subset(selection == TRUE)
doubt_pred <- predictions %>% subset(selection == FALSE)

predictions %>%
  count(new_label) %>%
  ggplot(aes(fct_reorder(new_label, n), n, fill = new_label)) +
  geom_bar(stat = "identity") +
  theme_bw() +
  theme(legend.position = "none",
    axis.text.x.bottom = element_text(angle = 45, hjust = 1, vjust = 1))


# Find markers in each cluster
Idents(obj_integration)
markers_0.8 <- FindAllMarkers(obj_integration, only.pos = T)
saveRDS(markers_0.8, "cluster_markers_0.8.rds")
markers_0.8 <- readRDS("cluster_markers_0.8.rds")

Idents(obj_integration) <- obj_integration@meta.data$RNA_snn_res.0.2
markers_0.2 <- FindAllMarkers(obj_integration, only.pos = T)
saveRDS(markers_0.2, "cluster_markers_0.2.rds")
markers_0.2 <- readRDS("cluster_markers_0.2.rds")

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

all_markers <- list(
  oocyte_markers,
  endothelial_markers,
  stromal_markers,
  theca_markers,
  granulosa_markers,
  epithelial_markers,
  luteal_markers,
  t_markers,
  b_markers,
  macrophage_markers,
  nk_markers,
  erythroid
)

DotPlot(obj_integration, features = unlist(all_markers), group.by = "RNA_snn_res.0.2") +
  theme(
    axis.text.x.bottom = element_text(angle = 45, vjust = 1, hjust = 1)
  ) +
  coord_flip()


# check luteal cell annotation
FeaturePlot(obj_integration, "Ptgfr", pt.size = 2, order = T)
highlight_label(obj_integration, "robust_pred", "Luteal")

# check B cell annotation
FeaturePlot(obj_integration, c("Ms4a1", "Cd79a"), pt.size = 2, order = T)
highlight_label(obj_integration, "robust_pred", "B-Lymphocytes")
markers_0.2 %>% subset(cluster == 11) %>% subset(gene %in% c("Ms4a1", "Cd79a")) %>% View()

# check granulosa cell annotation
FeaturePlot(obj_integration, c("Cyp19a1", "Amh", "Inha", "Nr5a2"), pt.size = 0.5, order = T)
highlight_label(obj_integration, "robust_pred", "Granulosa A")
highlight_label(obj_integration, "robust_pred", "Granulosa B")
markers_0.2 %>% subset(cluster == 1) %>% subset(gene %in% c("Cyp19a1", "Amh", "Inha"))  %>% View()
markers_0.2 %>% subset(cluster == 5) %>% subset(gene %in% c("Cyp19a1", "Amh", "Inha", "Nr5a2"))  %>% View()

# check stroma cell annotation
FeaturePlot(obj_integration, c("Col1a1", "Notch3", "Inha"), pt.size = 0.5, order = T)
highlight_label(obj_integration, "robust_pred", "Stroma A")
highlight_label(obj_integration, "robust_pred", "Stroma B")
highlight_label(obj_integration, "robust_pred", "Stroma C")
markers_0.2 %>% subset(cluster %in% c(0, 2, 6)) %>% subset(gene == "Col1a1")  %>% View()
markers_0.2 %>% subset(cluster %in% c(8)) %>% subset(gene == "Notch3")  %>% View()

# check T cell annotation
FeaturePlot(obj_integration, c("Cd3d", "Cd3e"), pt.size = 0.5, order = T)
highlight_label(obj_integration, "robust_pred", "T-Lymphocytes")
markers_0.2 %>% subset(cluster %in% c(10)) %>% subset(gene %in% c("Cd3d", "Cd3e"))  %>% View()

# check NK cell annotation
FeaturePlot(obj_integration, c("Klrd1", "Nkg7", "Cd16"), pt.size = 0.5, order = T)
markers_0.2 %>%
  subset(cluster %in% c(10)) %>%
  subset(gene %in% c("Klrd1", "Nkg7", "Cd16"))  %>% View()

# check phageocytes cell annotation
FeaturePlot(obj_integration, c("Cd14", "Cd168", "C1qa"), pt.size = 0.5, order = T)
highlight_label(obj_integration, "robust_pred", "Phagocytes A")
highlight_label(obj_integration, "robust_pred", "Phagocytes B")
markers_0.2 %>%
  subset(cluster %in% c(7)) %>%
  subset(gene %in% c("Cd14", "Cd168", "C1qa"))  %>% View()

# check theca cell annotation
FeaturePlot(obj_integration, theca_markers, pt.size = 0.5, order = T)
highlight_label(obj_integration, "robust_pred", "Theca")
markers_0.2 %>%
  subset(cluster %in% c(4)) %>%
  subset(gene %in% theca_markers)  %>% View()

# check endothelial cell annotation
FeaturePlot(obj_integration, endothelial_markers, pt.size = 0.5, order = T)
highlight_label(obj_integration, "robust_pred", "Endothelium")
markers_0.2 %>%
  subset(cluster %in% c(3, 12)) %>%
  subset(gene %in% endothelial_markers)  %>% View()

# check epithelial cell annotation
FeaturePlot(obj_integration, epithelial_markers, pt.size = 0.5, order = T)
highlight_label(obj_integration, "robust_pred", "Epithelium A")
highlight_label(obj_integration, "robust_pred", "Epithelium B")
markers_0.2 %>%
  subset(cluster %in% c(3, 12)) %>%
  subset(gene %in% epithelial_markers)  %>% View()

# config final cell label
obj_integration$umap1 <- obj_integration@reductions$umap@cell.embeddings[, 1]
obj_integration$umap2 <- obj_integration@reductions$umap@cell.embeddings[, 2]
cd3d_expression <- GetAssayData(obj_integration, slot = "data") %>%
  subset(rownames(.) == "Cd3d") %>% t()
obj_integration$cd3d_expression <- cd3d_expression

obj_integration@meta.data <- obj_integration@meta.data %>%
  mutate(
    reogranize_cell_label = case_when(
      RNA_snn_res.0.2 == 9 ~ "Luteal",
      RNA_snn_res.0.2 == 11 & (umap1 < -7.5 & umap2 > 7.5)  ~ "B cell",
      RNA_snn_res.0.2 == 11 & umap1 > -7.5  ~ "Lymphocytes",
      RNA_snn_res.0.2 == 5 & (umap1 < -10 & umap2 > -1)  ~ "Granulosa A",
      RNA_snn_res.0.2 == 5 & umap1 > -10   ~ "Granulosa B",
      RNA_snn_res.0.2 == 1 & (umap1 > -12 & umap2 < -1)  ~ "Granulosa B",
      RNA_snn_res.0.2 == 1 & umap1 < -12   ~ "Granulosa C",
      RNA_snn_res.0.2 %in% c(0, 2, 6) ~ "Stroma A",
      RNA_snn_res.0.2 %in% c(8) ~ "Stroma B",
      RNA_snn_res.0.2 == 10 & cd3d_expression != 0 ~ "T cell",
      RNA_snn_res.0.2 == 10 & cd3d_expression == 0 ~ "NK cell",
      RNA_snn_res.0.2 == 7 ~ "Macrophage",
      RNA_snn_res.0.2 == 4 ~ "Theca",
      RNA_snn_res.0.2 == 3  ~ "Endothelium",
      RNA_snn_res.0.2 == 12 & umap2 > 0  ~ "Endothelium",
      RNA_snn_res.0.2 == 12 & umap2 < 0  ~ "Epithelium",
      RNA_snn_res.0.2 == 13 ~ "Erythroid",
      .default = "Unknown"
    )
  )

obj_integration@meta.data <- obj_integration@meta.data %>%
  mutate(
    final_cell_label = case_when(
      RNA_snn_res.0.2 %in% c(1, 5) & reogranize_cell_label == "Unknown" ~ "Granulosa B",
      RNA_snn_res.0.2 %in% c(11) & reogranize_cell_label == "Unknown" ~ "Lymphocytes",
      .default = reogranize_cell_label
    )
  )

write.csv(obj_integration@meta.data$final_cell_label, "final_cell_label.csv")

DimPlot(obj_integration, group.by = "final_cell_label", label = T)
DimPlot(obj_integration, group.by = "singleR_pred", label = T)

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

DotPlot(obj_integration, features = unlist(show_markers), group.by = "final_cell_label") +
  theme(
    axis.text.x.bottom = element_text(angle = 45, vjust = 1, hjust = 1)
  )

saveRDS(obj_integration, paste0("obj_after_anno_", today(), ".rds")) # "2025-02-20"
obj_integration <- readRDS("obj_after_anno_2025-02-20.rds")

# prepare normalized data with HVGs for RNA velocity analysis
normalized_data <- GetAssayData(obj_integration, slot = "data") %>% as.data.frame()
raw_data <- GetAssayData(obj_integration, slot = "counts") %>% as.data.frame()
hvgs <- VariableFeatures(obj_integration)
features <- obj_integration %>% rownames()

normalized_sub_data <- normalized_data %>% subset(rownames(.) %in% hvgs)

hvgs <- normalized_sub_data %>% rownames()

format = "parquet"
write_dataset(normalized_sub_data, path = ".", format = "parquet", basename_template = paste0("RNA_velocity_input_matrix_{i}", as.character(format)))
write_dataset(raw_data, path = ".", format = "parquet", basename_template = paste0("RNA_velocity_input_raw_matrix_{i}", as.character(format)))

write.csv(hvgs, "RNA_velocity_input_matrix_features.csv")
write.csv(features, "RNA_velocity_input_matrix_all_features.csv")


# get integration CCA and umap embedding
cca_embedding <- obj_integration@reductions$integrated.cca@cell.embeddings %>% as.data.frame()
umap_embedding <-  obj_integration@reductions$umap@cell.embeddings %>% as.data.frame()

write.csv(cca_embedding, "CCA_embedding_for_RNA_velocity.csv")
write.csv(umap_embedding, "UMAP_embedding_for_RNA_velocity.csv")
