# Purpose: sample QC SoupX doublet detection and CCA integration

library(tidyverse)
library(Seurat)
library(SoupX)
library(scDblFinder)

setwd("/home/tangfeng/gene_module/Duan")


# create a function for automatic thresholding and filtering based on MAD
mad_filter <- function(seurat_obj, metric, nmads) {
  meta <- seurat_obj@meta.data[[metric]]
  outlier <- ((meta < median(meta) - nmads * mad(meta)) | (meta > median(meta) + nmads * mad(meta)))
  return(outlier)
}

# load data
counts_matrix_loc <- list.files(path = "/data/beifen/feng/script/", pattern = "matrix.mtx.gz", full.names = T, recursive = T)
counts_matrix_loc <- counts_matrix_loc[str_detect(counts_matrix_loc, "filtered_feature_bc_matrix")]
counts_matrix_loc <- str_remove(counts_matrix_loc, "/matrix.mtx.gz")

counts_matrix_names <- str_extract(counts_matrix_loc, "run_count[^/]+")

# create Seurat object
obj_list <- map(counts_matrix_loc,  ~ Read10X(.x))
obj_list <- map2(obj_list, counts_matrix_names, ~ CreateSeuratObject(counts = .x, project = .y))

# calculate QC metrics for each Seurat object
obj_list <- map(
  obj_list,
  function(x) {
    x@meta.data["percent.mt"] <- PercentageFeatureSet(x, pattern = "mt-")
    x@meta.data["log_count_RNA"] <- log1p(x[["nCount_RNA", drop = T]])
    x@meta.data["log_feature_RNA"] <- log1p(x[["nFeature_RNA", drop = T]])
    x@meta.data["outlier"] <- mad_filter(x, "log_count_RNA", 5) | mad_filter(x, "log_feature_RNA", 5) | mad_filter(x, "percent.mt", 3) | x@meta.data[["percent.mt"]] > 8
    return(x)
  }
)

# plot QC metrics
map(
  obj_list,
  ~ VlnPlot(.x, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
)

# remove low-quality outlier cells
obj_subset_list <- map(obj_list, ~ subset(.x, outlier == FALSE))

# compare the number of cells before/after filtering
qc_cells <- map2_dfr(
  obj_list,
  obj_subset_list,
  function(x, y) {
    before <- x %>% ncol()
    after <- y %>% ncol()
    data.frame(sample = x@project.name, before = before, after = after)
  }
)


# do tradiational pipeline
# inlucding normalization, HVG detection
# scale, PCA and KNN clustering
obj_subset_list <- map(
  obj_subset_list,
  ~ .x %>%
    NormalizeData() %>%
    FindVariableFeatures() %>%
    ScaleData() %>%
    RunPCA() %>%
    FindNeighbors() %>%
    FindClusters()
)


# load raw counts matrix without filtering
# produced by 10x cellranger
raw_counts_matrix_loc <- list.files(path = "/data/beifen/feng/script/", pattern = "raw_feature_bc_matrix.h5", full.names = T, recursive = T)
raw_counts_matrix_loc <- raw_counts_matrix_loc[str_detect(raw_counts_matrix_loc, "outs")]

obj_raw_list <- map(raw_counts_matrix_loc, ~ Read10X_h5(.x))


# remove ambient RNA contamination
# using SoupX
soupx_obj <- map2(
  obj_raw_list,
  obj_subset_list,
  function(x, y) {
    sc <- SoupChannel(
      as(x, "sparseMatrix"),
      as(GetAssayData(y, layer = "counts"), "sparseMatrix"),
      calcSoupProfile = FALSE
    )
    soup_prof <- data.frame(row.names = rownames(y), est = rowSums(y) / sum(GetAssayData(y, layer = "counts")), counts = rowSums(y))
    sc <- setSoupProfile(sc, soup_prof)
    sc <- setClusters(sc, y@meta.data[["seurat_clusters"]])
    return(sc)
  }
)

soupx_res <- map(
  soupx_obj,
  ~ autoEstCont(.x, doPlot = FALSE) %>% adjustCounts(roundToInt = TRUE)
)
saveRDS(soupx_res, "soupx_res_20241205.rds")

# filtering low-quality features based on the soupx-corrected matrix
soupx_res_subset <- map(soupx_res, ~ .x[rowSums(.x > 0) >= 20, ])
saveRDS(soupx_res_subset, "soupx_res_subset_20241205.rds")

qc_features <- map2_dfr(
  soupx_res,
  soupx_res_subset,
  function(x, y) {
    before <- nrow(x)
    after <- nrow(y)
    data.frame(before = before, after = after)
  }
)

qc_features$sample <- qc_cells$sample
qc_features <- qc_features[c("sample", "before", "after")]

# soupx_res_subset = readRDS("soupx_res_subset.rds")

# use soupx-corrected matrix as
# the input for scDblFinder to remove
# doublets
scdblfinder_res <- map(
  soupx_res_subset,
  ~ scDblFinder(
    sce = SingleCellExperiment(list(counts = as(.x, "sparseMatrix")))
  )
)

saveRDS(scdblfinder_res, "scdblfinder_res_20241205.rds")

# add soupx-correct matrix
# and scDbFinder result into
# obj_subset_list
obj_clean <- map2(
  obj_subset_list,
  soupx_res_subset,
  function(x, y) {
    obj <- CreateAssayObject(counts = y)
    obj <- CreateSeuratObject(obj)
    return(obj)
  }
)

obj_clean <- map2(
  obj_clean,
  scdblfinder_res,
  function(x, y) {
    df1 <- x@meta.data %>% rownames_to_column("V1")
    df2 <- as.data.frame(y@colData[, 1:2]) %>% rownames_to_column("V1")
    df1 <- df1 %>% left_join(df2, by = "V1") %>% column_to_rownames("V1")
    x@meta.data <- df1
    return(x)
  }
)

saveRDS(obj_clean, "obj_clean_20241205.rds")

# obj_clean = readRDS("obj_clean_20241203.rds")

# redo the standard scRNAseq pipeline
# on obj_clean
obj_clean <- map(
  obj_clean,
  ~ .x %>%
    NormalizeData() %>%
    FindVariableFeatures() %>%
    ScaleData() %>%
    RunPCA() %>%
    FindNeighbors() %>%
    FindClusters() %>%
    RunUMAP(dims = 1:30)
)

obj_names <- map_chr(obj_subset_list, ~ .x@project.name)
obj_clean2 <- imap(
  obj_clean,
  function(x, idx) {
    x@project.name <- obj_names[idx]
    return(x)
  }
)

# UMAP showing the doublet distribution on each sample
# before data integration
map(
  obj_clean2,
  function(x) {
    p1 <- DimPlot(x, reduction = "umap", label = T) + ggtitle(x@project.name)
    p2 <- DimPlot(x, reduction = "umap", group.by = "scDblFinder.class")
    p3 <- p1 + p2

    ggsave(plot = p3, filename = paste0(x@project.name, ".png"), width = 4000, height = 2000, units = "px")
  }
)

# Since some clusters were gathered only based on
# doubelts, this indicates current doublet treshold
# is reasonable. So we remove doublets
obj_clean_without_doublet <- map(obj_clean2, ~ .x %>% subset(scDblFinder.class == "singlet"))
qc_cells$filter_doublet <- map_int(obj_clean_without_doublet, ~ ncol(.x))
qc_cells$ratio <- qc_cells$filter_doublet / qc_cells$before


# merge all objs to form
# a big object
obj_final <- merge(obj_clean_without_doublet[[1]],
  c(obj_clean_without_doublet[[2]],
    obj_clean_without_doublet[[3]],
    obj_clean_without_doublet[[4]],
    obj_clean_without_doublet[[5]],
    obj_clean_without_doublet[[6]]
  ),
  add.cell.ids = str_remove(obj_names, "run_count_"),
  merge.data = TRUE
)

obj_final[["group"]] <- rownames(obj_final@meta.data) %>% str_extract("^[^_]+_[^_]+")

# redo clustering
obj_final <- obj_final %>%
  NormalizeData() %>%
  FindVariableFeatures() %>%
  ScaleData() %>%
  RunPCA() %>%
  FindNeighbors() %>%
  FindClusters() %>%
  RunUMAP(dims = 1:30)

# check sample distribution
# on UMAP before data integration
DimPlot(obj_final, group.by = "group")
DimPlot(obj_final, group.by = "group", split.by = "group")
ggsave(filename = "before_integration.png", width = 8000, height = 4000, units = "px")
DimPlot(obj_final, label = T)

# QC violin plot before data integration
obj_final[["percent.mt"]] <- PercentageFeatureSet(obj_final, pattern = "mt-")
VlnPlot(obj_final, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

# split layers for Seurat V5 integration
obj_final[["RNA"]] <- split(obj_final[["RNA"]], f = obj_final$group)

# redo standard pipeline required for
# CCA integration
obj_final <- obj_final %>%
  NormalizeData() %>%
  FindVariableFeatures() %>%
  ScaleData() %>%
  RunPCA()  %>%
  FindNeighbors(dims = 1:30, reduction = "pca") %>%
  FindClusters()

# do CCA integration
obj_integration <- IntegrateLayers(object = obj_final,
  method = CCAIntegration,
  orig.reduction = "pca",
  new.reduction = "integrated.cca",
  verbose = FALSE)

saveRDS(obj_final, "obj_final_integration.rds")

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

# show cluster distribution before data integration
DimPlot(obj_integration, group.by = "group", split.by = "group")
ggsave(filename = "after_integration.png", width = 8000, height = 4000, units = "px")
DimPlot(obj_integration, label = T)

# show the QC results after filtering
obj_integration[["percent.mt"]] <- PercentageFeatureSet(obj_integration, pattern = "mt-")
fig <- VlnPlot(obj_integration, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, group.by = "group")
ggsave("test.png", fig, width = 6000, height = 3000, units = "px")
