# Purpose: Cow ovary preprocessing integration annotation and fertility grouping

.libPaths(c("/home/tangfeng/R/x86_64-pc-linux-gnu-library/4.3", .libPaths()))
library(tidyverse)
library(Seurat)
library(data.table)
library(qs)
library(CellChat)
library(ComplexHeatmap)
library(scDblFinder)
library(clustree)
library(ellmer)

setwd("/mnt/disk2/feng/Duan/external_validation/data/cow")

# load matrix and create Seurat object
dirs <- list.dirs(".")[3:8]
file_names <- basename(dirs)

objs <- map(dirs, Read10X)
objs <- map(objs, CreateSeuratObject)
names(objs) <- file_names

# create a function for automatic thresholding and filtering based on MAD
mad_filter <- function(seurat_obj, metric, nmads) {
  meta <- seurat_obj@meta.data[[metric]]
  outlier <- ((meta < median(meta) - nmads * mad(meta)) | (meta > median(meta) + nmads * mad(meta)))
  return(outlier)
}

# calculate QC metrics for each Seurat object
objs <- map(
  objs,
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
  objs,
  ~ VlnPlot(.x, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
)


# remove low-quality outlier cells
objs_subset <- map(objs, ~ subset(.x, outlier == FALSE))

# compare the number of cells before/after filtering
qc_cells <- map2_dfr(
  objs,
  objs_subset,
  function(x, y) {
    before <- x %>% ncol()
    after <- y %>% ncol()
    data.frame(sample = x@project.name, before = before, after = after)
  }
)

# do tradiational pipeline
# inlucding normalization, HVG detection
# scale, PCA and KNN clustering
objs_subset <- map(
  objs_subset,
  ~ .x %>%
    NormalizeData() %>%
    FindVariableFeatures() %>%
    ScaleData() %>%
    RunPCA() %>%
    FindNeighbors() %>%
    FindClusters() %>%
    RunUMAP(dims = 1:30)
)

# use raw counts as
# the input for scDblFinder to remove
# doublets
scdblfinder_res <- map(
  objs_subset,
  ~ scDblFinder(
    sce = SingleCellExperiment(list(counts = as(GetAssayData(.x, layer = "counts"), "sparseMatrix")))
  )
)

qs::qsave(scdblfinder_res, "scdblfinder_res.qs", nthreads = 20)

# add doublet info into Seurat object
objs_subset_with_doublet_info <- map(
  names(objs_subset),
  \(x) {
    seurat <- objs_subset[[x]]
    sce <- scdblfinder_res[[x]]

    meta1 <- seurat@meta.data %>% as.data.frame() %>% rownames_to_column("gene")
    meta2 <- sce@colData %>% as.data.frame() %>%  rownames_to_column("gene")
    meta1 <- meta1 %>% left_join(meta2, by = "gene") %>% column_to_rownames("gene")
    seurat@meta.data <- meta1
    return(seurat)
  }
)

names(objs_subset_with_doublet_info) <- names(objs_subset)

qs::qsave(objs_subset_with_doublet_info, "objs_subset_with_doublet_info.qs", nthreads = 20)


# UMAP showing the doublet distribution on each sample
# before data integration
imap(
  objs_subset_with_doublet_info,
  function(x, y) {
    p1 <- DimPlot(x, reduction = "umap", label = T) + ggtitle(y)
    p2 <- DimPlot(x, reduction = "umap", group.by = "scDblFinder.class")
    p3 <- p1 + p2
  }
)


# Since some clusters were gathered only based on
# doubelts, this indicates current doublet treshold
# is reasonable. So we remove doublets
objs_clean_without_doublet <- map(objs_subset_with_doublet_info, ~ .x %>% subset(scDblFinder.class == "singlet"))
qc_cells$filter_doublet <- map_int(objs_clean_without_doublet, ~ ncol(.x))
qc_cells$ratio <- qc_cells$filter_doublet / qc_cells$before


# merge all objs to form
# a big object
obj_final <- merge(objs_clean_without_doublet[[1]],
  c(objs_clean_without_doublet[[2]],
    objs_clean_without_doublet[[3]],
    objs_clean_without_doublet[[4]],
    objs_clean_without_doublet[[5]],
    objs_clean_without_doublet[[6]]
  ),
  add.cell.ids = names(objs_clean_without_doublet),
  merge.data = TRUE
)

obj_final[["group"]] <- rownames(obj_final@meta.data) %>% str_extract("([^_]+_[^_]+_[^_]+_[^_]+)_.*", group = 1)

qs::qsave(obj_final, "obj_final.qs", nthreads = 20)
obj_final <- qs::qread("obj_final.qs", nthreads = 20)

obj_final[["RNA"]] <- JoinLayers(obj_final[["RNA"]])
pattern <- "^(OC_LCP_\\d+(?:_\\d+)?)_.*$"
obj_final$group2 <- colnames(obj_final) %>% str_extract(pattern, group = 1)

# redo standard pipeline
obj_final <- obj_final %>%
  NormalizeData() %>%
  FindVariableFeatures() %>%
  ScaleData() %>%
  RunPCA() %>%
  FindNeighbors() %>%
  RunUMAP(dims = 1:30)


DimPlot(obj_final, group.by = "group2")

# since the distribution of cells from different group still shows shifting between
# each other, it requires integration to control potential batch effect
obj_final[["RNA"]] <- split(obj_final[["RNA"]], f = obj_final$group2)

# redo standard pipeline
obj_final <- obj_final %>%
  NormalizeData() %>%
  FindVariableFeatures() %>%
  ScaleData() %>%
  RunPCA()

# do integration
obj_integration <- IntegrateLayers(object = obj_final,
  method = CCAIntegration,
  orig.reduction = "pca",
  new.reduction = "integrated.cca",
  verbose = FALSE)

qs::qsave(obj_integration, "obj_integration.qs", nthreads = 20)
obj_integration <- qs::qread("obj_integration.qs", nthreads = 20)

# merge layers
obj_integration[["RNA"]] <- JoinLayers(obj_integration[["RNA"]])

# re calculate neighbor graph and umap embedding
obj_integration <- FindNeighbors(obj_integration, reduction = "integrated.cca", dims = 1:30)
obj_integration <- RunUMAP(obj_integration, reduction = "integrated.cca", dims = 1:30)


# clustering at multiple resolutions
for (i in seq(0, 1, length.out = 11)) {
  obj_integration <- FindClusters(obj_integration, resolution = i, cluster.name = paste0("cluster_", i))
}


# use clustree to determine the appropriate clustering resolution
clustree(
  obj_integration@meta.data,
  prefix = "cluster_"
)

# check sample distribution after integration
DimPlot(obj_integration, group.by = "cluster_0.7")
DimPlot(obj_integration, group.by = "group2")

# find markers for each cluster
Idents(obj_integration) <- obj_integration$cluster_0.7
markers <- FindAllMarkers(obj_integration)
qs::qsave(markers, "markers.qs")
markers <- qs::qread("markers.qs")

sub_markers <- markers %>%
  subset(avg_log2FC >= 0.25) %>%
  group_by(cluster) %>%
  arrange(p_val_adj, .by_group = T) %>%
  slice_head(n = 20)

input <- sub_markers %>%
  group_by(cluster) %>%
  group_split() %>%
  map(
    ~ .x %>% pull(gene) %>% str_flatten(collapse = ", ")
  )

input <- purrr::reduce(input, function(x, y) paste0(x, "\n", y))

# use LLM for brief cell type annotation
prompt <- "You are an seasonsed biologist with expertise on cell type annotation. Identify the cell types of bovine ovarian cells using the following markers. Idenify one cell type for each row. Only provide the cell type name"
api_key <- Sys.getenv("DEEPSEEK_API_KEY")
llm <- chat_deepseek(api_key = api_key, system_prompt = prompt)
llm$chat(input)

response <- "
Based on the marker gene expression patterns, here are the cell type identifications for each row:

1. **Fibroblasts** - High expression of collagen genes (COL1A1, COL1A2, COL3A1, etc.) and extracellular matrix components
2. **Theca Cells** - Steroidogenic markers (CYP11A1, HSD3B1, FDXR, FDX1) and ovarian-specific markers
3. **Granulosa Cells** - Ribosomal proteins and cell cycle/proliferation markers
4. **Oocytes** - Oocyte-specific markers and mitochondrial genes
5. **Leydig-like Cells** - Steroidogenic enzymes (GSTA1, INSL3) with ribosomal proteins
6. **Schwann Cells** - Neural crest markers (SOX10, ERBB3, MPZ) and peripheral nerve markers
7. **Lymphatic Endothelial Cells** - Lymphatic markers (PROX1, CCL21, FLT4) and endothelial markers
8. **Pericytes** - Smooth muscle markers (ACTA2, MYH11, RGS5) and contractile proteins
9. **Granulosa Cells** - Ribosomal proteins and mitochondrial components
10. **Dividing Cells** - Cell cycle and mitosis markers (MKI67, TOP2A, PTTG1)
11. **Macrophages** - Immune markers (AIF1, FCER1G, TYROBP) and antigen presentation
12. **Stromal Cells** - Extracellular matrix components and growth factors
13. **Endothelial Cells** - Vascular markers (CLDN5, KDR, EMCN) and transport proteins
14. **Epithelial Cells** - Cell adhesion molecules (CDH2, UCHL1) and structural proteins
15. **Macrophages** - Complement components (C1QA, C1QB, C1QC) and phagocytic markers
16. **T Cells** - T cell markers (CD3E, CD3D, CD52) and immune regulators
17. **Neutrophils** - Inflammatory markers (S100A8, S100A9, CSF3R) and granule proteins
18. **Endothelial Cells** - Vascular markers and antigen presentation molecules
19. **Endothelial Cells** - Tight junction proteins and vascular markers
20. **Endothelial Cells** - Vascular development markers and adhesion molecules
21. **Endothelial Cells** - von Willebrand factor and vascular markers
22. **T Cells** - T cell activation markers and chemokines
23. **Dividing Cells** - Mitotic machinery and chromosome segregation proteins
24. **Pericytes** - Smooth muscle markers and vascular regulation proteins
"


obj_integration$deepseek_annotation <- case_when(
  obj_integration$cluster_0.7 == 0 ~ "Fibroblastss",
  obj_integration$cluster_0.7 == 1 ~ "Theca Cells",
  obj_integration$cluster_0.7 == 10 ~ "Granulosa Cells",
  obj_integration$cluster_0.7 == 11 ~ "Oocytes",
  obj_integration$cluster_0.7 == 12 ~ "Leydig-like Cells",
  obj_integration$cluster_0.7 == 13 ~ "Schwann Cells",
  obj_integration$cluster_0.7 == 14 ~ "Lymphatic Endothelial Cells",
  obj_integration$cluster_0.7 == 15 ~ "Pericytes",
  obj_integration$cluster_0.7 == 16 ~ "Granulosa Cells",
  obj_integration$cluster_0.7 == 17 ~ "Dividing Cells",
  obj_integration$cluster_0.7 == 18 ~ "Macrophages",
  obj_integration$cluster_0.7 == 19 ~ "Stromal Cells",
  obj_integration$cluster_0.7 == 2 ~ "Endothelial Cells",
  obj_integration$cluster_0.7 == 20 ~ "Epithelial Cells",
  obj_integration$cluster_0.7 == 21 ~ "Macrophages",
  obj_integration$cluster_0.7 == 22 ~ "T Cells",
  obj_integration$cluster_0.7 == 23 ~ "Neutrophils",
  obj_integration$cluster_0.7 == 3 ~ "Endothelial Cells",
  obj_integration$cluster_0.7 == 4 ~ "Endothelial Cells",
  obj_integration$cluster_0.7 == 5 ~ "Endothelial Cells",
  obj_integration$cluster_0.7 == 6 ~ "Endothelial Cells",
  obj_integration$cluster_0.7 == 7 ~ "T Cells",
  obj_integration$cluster_0.7 == 8 ~ "Dividing Cells",
  obj_integration$cluster_0.7 == 9 ~ "Pericytes",
)


# check standard cell type markers expression in
# each cluster under resolution 0.4
oocyte_markers <- c("Gdf9", "Bmp15", "Zp3") %>% str_to_upper()
endothelial_markers <- c("Pecam1", "Vwf", "Rnase1", "Cd34") %>% str_to_upper()
stromal_markers <- c("Col1a1", "Notch3") %>% str_to_upper()
theca_markers <- c("Srd5a1", "Star", "Cyp17a1", "Actg2", "Col1a2", "Lox") %>% str_to_upper()
granulosa_markers <- c("Cyp19a1", "Inha", "Amh") %>% str_to_upper()
epithelial_markers <- c("Upk1b", "Gpm6a") %>% str_to_upper()
luteal_markers <- c("Ptgfr", "Lhcgr", "Inhbb", "Cyr6a1", "Prlr", "Pthlh", "Tfgbr2") %>% str_to_upper()
t_markers <- c("Cd3d", "Gnly") %>% str_to_upper()
b_markers <- c("Cd79a", "Ms4a1") %>% str_to_upper()
macrophage_markers <- c("Cd14", "Cd163", "C1qa") %>% str_to_upper()
nk_markers <- c("Klrd1", "Cd68", "Nkg7", "Fcgr3a") %>% str_to_upper()
erythroid <- c("Hba-a1", "Alas2", "Hbb-bs") %>% str_to_upper()
pericytes <- c("ACTA2", "MYH11")

all_markers <- c(oocyte_markers, endothelial_markers, stromal_markers, theca_markers,
  granulosa_markers, epithelial_markers, luteal_markers, t_markers,
  b_markers, macrophage_markers, nk_markers, erythroid, pericytes)


obj_integration$marker_annotation <- case_when(
  obj_integration$cluster_0.7 %in% c(0, 8, 9, 13, 15, 19) ~ "Stromal cells",
  obj_integration$cluster_0.7 == 1 ~ "Luteal cells",
  obj_integration$cluster_0.7 %in% c(2, 3, 4, 5, 6, 11, 17) ~ "Endothelial Cells",
  obj_integration$cluster_0.7 %in% c(10, 12, 16, 20) ~ "Granulosa cells",
  obj_integration$cluster_0.7 %in% c(6, 14) ~ "Epithelial cells",
  obj_integration$cluster_0.7 %in% c(18, 21) ~ "Macrophages",
  obj_integration$cluster_0.7 %in% c(7, 22) ~ "T cells",
  obj_integration$cluster_0.7 == c(23) ~ "Nk cells",
  .default = "unknown"
)

p1 <- DimPlot(obj_integration, group.by = "marker_annotation", label = T) +
  theme(legend.position = "none")

p2 <- DimPlot(obj_integration, group.by = "deepseek_annotation", label = T) +
  theme(legend.position = "none")

p3 <- DimPlot(obj_integration, group.by = "cluster_0.7", label = T) +
  theme(legend.position = "none")

patchwork::wrap_plots(p1, p2, p3)

FeaturePlot(obj_integration, features = oocyte_markers)


# combine llm-based annotation and standard marker
obj_integration$final_annotation <- case_when(
  obj_integration$cluster_0.7 %in% c(9, 15) ~ "Pericytes",
  obj_integration$cluster_0.7 %in% c(10, 17) ~ "Proliferating cells",
  obj_integration$cluster_0.7 %in% c(18, 21) ~ "Macrophages",
  obj_integration$cluster_0.7 %in% c(7, 22) ~ "T cells",
  obj_integration$cluster_0.7 %in% c(14) ~ "Lymphatic Endothelial Cells",
  obj_integration$cluster_0.7 %in% c(2, 3, 4, 5, 6, 11) ~ "Endothelial Cells",
  obj_integration$cluster_0.7 %in% c(12, 20) ~ "Granulosa Cells",
  obj_integration$cluster_0.7 %in% c(16) ~ "Smooth Muscle Cells",
  obj_integration$cluster_0.7 %in% c(0, 8, 13, 19) ~ "Stromal/Theca Cells",
  obj_integration$cluster_0.7 %in% c(1) ~ "Luteal cells",
  obj_integration$cluster_0.7 %in% c(23) ~ "NK cells",
  .default = "unknown"
)


colors <- scPalette(11)
names(colors) <- c("Proliferating cells", "Endothelial Cells", "Lymphatic Endothelial Cells",
  "Smooth Muscle Cells",  "Stromal/Theca Cells", "Pericytes",
  "T cells", "Macrophages",  "Luteal cells",
  "Granulosa Cells", "NK cells")
colors <- colors[map_int(unique(obj_integration$final_annotation), ~ which(.x == names(colors)))]
p1 <- DimPlot(obj_integration, group.by = "final_annotation", label = F) +
  scale_color_manual(values = colors) +
  theme_void() +
  theme(title = element_blank(),
    panel.border = element_rect(color = "black", fill = NA))

p1 <- ggrastr::rasterise(p1, "Point", dpi = 600)

ggsave(plot = p1, filename = "umap showing cell type distribution in cow data.pdf",
  width = 3000, height = 2000, units = "px")

obj_integration$group3 <- case_when(
  obj_integration$group2 %in% c("OC_LCP_2_1", "OC_LCP_2_2", "OC_LCP_3") ~ "low fertility",
  .default = "high fertility"
)

p2 <- DimPlot(obj_integration, group.by = "group3") +
  scale_color_manual(values = c("low fertility" = "#DC0000FF", "high fertility" = "#3C5488FF")) +
  theme_void() +
  theme(legend.position = "none",
    title = element_blank(),
    panel.border = element_rect(color = "black", fill = NA))

p2 <- ggrastr::rasterise(p2, "Point", dpi = 600)

ggsave(plot = p2, filename = "umap showing cell state disrtibution in cow data.pdf",
  width = 3000, height = 2000, units = "px")

obj_integration$final_annotation <- factor(
  obj_integration$final_annotation,
  levels = c(
    "Endothelial Cells", "Proliferating cells", "Stromal/Theca Cells", "Smooth Muscle Cells",
    "Luteal cells", "Granulosa Cells", "Lymphatic Endothelial Cells", "T cells",
    "Macrophages", "NK cells", "Pericytes"
  )
)

p3 <- DotPlot(obj_integration,
  features = all_markers[!all_markers %in% c("ZP3", "BMP15", "GDF9")],
  group.by = "final_annotation") +
  theme(axis.text.x.bottom = element_text(angle = 45, hjust = 1, vjust = 1),
    panel.border = element_rect(color = "black", fill = NA),
    axis.line = element_blank(),
    axis.title = element_blank())

ggsave(plot = p3, filename = "dotplot showing cell marker expression in cow data.pdf",
  width = 4000, height = 3000, units = "px")

# get Cyp17a1 and Lhcgr expression
target_data <- GetAssayData(obj_integration, layer = "data") %>%
  as.data.frame() %>%
  subset(rownames(.) %in% c("CYP17A1", "LHCGR")) %>%
  t()

target_data <- target_data %>% as.data.frame() %>% rownames_to_column("cell")

new_meta <- obj_integration@meta.data %>%
  rownames_to_column("cell") %>%
  left_join(target_data, by = "cell") %>%
  column_to_rownames("cell")

obj_integration@meta.data <- new_meta

obj_integration$final_annotation2 <- case_when(
  (obj_integration$CYP17A1 == 0 & obj_integration$LHCGR > 0)  ~ "Luteal",
  (obj_integration$CYP17A1 > 0 & obj_integration$LHCGR == 0) ~ "Stroma",
  (obj_integration$CYP17A1 > 0 & obj_integration$LHCGR > 0)  ~ "Luteal",
  .default = obj_integration$final_annotation
)

qs::qsave(obj_integration, "obj_integration_2025_11_27.qs", nthreads = 20)