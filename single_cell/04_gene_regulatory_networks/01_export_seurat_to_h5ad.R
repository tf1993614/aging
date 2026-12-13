# Purpose: Export annotated Seurat assay to h5Seurat, h5ad, and metadata

library(tidyverse)
library(Seurat)
library(edgeR)
library(SeuratDisk)

setwd("/mnt/disk2/feng/Duan/gene_regulatory_analysis/data")

# load data
obj_after_anno <- readRDS("/mnt/disk2/feng/Duan/preprocess_annotation/data/obj_after_anno_2025-02-20.rds")

# convert seurat V5 assay to V3 assay
obj_after_anno[["RNA"]] <- as(object = obj_after_anno[["RNA"]], Class = "Assay")

# convert seurat object to h5ad object for pyscenic pipeline
SaveH5Seurat(obj_after_anno, filename = "obj_after_anno.h5Seurat")
Convert("obj_after_anno.h5Seurat", dest = "h5ad")
# after converion, .X is the scaled data
# raw is the normalized data

batch <- obj_after_anno$group
write_lines(batch, "batch.txt")

features <- rownames(obj_after_anno)
write_lines(features, "features.txt")

sum
