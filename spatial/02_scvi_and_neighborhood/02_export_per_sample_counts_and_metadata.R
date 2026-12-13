# Purpose: Export per-sample count matrices and metadata for Python spatial analyses.

library(Seurat)
library(DropletUtils)
library(tidyverse)

xenium_ya_without_NA_label <- qs::qread("xenium_ya_with_30000_cells_per_cell_type_all_sample_without_NA_label_2026-10-23.qs", nthreads = 30)

if (any(is.null(names(xenium_ya_without_NA_label)))) {
  names(xenium_ya_without_NA_label) <- c("Aged_1", "Aged_2", "Aged_3", "Young_1", "Young_2", "Young_3")
}

# extract counts matrix and metadata for
# squidpy-based neighborhood analysis
date <- "2026-11-24"

imap(
  xenium_ya_without_NA_label,
  \(x, y) {
    counts <- GetAssayData(x, assay = "Xenium", layer = "counts")
    print(paste0("counts:", dim(counts)[1], ", ", dim(counts)[2]))
    write10xCounts(paste0(y, "_counts_", date), counts)
    meta <- x@meta.data
    print(paste0("meta:", dim(meta)[1], ", ", dim(meta)[2]))
    write.csv(meta, paste0(y, "_all_sample_with_30000_cells_per_cell_type_without_NA_labels_meta_", date, ".csv"), row.names = T)
  }
)
