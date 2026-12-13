# Purpose: Load Xenium sections, run RCTD annotation, and add oocyte labels.

options(future.globals.maxSize = 4 * 1024^3)
setwd("/mnt/disk2/feng/data/source_data")

library(Seurat)
library(ggplot2)
library(tidyverse)
library(qs)
library(spacexr)

# find the path to xenium files
xenium_file_path <- list.dirs(path = "/mnt/disk2/feng/data/", recursive = F, full.name = T)
xenium_file_path <- xenium_file_path[str_detect(xenium_file_path, ".*output.*")]
names(xenium_file_path) <- case_when(
  str_detect(xenium_file_path, "LAO") ~ "Aged",
  str_detect(xenium_file_path, "QING") ~ "Young"
)

# load xenium files
xenium_objs <- map(
  xenium_file_path,
  ~ LoadXenium(data.dir = .x, fov = "fov", segmentations = "cell")
)

# filter cells with 0 counts
xenium_objs <- map(
  xenium_objs,
  ~ subset(.x, nCount_Xenium > 0)
)

names(xenium_objs) = names(xenium_file_path)

# since on Xenium slide has three biological repeats from the same condition
# we split them into individual object

# For Aged sample
aged_plot_1 <- ImageDimPlot(xenium_objs[[1]], axes = T) +
  geom_vline(xintercept = c(400, 2000), color = "red") +
  geom_hline(yintercept = c(1050, 3000), color = "red")

aged_plot_2 <- ImageDimPlot(xenium_objs[[1]], axes = T) +
  geom_vline(xintercept = c(2750, 5000), color = "red") +
  geom_hline(yintercept = c(500, 3600), color = "red")

aged_plot_3 <- ImageDimPlot(xenium_objs[[1]], axes = T) +
  geom_vline(xintercept = c(5800, 7850), color = "red") +
  geom_hline(yintercept = c(1400, 3600), color = "red")


# For young sample
young_plot_1 <- ImageDimPlot(xenium_objs[[2]], axes = T) +
  geom_vline(xintercept = c(800, 2900), color = "red") +
  geom_hline(yintercept = c(0, 2600), color = "red")

young_plot_2 <- ImageDimPlot(xenium_objs[[2]], axes = T) +
  geom_vline(xintercept = c(500, 2350), color = "red") +
  geom_hline(yintercept = c(5650, 8000), color = "red")

young_plot_3 <- ImageDimPlot(xenium_objs[[2]], axes = T) +
  geom_vline(xintercept = c(3500, 5300), color = "red") +
  geom_hline(yintercept = c(5700, 8100), color = "red")

young_coord <- GetTissueCoordinates(xenium_objs[["Young"]])
aged_coord <- GetTissueCoordinates(xenium_objs[["Aged"]])

# insert coordinates into meta
xenium_objs <- imap(
  xenium_objs,
  \(x, y) {
    if (y == "Aged") {
      meta <- x@meta.data
      meta <- meta %>%
        rownames_to_column("id") %>%
        left_join(
          aged_coord %>% rename(c(coord_x = x, coord_y = y)),
          by = join_by(id == cell)
        ) %>%
        column_to_rownames("id")
      x@meta.data <- meta
      x
    } else {
      meta <- x@meta.data
      meta <- meta %>%
        rownames_to_column("id") %>%
        left_join(
          young_coord %>% rename(c(coord_x = x, coord_y = y)),
          by = join_by(id == cell)
        ) %>%
        column_to_rownames("id")
      x@meta.data <- meta
      x
    }
  }
)

qs::qsave(xenium_objs, "xenium_objs_2026-10-20.qs", nthreads = 30)
xenium_objs <- qs::qread("xenium_objs_2026-10-20.qs", nthreads = 30)

# split three biological repeats from the same conditon into
# individual object
xenium_ya <- imap(
  xenium_objs,
  \(seurat_obj, sample_name) {
    if (sample_name == "Aged") {
      map2(
        .x = list(c(400, 2000), c(2750, 5000), c(5800, 7850)),
        .y = list(c(1050, 3000), c(500, 3600), c(1400, 3600)),
        \(x_range, y_range) {
          subset(
            seurat_obj,
            coord_x > y_range[1] & coord_x < y_range[2] &
              coord_y > x_range[1] & coord_y < x_range[2]
          )
        }
      )
    } else if (sample_name == "Young") {
      map2(
        .x = list(c(800, 2900), c(500, 2350), c(3500, 5300)),
        .y = list(c(0, 2600), c(5650, 8000), c(5700, 8100)),
        \(x_range, y_range) {
          subset(
            seurat_obj,
            coord_x > y_range[1] & coord_x < y_range[2] &
              coord_y > x_range[1] & coord_y < x_range[2]
          )
        }
      )
    }
  }
)

qs::qsave(xenium_ya, "xenium_ya_2026-10-20.qs", nthreads = 30)

xenium_ya <- qs::qread("xenium_ya_2026-10-20.qs", nthreads = 30)
conditions <- names(xenium_ya)
xenium_ya <- c(xenium_ya[[1]], xenium_ya[[2]])
names(xenium_ya) <- c(str_c(conditions[1], "_", seq(3)), str_c(conditions[2], "_", seq(3)))
map(xenium_ya, ~ ImageDimPlot(.x))

# map labels from single cell atlas to these
# spatial data
single_cell_reference <- readRDS("/mnt/disk2/feng/data/reference/obj_after_anno_2025-02-20.rds")

prepare_spacexr_input <- function(object, type) {
  if (type == "reference") {
    counts <- GetAssayData(object, assay = "RNA", layer = "counts")
    cell_types <- object@meta.data %>% pull(final_cell_label)
    names(cell_types) <- rownames(object@meta.data)
    cell_types <- as.factor(cell_types)
    nUMI <- object@meta.data %>% pull(nCount_RNA)
    names(nUMI) <- rownames(object@meta.data)
    reference <- Reference(counts, cell_types, n_max_cells = 30000)
  } else if (type == "query") {
    coords <- GetTissueCoordinates(object = object) %>% column_to_rownames("cell")
    counts <- GetAssayData(object, assay = "Xenium", layer = "counts")
    nUMI <- colSums(counts)
    puck <- SpatialRNA(coords, counts, nUMI)
  }
}

reference_spacexr_input <- prepare_spacexr_input(single_cell_reference, type = "reference")

query_spacexr_input_list <- map(
  xenium_ya,
  ~ prepare_spacexr_input(.x, type = "query")
)

# run RCTD
myRCRD_list <- map(
  query_spacexr_input_list,
  ~ create.RCTD(.x, reference_spacexr_input, max_cores = 50) %>%
    run.RCTD(),
  .progress = T
)

qs::qsave(myRCRD_list, "myRCRD_with_30000_cells_per_cell_type_all_sample_list.qs", nthreads = 30)

# insert cell type into meta
xenium_ya <- map(
  names(myRCRD_list),
  \(x) {
    meta <- xenium_ya[[x]]@meta.data %>% rownames_to_column("id")
    cell_type <- myRCRD_list[[x]]@results$results_df %>% rownames_to_column("id")
    meta <- meta %>%
      left_join(cell_type, by = "id") %>%
      column_to_rownames("id")
    xenium_ya[[x]]@meta.data <- meta
    xenium_ya[[x]]
  }
)

names(xenium_ya) <- c("Aged_1", "Aged_2", "Aged_3", "Young_1", "Young_2", "Young_3")
qs::qsave(xenium_ya, "xenium_ya_with_30000_cells_per_cell_type_all_samples_2026-10-20.qs", nthreads = 30)


# set colors same as that used in the scRNAseq atlas
colors <- c(
  "#E64B3599", "#4DBBD599", "#00A08799", "#3C548899", "#F39B7F99",
  "#8491B499", "#91D1C299", "#DC000099", "#7E614899", "#B09C8599",
  "#A2005699", "#007B3D99", "#31B7BC99", "#EFD50099", "pink", "lightgrey"
)
color_names <- "Stroma A,Endothelium,Stroma B,Theca,Granulosa A,Granulosa C,NK cell,Macrophage,T cell,Luteal,Granulosa B,Lymphocytes,B cell,Erythroid,Epithelium,Oocytes"
names(colors) <- str_split(color_names, ",")[[1]]


# run SCTtransformation
xenium_ya <- map(xenium_ya, ~ SCTransform(.x, assay = "Xenium"))

xenium_ya <- imap(
  xenium_ya,
  \(x, y) {
    meta <- x@meta.data
    meta <- meta %>%
      mutate(
        sample = y,
        condition = str_extract(sample, "[^_]+")
      )
    x@meta.data <- meta
    x
  }
)

# manually annotate oocytes
xenium_ya <- imap(
  xenium_ya,
  \(x, y) {
    data <- FetchData(x, vars = c("Zp3", "Bmp15", "Gdf9")) %>%
      mutate(
        oocyte = case_when(
          Gdf9 > 0 | Bmp15 > 0 | Zp3 > 0 ~ TRUE,
          .default = FALSE
        )
      ) %>%
      rownames_to_column("id")

    meta <- x@meta.data
    meta <- meta %>% rownames_to_column("id")

    meta <- meta %>%
      left_join(data, by = "id") %>%
      column_to_rownames("id")
    x@meta.data <- meta
    x
  }
)

xenium_ya <- imap(
  xenium_ya,
  \(x, y) {
    meta <- x@meta.data
    meta <- meta %>%
      mutate(
        final_cell_label = case_when(
          oocyte == TRUE ~ "Oocytes",
          oocyte == FALSE ~ first_type,
          .default = "Unknown"
        )
      )
    x@meta.data <- meta
    x
  }
)

xenium_ya_without_NA_label <- imap(
  xenium_ya,
  \(x, y) {
    meta <- x@meta.data
    all_cells <- rownames(meta)
    selection <- meta$final_cell_label %>% is.na()
    selection <- selection == FALSE
    meta$selection <- selection
    x@meta.data <- meta
    subset(x, selection == TRUE)
  }
)

qs::qsave(xenium_ya_without_NA_label, "xenium_ya_with_30000_cells_per_cell_type_all_sample_without_NA_label_2026-10-20.qs", nthreads = 30)

