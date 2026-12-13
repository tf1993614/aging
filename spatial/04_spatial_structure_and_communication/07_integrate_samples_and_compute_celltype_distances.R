# Purpose: Integrate samples and compute expression/coordinate distance summaries and hierarchy plots.

library(tidyverse)
library(Seurat)
library(ggtree)
library(aplot)

setwd("/mnt/disk2/feng/data/source_data")

xenium_annotation <- qs::qread("xenium_ya_with_30000_cells_per_cell_type_all_sample_without_NA_label_2026-10-23.qs", nthreads = 30)

colors <- c(
  "#E64B3599", "#4DBBD599", "#00A08799", "#3C548899", "#F39B7F99",
  "#8491B499", "#91D1C299", "#DC000099", "#7E614899", "#B09C8599",
  "#A2005699", "#007B3D99", "#31B7BC99", "#EFD50099", "pink", "lightgrey"
)
color_names <- "Stroma A,Endothelium,Stroma B,Theca,Granulosa A,Granulosa C,NK cell,Macrophage,T cell,Luteal,Granulosa B,Lymphocytes,B cell,Erythroid,Epithelium,Oocytes"
names(colors) <- str_split(color_names, ",")[[1]]


# create a function to calculate cell similarity
# with both considering gene similarity and coordinate
# similarity
combined_distance <- function(obj, group, weight = 0.5, consider_eigen_value = T, tidy = T) {
  metadata <- obj@meta.data
  combinations <- metadata %>%
    pull(!!sym(group)) %>%
    unique() %>%
    combn(2) %>%
    as.data.frame()
  num_of_combinations <- ncol(combinations)

  if (consider_eigen_value) {
    obj <- obj %>%
      SCTransform(assay = "Xenium") %>%
      RunPCA()

    pca <- obj@reductions$pca@cell.embeddings %>%
      as.data.frame() %>%
      dplyr::select(1:15) %>%
      mutate(!!sym(group) := metadata[[group]])

    expression_distance <- map_dfr(
      seq(num_of_combinations),
      \(x) {
        cell_type_pair <- combinations[, x]
        sub_data <- pca %>% filter(!!sym(group) %in% cell_type_pair)
        group_data <- sub_data %>%
          group_by(!!sym(group)) %>%
          group_split()
        from <- group_data[[1]] %>%
          pull(!!sym(group)) %>%
          unique()
        to <- group_data[[2]] %>%
          pull(!!sym(group)) %>%
          unique()
        x <- group_data[[1]] %>% dplyr::select(where(is.numeric))
        y <- group_data[[2]] %>% dplyr::select(where(is.numeric))
        distance <- proxy::dist(x, y, method = "euclidean")
        min_closed_distance <- mean(apply(distance, 1, min))
        data.frame(
          from = c(from, to),
          to = c(to, from),
          dist = c(min_closed_distance, min_closed_distance)
        )
      }
    )
  }

  coordinate_distance <- map_dfr(
    seq(num_of_combinations),
    \(x) {
      cell_type_pair <- combinations[, x]
      sub_data <- metadata %>% filter(!!sym(group) %in% cell_type_pair)
      group_data <- sub_data %>%
        group_by(!!sym(group)) %>%
        group_split()
      from <- group_data[[1]] %>%
        pull(!!sym(group)) %>%
        unique()
      to <- group_data[[2]] %>%
        pull(!!sym(group)) %>%
        unique()
      x <- group_data[[1]] %>% dplyr::select(coord_x, coord_y)
      y <- group_data[[2]] %>% dplyr::select(coord_x, coord_y)
      distance <- proxy::dist(x, y, method = "euclidean")
      min_closed_distance <- mean(apply(distance, 1, min))
      data.frame(
        from = c(from, to),
        to = c(to, from),
        dist = c(min_closed_distance, min_closed_distance)
      )
    }
  )

  if (consider_eigen_value) {
    final_distance <- map_dfr(
      seq(nrow(coordinate_distance)),
      \(x) {
        coordinate_distance_value <- coordinate_distance[x, "dist"]
        expression_distance_value <- expression_distance[x, "dist"]
        data.frame(
          from = coordinate_distance[x, "from"],
          to = coordinate_distance[x, "to"],
          dist = sqrt(expression_distance_value^2 + weight * (coordinate_distance_value^2))
        )
      }
    )
  } else {
    final_distance <- coordinate_distance
  }

  if (tidy) {
    final_distance %>%
      pivot_wider(id_cols = from, names_from = to, values_from = dist) %>%
      column_to_rownames("from") %>%
      mutate(across(everything(), ~ if_else(is.na(.x), 0, .x))) %>%
      dplyr::select(any_of(rownames(.)))
  }

  return(final_distance)
}

distance <- imap(xenium_annotation, ~ combined_distance(.x, group = "final_cell_label", weight = 0.5))
qs::qsave(distance, "distance_with_0.5_weight.qs")
distance <- qs::qread("distance_with_0.5_weight.qs", nthreads = 30)


distance2 <- imap(
  distance,
  ~ .x %>%
    pivot_wider(id_cols = from, names_from = to, values_from = dist) %>%
    column_to_rownames("from") %>%
    mutate(across(everything(), ~ if_else(is.na(.x), 0, .x))) %>%
    dplyr::select(any_of(rownames(.)))
)

cluster_res <- map(
  distance2,
  ~ hclust(as.dist(.x))
)

denogram_bubble_plot <- function(denogram_data) {
  tree <- ape::as.phylo(denogram_data)

  p_tree <- ggtree(tree, layout = "rectangular") +
    geom_tiplab(
      align  = TRUE,
      size   = 3.2,
      offset = 0.02
    ) +
    hexpand(0.05) +
    theme_tree()

  bubble_data <- data.frame(
    label = tree$tip.label,
    CellType = tree$tip.label,
    size = 3
  )

  bubble_data$CellType <- factor(bubble_data$CellType, level = tree$tip.label)

  p_combined <- ggtree(tree, branch.length = "none", color = "white") %<+% bubble_data +
    geom_tippoint(aes(color = CellType, size = size), alpha = 1) +
    geom_tiplab(hjust = -0.5, color = "black", size = 4) +
    scale_color_manual(values = colors) +
    scale_size_identity() +
    theme(legend.position = "none") +
    theme_tree() +
    theme(
      line = element_line(color = "black", size = 0.8),
      plot.margin = margin(10, 10, 10, 10),
      legend.position = "none",
      panel.background = element_rect(fill = "black", color = NA),
      plot.background = element_rect(fill = "black", color = NA),
      plot.margin = margin(0, 10, 0, 0),
    )
  return(p_combined)
}

imap(
  cluster_res,
  ~ ggsave(filename = paste0(.y, "_hierarchy_plot.pdf"), plot = denogram_bubble_plot(.x), width = 1.5, height = 3)
)