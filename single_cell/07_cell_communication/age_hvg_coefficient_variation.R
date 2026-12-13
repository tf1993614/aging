# Purpose: Compare age-associated highly-variable-gene coefficients of variation

library(Seurat)
library(ggplot2)
library(tidyverse)

# load data
obj_after_anno_only_y_o <- readRDS("/mnt/disk2/feng/Duan/preprocess_annotation/data/obj_after_anno_2025-02-20.rds")
obj_after_anno_only_y_o$group2 <- str_extract(obj_after_anno_only_y_o$group, "[^_]+")


# find HVGs
obj_after_anno_only_y_o <- FindVariableFeatures(obj_after_anno_only_y_o)

# create a function to calcualte aging-assoicated transcription coefficient variation
# the base formula is from the publication
# https://pubmed.ncbi.nlm.nih.gov/32004457/
aging_cv <- function(obj, group.by, split.by, features = NULL, hvg_per_cell_type = FALSE, replicate = FALSE) {
  if (is.null(features)) {
    obj <- FindVariableFeatures(obj)
    features <- VariableFeatures(obj)
  } else {
    features <- features
  }
  sub_objs <- SplitObject(obj, split.by = split.by)
  # sub_objs = sub_objs[names(sub_objs) != "T cell"]
  imap_dfr(
    sub_objs,
    \(x, y) {
      print(y)
      if (hvg_per_cell_type) {
        x <- FindVariableFeatures(x)
        features <- VariableFeatures(x)
      }

      data <- AverageExpression(x, group.by = group.by, features = features)$RNA %>%
        as.data.frame() %>%
        rename_with(.fn = ~ str_replace(.x, "-", "_"))

      if (replicate) {
        data <- data %>%
          summarise(distance1 = mean(abs(Age_1 - Young_1)),
            distance2 = mean(abs(Age_2 - Young_2)),
            distance3 = mean(abs(Age_3 - Young_3))
          )
        tibble(
          cell_type = y,
          values = c(data[, "distance1", drop = TRUE], data[, "distance2", drop = TRUE], data[, "distance3", drop = TRUE]),
          avg = mean(values),
          std = sqrt(var(values) / length(values)),
          cv = std / avg
        )
      } else {
        data <- data %>% mutate(distance = abs(Age - Young))
        tibble(
          cell_type = y,
          avg = mean(data$distance),
          std = sqrt(var(data$distance) / length(data$distance)),
          cv = std / avg
        )
      }
    }
  )
}


cv_res <- aging_cv(obj = obj_after_anno_only_y_o, group.by = "group2", split.by = "final_cell_label")

# create a fucnction to do min-max normalization
min_max <- function(x, range = c(0, 1)) {
  min_value <- min(x)
  distance <- max(x) - min_value
  factor <- (range[2] - range[1]) / distance
  return(range[1] + (x - min_value) * factor)
}

colors <- c("#E64B3599", "#4DBBD599", "#00A08799", "#3C548899", "#F39B7F99", "#8491B499", "#91D1C299", "#DC000099", "#7E614899", "#B09C8599", "#A2005699", "#007B3D99", "#31B7BC99", "#EFD50099", "pink")
names(colors) <- unique(obj_after_anno_only_y_o$final_cell_label)

p1 <- cv_res %>%
  arrange(desc(cv)) %>%
  mutate(position = seq(nrow(.))) %>%
  mutate(new_cv = min_max(cv)) %>%
  ggplot(aes(position, cv, fill = cell_type)) +
  geom_text(aes(label = cell_type, y = 0, hjust = 1), family = "serif", color = "black") +
  geom_col(width = 0.9, alpha = 0.5) +
  geom_col(show.legend = FALSE) +
  ylim(0, 0.55) +
  coord_polar(theta = "y") +
  scale_fill_manual(values = colors) +
  theme_void()

ggsave(p1, filename = "aging-assoicated CV.pdf", dpi = 300, width = 2000, height = 2000, unit = "px")


# create a function to calculate the cell identity score
# the base formula is from
# https://pubmed.ncbi.nlm.nih.gov/37378670/
cell_identity_score <- function(obj, ident, split_by, group_by, p_value_cutoff = 0.05, foldchang_cutoff = 0.5) {
  Idents(obj) <- ident
  markers <- FindAllMarkers(object = obj, logfc.threshold = foldchang_cutoff, return.thresh = p_value_cutoff, only.pos = TRUE, densify = TRUE)
  markers_group <- markers %>% group_by(cluster)
  markers_per_group <- markers_group %>% group_split()
  names(markers_per_group) <- markers_group %>% group_keys() %>% unlist(use.names = F)

  objs <- SplitObject(obj, split.by = split_by)
  imap(
    objs,
    \(x, y) {
      top50_genes <- markers_per_group[[y]] %>% head(50) %>% pull(gene)
      sub_objs <- SplitObject(x, split.by = group_by)
      module_score <- map(
        sub_objs,
        ~ AddModuleScore(.x, features = list(top50_genes))
      )
      list_names <- map_chr(module_score, ~ unique(unlist(.x[[group_by]])))
      names(module_score) <- list_names
      return(module_score)
    }
  )
}

cell_identity_res <- cell_identity_score(obj_after_anno_only_y_o, ident = "final_cell_label", group_by = "group2", split_by = "final_cell_label", foldchang_cutoff = 1)

plot_data <- imap_dfr(
  cell_identity_res,
  \(x, z) {
    imap_dfr(
      x,
      ~ .x@meta.data %>%
        mutate(state = .y) %>%
        mutate(cell_type = z) %>%
        rename(value = Cluster1) %>%
        dplyr::select(cell_type, state, value)
    )
  }
)


plot_data %>%
  ggplot(aes(cell_type, value, fill = state)) +
  geom_violin() +
  geom_boxplot(color = "black", fill = "white", aes(group = state), width = 0.3, position = position_dodge(width = 0.9)) +
  facet_wrap(~cell_type, scales = "free_x") +
  theme_bw()
