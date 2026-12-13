# Purpose: Plot sampled follicle candidate ROIs with transcript and boundary overlays.

library(arrow)
library(tidyverse)
library(sf)
library(Seurat)
library(ggrepel)
library(ggsci)
library(patchwork)
library(ggrastr)

setwd("/mnt/disk2/feng/data/second_submission/roi")

set.seed(20261112)
x_dir <- c(
  "aged" = "/mnt/disk2/feng/data/output-XETG00149__0040901__LAO__20241030__080249",
  "young" = "/mnt/disk2/feng/data/output-XETG00149__0040901__QING__20241030__080249"
)

cand <- read.csv("/home/fengtang/Duan_revise/cell_stem_cell/plan_glm/02_analysis/A2_oocyte_audit/candidates.csv")

roi <- cand %>%
  group_by(sample, stage_guess) %>%
  slice_sample(n = 15) %>%
  ungroup()

neg <- cand %>% filter(!cell_id %in% roi$cell_id)

roi <- bind_rows(roi, head(neg, 20))
roi$roi_id <- sprintf("ROI%04d", sample(nrow(roi)))
key <- roi %>% dplyr::select(roi_id, cell_id, sample, stage_guess)
write.csv(key, "/mnt/disk2/feng/data/second_submission/key.csv", row.names = F)

UM_PER_PX <- 0.2125
WIN <- 45

mk_roi_png <- function(i) {
  d <- x_dir[roi$sample[i]]

  cx <- if_else(is.na(roi$cluster_id[i]), roi$x_centroid[i], roi$x_cluster[i])
  cy <- if_else(is.na(roi$cluster_id[i]), roi$y_centroid[i], roi$y_cluster[i])

  tx <- open_dataset(file.path(d, "transcripts.parquet")) %>%
    filter(
      qv >= 20,
      feature_name %in% c("Zp3", "Gdf9", "Bmp15"),
      between(x_location, cx - WIN, cx + WIN),
      between(y_location, cy - WIN, cy + WIN)
    ) %>%
    dplyr::select(feature_name, x_location, y_location) %>%
    collect()

  cb <- read_parquet(file.path(d, "cell_boundaries.parquet")) %>%
    filter(
      vertex_x > cx - WIN - 10, vertex_x < cx + WIN + 10,
      vertex_y > cy - WIN - 10, vertex_y < cy + WIN + 10
    )

  nb <- read_parquet(file.path(d, "nucleus_boundaries.parquet")) %>%
    filter(
      vertex_x > cx - WIN - 10, vertex_x < cx + WIN + 10,
      vertex_y > cy - WIN - 10, vertex_y < cy + WIN + 10
    )

  p <- ggplot() +
    geom_polygon(
      data = cb,
      aes(vertex_x, vertex_y, group = cell_id),
      fill = NA,
      color = "grey55",
      linewidth = 0.2
    ) +
    geom_polygon(
      data = nb,
      aes(vertex_x, vertex_y, group = cell_id),
      fill = NA,
      color = "grey55",
      linewidth = 0.2
    ) +
    geom_point(
      data = tx,
      aes(x_location, y_location, colour = feature_name),
      size = 0.6
    ) +
    coord_equal(xlim = c(cx - WIN, cx + WIN), ylim = c(cy - WIN, cy + WIN)) +
    labs(colour = NULL) +
    theme_void(base_size = 9)

  ggsave(paste0(roi$roi_id[i], ".png"), p, width = 4, height = 4, dpi = 200)
}

map(
  seq_len(nrow(roi)),
  \(x) {
    try(
      mk_roi_png(x),
      silent = F
    )
    if (x %% 20 == 0) {
      cat(x, "/", nrow(roi), "\n")
    }
  }
)
