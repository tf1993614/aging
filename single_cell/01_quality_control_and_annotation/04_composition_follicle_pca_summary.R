# Purpose: Cell composition follicle summaries
library(tidyverse)
library(Seurat)

obj_after_anno_only_y_o <- readRDS("/mnt/disk2/feng/Duan/preprocess_annotation/data/obj_after_anno_2025-02-20.rds")
obj_after_anno_only_y_o$group2 <- str_extract(obj_after_anno_only_y_o$group, "[^_]+")
obj_after_anno_only_y_o$group3 <- paste0(obj_after_anno_only_y_o$group2, obj_after_anno_only_y_o$final_cell_label)

obj_after_anno_only_y_o$group4 <- case_when(
  obj_after_anno_only_y_o$final_cell_label == "Luteal" ~ "Follicle",
  obj_after_anno_only_y_o$final_cell_label == "Oocytes" ~ "Follicle",
  obj_after_anno_only_y_o$final_cell_label == "Theca" ~ "Follicle",
  obj_after_anno_only_y_o$final_cell_label == "Granulosa A" ~ "Follicle",
  obj_after_anno_only_y_o$final_cell_label == "Granulosa B" ~ "Follicle",
  obj_after_anno_only_y_o$final_cell_label == "Granulosa C" ~ "Follicle",
  .default = "Non-follicle"
)

obj_after_anno_only_y_o@meta.data %>%
  group_by(group2) %>%
  count(group4) %>%
  mutate(
    ratio = n / sum(n)
  )

df <- obj_after_anno_only_y_o@meta.data %>%
  group_by(group) %>%
  count(final_cell_label) %>%
  mutate(total = sum(n), ratio = n / total) %>%
  group_by(final_cell_label) %>%
  group_split()


p1 <- df %>%
  bind_rows() %>%
  mutate(condition = str_extract(group, "[^_]+")) %>%
  ggplot(
    aes(condition, ratio * 100, fill = condition)
  ) +
  geom_boxplot() +
  geom_point() +
  facet_wrap(~final_cell_label, scales = "free_y") +
  theme_bw() +
  scale_fill_manual(values = c("Young" = "#DC0000FF", "Age" = "#3C5488FF"))



