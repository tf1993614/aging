# Purpose: Run the original Luteal Onecut2/Igf1 summaries and Wilcoxon test.

setwd("/mnt/disk2/feng/data/source_data")

library(tidyverse)
library(Seurat)

xenium_annotation <- qs::qread("xenium_ya_with_30000_cells_per_cell_type_all_sample_without_NA_label_2026-10-23.qs", nthreads = 30)

onecut2_igf1_exp <- imap_dfr(
  xenium_annotation,
  \(x, y) {
    FetchData(x, c("Onecut2", "Igf1", "final_cell_label")) %>% mutate(sample = y)
  }
)

onecut2_igf1_exp <- onecut2_igf1_exp %>%
  mutate(condition = str_extract(sample, "[^_]+"))


onecut2_data <- onecut2_igf1_exp %>%
  subset(final_cell_label == "Luteal") %>%
  group_by(sample) %>%
  summarise(
    exp = mean(Onecut2)
  ) %>%
  mutate(condition = str_extract(sample, "[^_]+"))


igf1_total <- onecut2_igf1_exp %>%
  group_by(sample) %>%
  summarise(
    exp = mean(Igf1)
  ) %>%
  mutate(condition = str_extract(sample, "[^_]+"))


igf1_luteal <- onecut2_igf1_exp %>%
  subset(final_cell_label == "Luteal") %>%
  group_by(sample) %>%
  summarise(
    exp = mean(Igf1)
  ) %>%
  mutate(condition = str_extract(sample, "[^_]+"))

p1 = igf1_luteal %>%
  ggplot(aes(condition, exp, fill = condition)) +
  geom_boxplot()

p2 = igf1_total %>%
  ggplot(aes(condition, exp, fill = condition)) +
  geom_boxplot()

p3 = onecut2_data %>% 
  ggplot(aes(condition, exp, fill = condition)) +
  geom_boxplot()


wilcox.test(igf1_luteal$exp[1:3], igf1_luteal$exp[4:6], alternative = "two.sided")
wilcox.test(igf1_total$exp[1:3], igf1_total$exp[4:6], alternative = "two.sided")
wilcox.test(onecut2_data$exp[1:3], onecut2_data$exp[4:6], alternative = "two.sided")
