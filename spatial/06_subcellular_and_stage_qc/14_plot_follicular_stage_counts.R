# Purpose: Plot follicular-stage counts from the prepared stage-by-section table.
library(tidyverse)

data <- read.csv("~/Duan_revise/cell_stem_cell/plan_glm/A2F_stats/T2_stage_by_section.csv")

data$group <- str_extract(data$section, "[^_]+")

data <- data %>%
  dplyr::select(group, stage, n) %>%
  mutate(
    stage = case_when(
      stage == "初级" ~ "Primary",
      stage == "次级" ~ "Secondary",
      stage == "原始" ~ "Primordial",
      .default = "Antral"
    )
  )

data2 <- data.frame(
  group = c("Aged", "Young"),
  stage = c("Antral", "Primordial"),
  n = c(0.01, 0.01)
)

data3 <- bind_rows(data, data2)
data3$stage <- factor(data3$stage, levels = c("Primordial", "Primary", "Secondary", "Antral"))

p <- data3 %>%
  ggplot(aes(stage, n, fill = group)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_bw() +
  scale_fill_manual(values = c("Aged" = "#C44E52", "Young" = "#2E5C8A")) +
  theme(
    axis.title.x.bottom = element_blank()
  )

ggsave(filename = "/mnt/disk2/feng/data/second_submission/follicular_stage_stats.pdf", p, width = 10, height = 5)
