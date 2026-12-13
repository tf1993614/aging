# Purpose: Run the original Igf1r scTenifoldKnk in-silico knockout.

library(scTenifoldKnk)
library(tidyverse)

data <- read.csv("/home/fengtang/DuanX/ovary/age_granulosa_A_counts.csv")
data <- data %>% column_to_rownames("X")

res <- scTenifoldKnk(countMatrix = data, gKO = "Igf1r")

saveRDS(res, "scTenifoldKnk.rds")
