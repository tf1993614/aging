# Purpose: Plot young and aged spatial neighborhood enrichment heatmaps

library(pheatmap)
library(tidyverse)

setwd("/mnt/disk2/feng/Duan/neighborhood_analysis/")

young_spatial_neighborhood <- read.csv("Young_spatial_sample_enrichment_neighborhood.csv") %>% dplyr::select(-X)
rownames(young_spatial_neighborhood) <- colnames(young_spatial_neighborhood)

age_spatial_neighborhood <- read.csv("Age_spatial_sample_enrichment_neighborhood.csv") %>% dplyr::select(-X)
rownames(age_spatial_neighborhood) <- colnames(age_spatial_neighborhood)

colors <- colorRampPalette(rev(c("#780000", "#C1121F", "#FDF0D5", "#003049", "#669BBC")))(30)

pdf("young_spatial_neighborhood_enrichment.pdf", width = 15, height = 10)
pheatmap(young_spatial_neighborhood, display_numbers = T, color = colors, number_color = "white", scale = "none", border_color = "white", number_format = "%.0f")
dev.off()

pdf("age_spatial_neighborhood_enrichment.pdf", width = 15, height = 10)
pheatmap(age_spatial_neighborhood, display_numbers = T, color = colors, number_color = "white", scale = "none", border_color = "white", number_format = "%.0f")
dev.off()
