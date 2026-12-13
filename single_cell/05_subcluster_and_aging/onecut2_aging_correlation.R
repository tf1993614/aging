# Purpose: Onecut2 aging-gene correlations and binned luteal expression plots

library(tidyverse)
library(Seurat)

obj_per_cell_type <- readRDS("/mnt/disk2/feng/Duan/preprocess_annotation/data/obj_per_cell_type2025-02-23.rds")

luteal_obj <- obj_per_cell_type[["Luteal"]]
luteal_obj$group2 <- str_extract(luteal_obj$group, "[^_]+")
luteal_obj <- subset(luteal_obj, group2 %in% c("Young", "Age"))

# load aging effector
de_aging_down <- readRDS("/mnt/disk2/feng/Duan/aging_score/de_aging_genes_down.rds")

genesets <- map(
  c("Onecut2", de_aging_down[["Luteal"]]),
  ~.x
)

# calculate module score
for (i in genesets) {
  message(paste0("processing with ", i))
  luteal_obj <- AddModuleScore(luteal_obj, features = list(i), name = i)
}

luteal_obj$group2 <- str_extract(luteal_obj$group, "[^_]+")

df <- luteal_obj@meta.data %>% dplyr::select(group2, ends_with("1")) %>% dplyr::select(-umap1, -RNA_snn_res.0.1, -RNA_snn_res.1)
df_young <- df %>% subset(group2 == "Young")
df_age <- df %>% subset(group2 == "Age")

counts <- GetAssayData(luteal_obj, assay = "RNA", layer = "data") %>%
  as.data.frame()

pearson <- map_dfr(
  genesets[genesets != "Onecut2"],
  \(gene) {
    counts_young <- counts %>% dplyr::select(starts_with("Young"))
    counts_age <- counts %>% dplyr::select(starts_with("Age"))

    young_onecut2 <- counts_young %>% subset(rownames(.) == "Onecut2") %>% unlist() 
    young_other_gene <- counts_young %>% subset(rownames(.) == gene) %>% unlist() 
    young_cor <- cor.test(young_onecut2, young_other_gene, alternative = "greater")

    age_onecut2 <- counts_age %>% subset(rownames(.) == "Onecut2") %>% unlist() 
    age_other_gene <- counts_age %>% subset(rownames(.) == gene) %>% unlist() 
    age_cor <- cor.test(age_onecut2, age_other_gene, alternative = "greater")

    data.frame(gene = gene, young_cor = young_cor$estimate, young_pvalue = young_cor$p.value,
      age_cor = age_cor$estimate, age_pvalue = age_cor$p.value)
  }
)

pearson_sub <- pearson %>%
  subset(age_pvalue < 0.05 & age_cor > 0)

# get expression data of genes Onecut2, Esr1 and Igf1
data <- FetchData(luteal_obj, vars = c("Onecut2", "Esr1", "Igf1", "group2"))

# create a function to binarize expression data per condition
# to compensate for unequal number of cells
# and then calculate the fold change between conditions
interval_fc <- function(data, n, condition) {

  unique_condition <- unique(data[[condition]])

  print(str_glue("{unique_condition[[1]]} vs {unique_condition[[2]]}"))

  sub_data <- map(
    unique_condition,
    ~ filter(data, !!sym(condition) == .x)
  )

  fc_res <- map(
    sub_data,
    \(x) {
      new_data <- x[, colnames(x) !=  condition]
      cols <- colnames(new_data)
      map(
        cols,
        \(y) {
          final_data <- new_data[, y, drop = F]
          final_data$interval <- cut_interval(final_data[, y, drop = T], n = n)
          final_data %>%
            group_by(interval) %>%
            summarise(avg = mean(!!sym(y))) %>%
            ungroup() %>%
            mutate(gene = y)
        }
      )
    }
  )

  unique_genes <- unique(colnames(data)[colnames(data) != condition])

  output <- map_dfr(
    seq(length(unique_genes)),
    \(x) {
      comp1 <- fc_res[[1]][[x]]
      comp2 <- fc_res[[2]][[x]]

      print(str_glue("{unique(comp1$gene)}: {length(comp1$avg)} - {length(comp2$avg)}"))

      res <- data.frame(
        fc = comp2$avg - comp1$avg,
        gene = unique(comp1$gene)
      )
    }
  )
}


binary_fc <- interval_fc(data, n = 18, condition = "group2") %>%
  group_by(gene) %>%
  mutate(helper = seq(18)) %>%
  ungroup() %>%
  pivot_wider(names_from = gene, values_from = fc)


cor_res1 <- cor.test(binary_fc$Onecut2, binary_fc$Esr1) %>%
  broom::tidy()

cor_res2 <- cor.test(binary_fc$Esr1, binary_fc$Igf1) %>%
  broom::tidy()

cor_res3 <- cor.test(binary_fc$Onecut2, binary_fc$Igf1) %>%
  broom::tidy()

residual_res1 <- lm(binary_fc$Esr1 ~ binary_fc$Onecut2) %>% predict()
residual_res2 <- lm(binary_fc$Igf1 ~ binary_fc$Esr1) %>% predict()
residual_res3 <- lm(binary_fc$Igf1 ~ binary_fc$Onecut2) %>% predict()

binary_fc$residual_res1 <- residual_res1
binary_fc$residual_res2 <- residual_res2
binary_fc$residual_res3 <- residual_res3

colors <- list(
  point_fill = "#2E5C8A",      
  point_color = "#FFFFFF",     
  line_color = "#C44E52",      
  ci_fill = "#E8D5D5",          
  residual_color = "#6B7280",   
  text_color = "#374151"        
)

p1 <- binary_fc %>%
  ggplot(aes(Onecut2, Esr1)) +
  geom_segment(aes(x = Onecut2, y = Esr1, xend = Onecut2, yend = residual_res1), color = if_else(binary_fc$residual_res1 > 0,  "#1F77B4", "#FF7F0E"), linewidth = 0.6, alpha = 0.6) +
  geom_smooth(method = lm, fill = colors$ci_fill) +
  geom_smooth(method = "lm", formula = y ~ x,
    color = colors$line_color, linetype = "dashed",
    se = FALSE, linewidth = 1) +
  geom_point(size = 2.5, fill = colors$point_fill,
    color = "black", shape = 21, stroke = 0.5) +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "#E5E7EB", linewidth = 0.3),
  ) +
  labs(x = "Fold change of Onecut2", y = "Fold change of Esr1") +
  annotate(
    "text",
    x = 0,
    y = -0.75,
    label = str_glue("r = {signif(cor_res1$estimate, 2)}"),
    color = colors$text_color,
    fontface = "bold"
  ) +
  annotate(
    "text",
    x = 0,
    y = -0.85,
    label = str_glue("p = {signif(cor_res1$p.value, 2)}"),
    color = colors$text_color,
    fontface = "bold"
  )

p2 <- binary_fc %>%
  ggplot(aes(Esr1, Igf1)) +
  geom_segment(aes(x = Esr1, y = Igf1, xend = Esr1, yend = residual_res2), color = if_else(binary_fc$residual_res2 > 0,  "#1F77B4", "#FF7F0E"), linewidth = 0.6, alpha = 0.6) +
  geom_smooth(method = lm, fill = colors$ci_fill) +
  geom_smooth(method = "lm",
    formula = y ~ x,
    color = colors$line_color,
    linetype = "dashed",
    se = FALSE,
    linewidth = 1) +
  geom_point(size = 2.5,
    fill = colors$point_fill,
    color = "black",
    shape = 21, stroke = 0.5) +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "#E5E7EB", linewidth = 0.3),
  ) +
  labs(x = "Fold change of Esr1", y = "Fold change of Igf1") +
  annotate(
    "text",
    x = 0,
    y = -0.75,
    label = str_glue("r = {signif(cor_res2$estimate, 2)}"),
    color = colors$text_color,
    fontface = "bold"
  ) +
  annotate(
    "text",
    x = 0,
    y = -0.85,
    label = str_glue("p = {signif(cor_res2$p.value, 2)}"),
    color = colors$text_color,
    fontface = "bold"
  )

p3 <- binary_fc %>%
  ggplot(aes(Onecut2, Igf1)) +
  geom_segment(aes(x = Onecut2, y = Igf1, xend = Onecut2, yend = residual_res3), color = if_else(binary_fc$residual_res3 > 0,  "#1F77B4", "#FF7F0E"), linewidth = 0.6, alpha = 0.6) +
  geom_smooth(method = lm, fill = colors$ci_fill) +
  geom_smooth(method = "lm",
    formula = y ~ x,
    color = colors$line_color,
    linetype = "dashed",
    se = FALSE,
    linewidth = 1) +
  geom_point(size = 2.5,
    fill = colors$point_fill,
    color = "black",
    shape = 21, stroke = 0.5) +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "#E5E7EB", linewidth = 0.3),
  ) +
  labs(x = "Fold change of Onecut2", y = "Fold change of Igf1") +
  annotate(
    "text",
    x = 0,
    y = -0.75,
    label = str_glue("r = {signif(cor_res3$estimate, 2)}"),
    color = colors$text_color,
    fontface = "bold"
  ) +
  annotate(
    "text",
    x = 0,
    y = -0.85,
    label = str_glue("p = {signif(cor_res3$p.value, 2)}"),
    color = colors$text_color,
    fontface = "bold"
  )

imap(
  list(
    "onecut2 vs esr1" = p1,
    "esr1 vs igf1" = p2,
    "onecut2 vs igf1" = p3
  ),
  \(picture, name){
    ggsave(plot = picture, filename = str_glue("{name} pearson correlation based on binary fold change.pdf"),
      width = 2000, height = 1000, units = "px")
  }
)
