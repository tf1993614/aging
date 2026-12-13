# Purpose: Visualize CellCharter niches, differential expression, and expression correlations.

options(future.globals.maxSize = 4 * 1024^3)
setwd("/mnt/disk2/feng/data/source_data")

library(Seurat)
library(ggplot2) # 4.0.0
library(tidyverse)
library(qs)
library(RColorBrewer)
library(ggrepel)

xenium_annotation <- qs::qread("xenium_ya_with_30000_cells_per_cell_type_all_sample_without_NA_label.qs", nthreads = 30)

cellcharter_niche <- read.csv("cellcharter_cell_niche.csv")

xenium_annotation <- map2(
  xenium_annotation,
  c(rep("Aged", 3), rep("Young", 3)),
  \(x, y) {
    meta <- x@meta.data %>%
      rownames_to_column("id") %>%
      mutate(sample = paste0(y, "_", sample)) %>%
      left_join(cellcharter_niche %>% dplyr::select(X, cluster_cellcharter, sample), join_by(id == X, sample == sample)) %>%
      column_to_rownames("id")
    x@meta.data <- meta
    x
  }
)

# visualize the cellcharter niche
colors <- brewer.pal(5, "Set1")
names(colors) <- c("4", "2", "1", "3", "0")

ImageDimPlot(xenium_annotation[[1]], group.by = "cluster_cellcharter", cols = colors)
ImageDimPlot(xenium_annotation[[4]], group.by = "cluster_cellcharter", cols = colors)

# visualize the cell type frequency per niche per condition
xenium_merge <- map(
  xenium_annotation,
  \(x) {
    x@images <- list()
    x
  }
)

xenium_merge <- merge(xenium_merge[[1]], c(
  xenium_merge[[2]], xenium_merge[[3]],
  xenium_merge[[4]], xenium_merge[[5]],
  xenium_merge[[6]]
),
add.cell.ids = c("Aged_1", "Aged_2", "Aged_3", "Young_1", "Young_2", "Young_3")
)

celltype_frequency_per_niche <- xenium_merge@meta.data %>%
  mutate(condition = str_extract(sample, "[^_]+")) %>%
  group_by(condition, cluster_cellcharter, final_cell_label) %>%
  tally() %>%
  group_by(condition, cluster_cellcharter) %>%
  summarise(prop = n / sum(n), final_cell_label = final_cell_label)

colors <- c(
  "#E64B3599", "#4DBBD599", "#00A08799", "#3C548899", "#F39B7F99",
  "#8491B499", "#91D1C299", "#DC000099", "#7E614899", "#B09C8599",
  "#A2005699", "#007B3D99", "#31B7BC99", "#EFD50099", "pink", "lightgrey"
)
color_names <- "Stroma A,Endothelium,Stroma B,Theca,Granulosa A,Granulosa C,NK cell,Macrophage,T cell,Luteal,Granulosa B,Lymphocytes,B cell,Erythroid,Epithelium,Oocytes"
names(colors) <- str_split(color_names, ",")[[1]]

celltype_frequency_per_niche %>%
  ggplot(aes(x = factor(1), prop, fill = final_cell_label)) +
  geom_bar(stat = "identity", width = 1) +
  coord_radial(
    theta = "y", expand = F,
    direction = 1
  ) +
  facet_grid(condition ~ cluster_cellcharter) +
  theme_bw() +
  theme(
    axis.text.y = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks = element_blank(),
    axis.title = element_blank()
  ) +
  scale_fill_manual(values = colors)

# show Onecut2 or Bhmt expression per niche
DotPlot(xenium_merge, features = c("Onecut2", "Bhmt"), group.by = "cluster_cellcharter")

# show Cyp19a1/Igf1r expression density in granulosa A cell per condition
cyp19a1_igf1r_granulosa_a <- FetchData(xenium_merge, c("Cyp19a1", "Igf1r", "final_cell_label")) %>%
  subset(final_cell_label == "Granulosa A") %>%
  mutate(
    condition = str_extract(rownames(.), "[^_]+")
  )

ggplot(
  cyp19a1_igf1r_granulosa_a,
  aes(x = Cyp19a1, fill = condition)
) +
  geom_density(position = "fill", alpha = 0.8, adjust = 2)

ggplot(
  cyp19a1_igf1r_granulosa_a,
  aes(x = Igf1r, fill = condition)
) +
  geom_density(position = "fill", alpha = 0.8, adjust = 2.1)


# show Onecut2/Esr1/Igf1 expression density in luteal per condition
ont2_esr1_igf1_luteal <- FetchData(xenium_merge, c("Onecut2", "Esr1", "Igf1", "final_cell_label")) %>%
  subset(final_cell_label == "Luteal") %>%
  mutate(
    condition = str_extract(rownames(.), "[^_]+")
  )

ggplot(
  ont2_esr1_igf1_luteal,
  aes(x = Onecut2, fill = condition)
) +
  geom_density(position = "fill", alpha = 0.8, adjust = 3)

ggplot(
  ont2_esr1_igf1_luteal,
  aes(x = Esr1, fill = condition)
) +
  geom_density(position = "fill", alpha = 0.8, adjust = 3)

ggplot(
  ont2_esr1_igf1_luteal,
  aes(x = Igf1, fill = condition)
) +
  geom_density(position = "fill", alpha = 0.8, adjust = 2.2)

# do DE analysis between aged and young cells classified into niche1
niche1 <- xenium_merge %>%
  subset(cluster_cellcharter == 1) # current niche1 is equivalent to old niche2

niche1@meta.data$condition <- str_extract(rownames(niche1@meta.data), "[^_]+")

niche1 <- PrepSCTFindMarkers(niche1)

niche1_de_marker <- FindMarkers(
  niche1,
  ident.1 = "Young",
  ident.2 = "Aged",
  group.by = "condition",
  assay = "SCT",
  recorrect_umi = FALSE,
  # min.pct = 0,
  logfc.threshold = 0
)

niche1_de_marker %>%
  rownames_to_column("gene") %>%
  subset(gene %in% c("Igf1", "Onecut2", "Esr1"))

# volcano plot to show the interested DE genes
niche1_de_marker %>%
  rownames_to_column("gene") %>%
  mutate(
    DE = case_when(
      p_val_adj < 0.05 & avg_log2FC > 0.5 ~ "Up",
      p_val_adj < 0.05 & avg_log2FC < -0.5 ~ "Down",
      .default = "No difference"
    ),
    highlight = if_else(gene %in% c("Igf1", "Onecut2", "Esr1"), gene, NA),
    p_val_adj = if_else(p_val_adj == 0, 2.2e-308, p_val_adj)
  ) %>%
  ggplot(aes(avg_log2FC, -log10(p_val_adj), color = DE)) +
  geom_point() +
  geom_vline(xintercept = c(-0.5, 0.5), col = "black", lty = 2) +
  geom_label_repel(aes(label = highlight), min.segment.length = 0) +
  # coord_cartesian(ylim = c(NA, 350)) +
  theme_bw()

# correlation analysis between Cyp19a1, Esr1, Onecut2, Igf1
xenium_merge[["Xenium"]] <- JoinLayers(xenium_merge[["Xenium"]])
xenium_merge <- NormalizeData(xenium_merge, assay = "Xenium")


expr_data <- FetchData(xenium_merge, c("Esr1", "Onecut2", "Igf1", "final_cell_label"), assay = "Xenium", layer = "counts") %>%
  subset(final_cell_label == "Luteal") %>%
  mutate(condition = str_extract(rownames(.), "[^_]+")) %>%
  dplyr::select(-final_cell_label)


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
      new_data <- x[, colnames(x) != condition]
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

binary_fc <- interval_fc(expr_data, n = 18, condition = "condition") %>%
  group_by(gene) %>%
  mutate(helper = seq(18)) %>%
  ungroup() %>%
  pivot_wider(names_from = gene, values_from = fc)


residual_res1 <- lm(binary_fc$Esr1 ~ binary_fc$Onecut2) %>% predict()
residual_res2 <- lm(binary_fc$Igf1 ~ binary_fc$Esr1) %>% predict()
residual_res3 <- lm(binary_fc$Igf1 ~ binary_fc$Onecut2) %>% predict()

cor_res1 <- cor.test(binary_fc$Onecut2, binary_fc$Esr1) %>% broom::tidy()
cor_res2 <- cor.test(binary_fc$Esr1, binary_fc$Igf1) %>% broom::tidy()
cor_res3 <- cor.test(binary_fc$Onecut2, binary_fc$Igf1) %>% broom::tidy()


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
  geom_segment(aes(x = Onecut2, y = Esr1, xend = Onecut2, yend = residual_res1), color = if_else(binary_fc$residual_res1 > 0, "#1F77B4", "#FF7F0E"), linewidth = 0.6, alpha = 0.6) +
  geom_smooth(method = lm, fill = colors$ci_fill) +
  geom_smooth(
    method = "lm", formula = y ~ x,
    color = colors$line_color, linetype = "dashed",
    se = FALSE, linewidth = 1
  ) +
  geom_point(
    size = 2.5, fill = colors$point_fill,
    color = "black", shape = 21, stroke = 0.5
  ) +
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
  geom_segment(aes(x = Esr1, y = Igf1, xend = Esr1, yend = residual_res2), color = if_else(binary_fc$residual_res2 > 0, "#1F77B4", "#FF7F0E"), linewidth = 0.6, alpha = 0.6) +
  geom_smooth(method = lm, fill = colors$ci_fill) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    color = colors$line_color,
    linetype = "dashed",
    se = FALSE,
    linewidth = 1
  ) +
  geom_point(
    size = 2.5,
    fill = colors$point_fill,
    color = "black",
    shape = 21, stroke = 0.5
  ) +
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
  geom_segment(aes(x = Onecut2, y = Igf1, xend = Onecut2, yend = residual_res3), color = if_else(binary_fc$residual_res3 > 0, "#1F77B4", "#FF7F0E"), linewidth = 0.6, alpha = 0.6) +
  geom_smooth(method = lm, fill = colors$ci_fill) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    color = colors$line_color,
    linetype = "dashed",
    se = FALSE,
    linewidth = 1
  ) +
  geom_point(
    size = 2.5,
    fill = colors$point_fill,
    color = "black",
    shape = 21, stroke = 0.5
  ) +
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
    ggsave(
      plot = picture, filename = str_glue("{name} pearson correlation based on binary fold change.pdf"),
      width = 2000, height = 1000, units = "px"
    )
  }
)
