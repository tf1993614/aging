# Purpose1: Link IGF1-IGF1R communication-weighted signaling to granulosa-A Cyp19a1 using the complete existing additive model.
# Purpose2: Identify downstream targets export correlations and fit mixed models


library(ggplot2)
library(ggeffects)
.libPaths(c("/home/tangfeng/R/x86_64-pc-linux-gnu-library/4.3", .libPaths()))
library(Matrix, lib.loc = "/usr/lib/R/library")
library(NMF, lib.loc = "/home/tangfeng/R/x86_64-pc-linux-gnu-library/4.3")
library(ggalluvial, lib.loc = "/home/tangfeng/R/x86_64-pc-linux-gnu-library/4.3")
library(CellChat)
library(tidyverse)
library(Seurat)
library(ggrepel)
library(ggrastr)
library(qs, lib.loc = "/home/tangfeng/R/x86_64-pc-linux-gnu-library/4.3")
library(lme4, lib.loc = "/usr/local/lib/R/site-library")

setwd("/data/beifen/feng/Duan/cell_communication_analysis/data/")

###############
# utilize CellChat-predicted ligand-receptor probability plus
# receptor gene expressoion (communication-weighted expression) to calculate how L-R pair affect downstream
# gene in receiver cells via DE analysis between high and low groups classified by communication-weighted expression
#
###############

# load cellchat object
chat_objs <- qs::qread("chat_objs.qs", nthreads = 20)

# load Seurat object
obj_after_anno <- readRDS("/mnt/disk2/feng/Duan/preprocess_annotation/data/obj_after_anno_2025-02-20.rds")
obj_after_anno$group2 <- str_extract(colnames(obj_after_anno), "[^_]+")
obj_after_anno <- SplitObject(obj_after_anno, split.by = "group2")

prob_matrix <- map(
  chat_objs,
  ~ .x@net$prob %>%
    as.data.frame() %>%
    subset(rownames(.) == "Luteal") %>%
    dplyr::select(contains("IGF1_IGF1R")) %>%
    dplyr::select(contains("Granulosa A"))
)

obj_after_anno <- imap(
  obj_after_anno,
  \(x, y) {
    x$condition <- y
    x
  }
)

obj_after_anno <- map(
  obj_after_anno,
  ~ subset(.x, final_cell_label == "Granulosa A")
)


merge_objs <- list(
  age = obj_after_anno[["Age"]],
  young = obj_after_anno[["Young"]]
)

integrate_obj <- merge(
  merge_objs[[1]],
  merge_objs[[2]]
)


data <- FetchData(integrate_obj, c("Igf1r", "condition", "final_cell_label"))

data$lr_weight <- if_else(
  data$condition %>% str_detect("Young"),
  prob_matrix[["Young"]][[1]],
  prob_matrix[["Age"]][[1]]
)

data$lr_weight <- if_else(data$lr_weight == 0, 2.2E-308, data$lr_weight)

data <- data %>%
  mutate(
    signalling_score = Igf1r * lr_weight
  ) %>%
  subset(final_cell_label == "Granulosa A") %>%
  rownames_to_column("id")


merge_objs <- map(
  merge_objs,
  \(x) {
    meta <- x@meta.data %>% rownames_to_column("id")
    meta <- meta %>%
      left_join(
        data %>% dplyr::select(id, signalling_score),
        by = "id"
      ) %>%
      column_to_rownames("id")
    x@meta.data <- meta
    x
  }
)

merge_objs <- map(
  merge_objs,
  \(x) {
    x$group <- if_else(
      x$signalling_score > median(x$signalling_score),
      "high",
      "low"
    )
    x
  }
)

de_comm <- map(
  merge_objs,
  \(x) {
    FindMarkers(
      x,
      ident.1 = "high",
      ident.2 = "low",
      group.by = "group",
      recorrect_umi = FALSE
    )
  }
)


# compare communication-weighted expression
# between young and aged samples
integrate_objs <- merge(merge_objs[[1]], merge_objs[[2]])
integrate_objs$new_group <- paste0(str_extract(integrate_objs$condition, "[^_]+"), "_", integrate_objs$group)
integrate_objs <- JoinLayers(integrate_objs)

high_agevsyoung <- FindMarkers(
  integrate_objs,
  ident.1 = "Young_high",
  ident.2 = "Age_high",
  group.by = "new_group"
) %>%
  rownames_to_column("gene")

low_agevsyoung <- FindMarkers(
  integrate_objs,
  ident.1 = "Young_low",
  ident.2 = "Age_low",
  group.by = "new_group"
) %>%
  rownames_to_column("gene")


# create a function to
# draw volcano plot
Volcano.plot <- function(data,
                         colors = c("#00468B99", "#ADB6B699", "#ED000099"),
                         title = NULL,
                         highlight = NULL,
                         save = F,
                         log2fc.cutoff = 1,
                         pvalue.cutoff = 0.05,
                         format = ".png",
                         fig.wdith = 3000,
                         fig.height = 2000,
                         raster = T,
                         show.legend = "top"
) {

  data <- data %>%
    mutate(DE = case_when(p_val_adj < pvalue.cutoff & avg_log2FC > log2fc.cutoff ~ "Up",
      p_val_adj < pvalue.cutoff & avg_log2FC < -log2fc.cutoff ~ "Down",
      TRUE ~ "No difference"))
  if (!is.null(highlight)) {
    highlight_df <- data  %>% subset(gene %in% highlight)
  }
  p <- data %>%
    ggplot(aes(avg_log2FC, -log10(p_val_adj), col = DE)) +
    geom_point() +
    geom_label_repel(aes(label = gene), data = highlight_df, min.segment.length = 0) +
    geom_hline(yintercept = -log10(pvalue.cutoff), linetype = "dashed", size = 0.8) +
    geom_vline(xintercept = c(-log2fc.cutoff, log2fc.cutoff), linetype = "dashed", size = 0.8) +
    theme_classic() +
    scale_color_manual(values = colors) +
    theme(text = element_text(colour = "black"),
      axis.title.x.bottom = element_text(size = 13, face = "bold"),
      axis.text.x.bottom = element_text(face = "bold", colour = "black"),
      axis.title.y.left = element_text(size = 13, face = "bold"),
      axis.text.y.left = element_text(face = "bold", colour = "black"),
      axis.line.x.bottom = element_blank(),
      axis.line.y.left = element_blank(),
      panel.border = element_rect(color = "black", size = 0.8),
      legend.title = element_blank(),
      legend.text = element_text(face = "bold"),
      plot.title = element_text(hjust = 0.5, vjust = 3,
        face = "bold", size = 15)) +
    xlim(c(-10, 10)) +
    ggtitle(title) +
    labs(y = "-Log10(FDR)", x = "Log2(Fold Change)")
  if (!is.null(show.legend)) {
    p <- p + theme(legend.position = show.legend)
  } else {
    p <- p + theme(legend.position = "none")
  }
  if (raster) {
    p <- rasterize(p, layer = "point", dpi = 600)
  }
  if (save) {
    ggsave(p, width = fig.wdith, height = fig.height, filename = str_c(title, format),
      units = "px")
  }
  return(p)
}

Volcano.plot(high_agevsyoung,
  highlight = c("Cyp19a1", "Cyp11a1"),
  show.legend = NULL,
  save = T,
  format = ".pdf",
  fig.wdith = 2000,
  title = "high_agevsyoung")



Volcano.plot(low_agevsyoung,
  highlight = c("Cyp19a1", "Cyp11a1"),
  show.legend = NULL,
  save = T,
  format = ".pdf",
  fig.wdith = 2000,
  title = "low_agevsyoung")


cor_data <- FetchData(integrate_objs, c("new_group", "Cyp19a1", "final_cell_label", "signalling_score"))
cor_data$sample_id <- str_extract(rownames(cor_data), "[^_]+_\\d+")
write.csv(cor_data, "cor_data.csv")

# Complete the existing additive mixed-effects analysis using the same in-memory cor_data.
data <- cor_data
data$condition <- data$new_group %>% str_extract("[^_]+")
data$sample_num <- case_when(
  data$sample_id == "Age_1" ~ 1,
  data$sample_id == "Age_2" ~ 2,
  data$sample_id == "Age_3" ~ 3,
  data$sample_id == "Young_1" ~ 4,
  data$sample_id == "Young_2" ~ 5,
  data$sample_id == "Young_3" ~ 6
)

data$new_group2 <- case_when(
  data$new_group == "Age_high" ~ 0,
  data$new_group == "Age_low" ~ 0,
  data$new_group == "Young_high" ~ 1,
  data$new_group == "Young_low" ~ 1
)

data$new_group <- as.factor(as.character(data$new_group2))
data$new_group <- relevel(data$new_group, ref = "0")

data$signalling_z <- scale(data$signalling_score)[, 1]


model <- lmer(Cyp19a1 ~ signalling_score + new_group + (1 | sample_num),
  data = data,
  control = lmerControl(optimizer = "bobyqa",
    optCtrl = list(maxfun = 2e5)))


pred <- ggpredict(model, terms = c("signalling_score", "new_group"))


p <- plot(pred, alpha = 0.6) +
  labs(title = "Cyp19a1 Expression by Signalling Score and Age Group",
    x = "Signalling Score",
    y = "Cyp19a1 Expression",
    color = "Age Group") +
  scale_color_manual(values = c("0" = "#c31e23", "1" = "#0d7d87"),
    labels = c("Aged", "Young")) +
  scale_fill_manual(values = c("#ff5a5e", "#99c6cc")) +
  theme_bw() +
  theme(
    legend.position = "none"
  )

ggsave(plot = p, "predicted Cyp19a1 expression based on signalling score and related linear mix model.pdf", units = "px",
  width = 2500, height = 2000)