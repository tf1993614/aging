# Purpose: Monocle2 ordering BEAM branch heatmaps and enrichment

library(tidyverse)
library(monocle)
library(clustree)
library(org.Mm.eg.db)
library(clusterProfiler)
library(GOplot)
library(Seurat)
library(patchwork)
library(ggrastr)

setwd("/mnt/disk2/feng/scipts/monocle2_analysis_on_scRNAseq_data")

# load data
obj_yo <- readRDS("obj_after_anno_2025-02-20.rds")
obj_yo@meta.data$condition <- str_extract(obj_yo$group, "[^_]+")

# only focus on granulosa cells
granulosa_obj <- subset(obj_yo, final_cell_label %in% c("Granulosa A", "Granulosa B", "Granulosa C"))

# redo clustering pipeline for granulosa obj
granulosa_obj <- granulosa_obj %>%
  NormalizeData() %>%
  FindVariableFeatures() %>%
  ScaleData() %>%
  RunPCA()  %>%
  FindNeighbors(dims = 1:30, reduction = "integrated.cca") %>%
  RunUMAP(dims = 1:30, reduction = "integrated.cca")

granulosa_obj <- granulosa_obj %>%
  FindClusters(resolution = seq(from = 0, to = 1, length.out = 11))

granulosa_obj@meta.data <- granulosa_obj@meta.data %>%
  rename_with(.cols = contains("RNA_snn_res"), .fn = ~ str_replace(.x, "RNA_snn_res", "cluster") %>% str_remove_all("\\."))

tree_input <- granulosa_obj@meta.data %>%
  dplyr::select(starts_with("cluster")) %>%
  dplyr::select(
    C0 = cluster0, C1 = cluster01, C2 = cluster02, C3 = cluster03, C4 = cluster04,
    C5 = cluster05, C6 = cluster06, C7 = cluster07, C8 = cluster08, C9 = cluster09,
    C10 = cluster1
  )


clustree(tree_input, "C")

DimPlot(granulosa_obj, group.by = "cluster02")


# prapre input for monocle2
pd <- new("AnnotatedDataFrame", data = granulosa_obj@meta.data)
fd <- new("AnnotatedDataFrame", data = data.frame(bio_type = rep("mRNA", dim(granulosa_obj)[1]), row.names = row.names(granulosa_obj)))

granulosa_dataset <- newCellDataSet(as(as.matrix(GetAssayData(granulosa_obj, "RNA", layer = "counts")), "sparseMatrix"),
  phenoData = pd,
  featureData = fd,
  expressionFamily = negbinomial.size())

granulosa_dataset <- detectGenes(granulosa_dataset, min_expr = 0.1)
granulosa_dataset <- estimateSizeFactors(granulosa_dataset)
granulosa_dataset <- estimateDispersions(granulosa_dataset)

expressed_genes <- row.names(subset(fData(granulosa_dataset), num_cells_expressed >= 10))

# find differentially expressed gene between cell type
diff_test_res_by_celltype <- differentialGeneTest(granulosa_dataset[expressed_genes, ], fullModelFormulaStr = "~final_cell_label", verbose = T, cores = 30)
write.csv(diff_test_res_by_celltype, "diff_test_res_by_celltype.csv", row.names = T)

ordering_genes <- row.names(diff_test_res_by_celltype)[order(diff_test_res_by_celltype$qval)][1:1000]

granulosa_dataset <- setOrderingFilter(granulosa_dataset, ordering_genes)
plot_ordering_genes(granulosa_dataset)

granulosa_dataset <- reduceDimension(granulosa_dataset, max_components = 2, method = "DDRTree")
qs::qsave(granulosa_dataset, "granulosa_dataset.qs", nthreads = 30)

# select root_state 4 (Granulosa B) as starting point
granulosa_dataset <- orderCells(granulosa_dataset, root_state = "4")
qs::qsave(granulosa_dataset, "granulosa_dataset_after_order.qs", nthreads = 30)
granulosa_dataset <- qs::qread("granulosa_dataset_after_order.qs", nthreads = 30)

my_theme <- function() {
  theme(
    axis.text.x.bottom = element_blank(),
    axis.text.y.left = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    axis.title = element_blank(),
    panel.border = element_rect(color = "black")
  )
}

pseudotime_fig_1 <- plot_cell_trajectory(granulosa_dataset, color_by = "Pseudotime", cell_size = 0.2) +
  my_theme()

pseudotime_fig_1 <- ggrastr::rasterize(pseudotime_fig_1, "point", dpi = 600)

pseudotime_fig_2 <- plot_cell_trajectory(granulosa_dataset, color_by = "final_cell_label", cell_size = 0.2, ) +
  scale_color_manual(values = c("Granulosa A" = "#F39B7F99",
    "Granulosa B" = "#4DBBD599",
    "Granulosa C" = "#DC000099")) +
  my_theme()

pseudotime_fig_2 <- ggrastr::rasterize(pseudotime_fig_2, "point", dpi = 600)

pseudotime_fig_3 <- plot_cell_trajectory(granulosa_dataset, color_by = "condition", cell_size = 0.2)  +
  scale_color_manual(values = c("Age" = "#ff9f1c20", "Young" = "#8cb36920")) +
  my_theme()

pseudotime_fig_3 <- ggrastr::rasterize(pseudotime_fig_3, "point", dpi = 600)

pseudotime_fig <- pseudotime_fig_1 + pseudotime_fig_2 + pseudotime_fig_3

ggsave(filename = "pseudotime.pdf", pseudotime_fig, width = 12, height = 6, device = cairo_pdf, bg = "transparent")

granulosa_dataset_filter <- granulosa_dataset[expressed_genes, ]
granulosa_dataset_sub <- granulosa_dataset_filter[c("Cyp19a1", "Amh"), ]
plot_genes_in_pseudotime(granulosa_dataset_sub, color_by = "final_cell_label")

granulosa_dataset_sub$cyp19a1_exp <- FetchData(granulosa_obj, "Cyp19a1") %>% pull("Cyp19a1")

plot_cell_trajectory(granulosa_dataset_sub, color_by = "cyp19a1_exp", cell_size = 0.5) +
  scale_colour_gradient(low = "lightgrey", high = "red")


# Finding Genes that Change as a Function of Pseudotime
diff_test_res_by_pseudotime <- differentialGeneTest(granulosa_dataset[expressed_genes, ],
  fullModelFormulaStr = "~sm.ns(Pseudotime)",
  verbose = T,
  cores = 30)

write.csv(diff_test_res_by_pseudotime, "diff_test_res_by_pseudotime.csv", row.names = T)

sig_gene_names <- row.names(subset(diff_test_res_by_pseudotime, qval < 0.1))[1:30]

plot_pseudotime_heatmap(granulosa_dataset_filter[sig_gene_names, ],
  num_clusters = 5,
  cores = 30,
  show_rownames = T)

# analyzing branches in single cell trajectories
BEAM_res <- BEAM(granulosa_dataset, branch_point = 2, cores = 30, progenitor_method = "sequential_split")
qs::qsave(BEAM_res, "BEAM_res_based_on_branch_point_2.qs", nthreads = 30)
BEAM_res <- qs::qread("BEAM_res_based_on_branch_point_2.qs", nthreads = 30)

BEAM_res <- BEAM_res[order(BEAM_res$qval), ]

BEAM_res %>% subset(qval < 1e-8) %>% nrow()

# show_genes = subset(BEAM_res, qval < 1e-4 & BEAM_res$use_for_ordering == T) %>% rownames()
show_genes <- rownames(BEAM_res[BEAM_res$pval < 1e-4, ])[1:100]
branched_heatmap <- plot_genes_branched_heatmap(granulosa_dataset[show_genes, ],
  branch_point = 2,
  num_clusters = 2,
  cores = 30,
  use_gene_short_name = T,
  show_rownames = T,
  return_heatmap = T)

pdf("branch heatmap.pdf", width = 8, height = 10)
branched_heatmap$ph_res
dev.off()

annotation_row <- branched_heatmap$annotation_row %>% rownames_to_column("gene")

granulosa_a_enriched_genes <- annotation_row %>%
  subset(Cluster %in% c(2))

granulosa_b_enriched_genes <- annotation_row %>%
  subset(Cluster %in% c(1))

universal_genes <- AnnotationDbi::select(org.Mm.eg.db, keys = rownames(granulosa_dataset), columns = "ENTREZID", keytype = "SYMBOL") %>% pull(ENTREZID) %>% na.omit() %>% unique() %>% as.character()

go_ga <- enrichGO(
  gene = AnnotationDbi::select(org.Mm.eg.db, keys = granulosa_a_enriched_genes$gene, columns = "ENTREZID", keytype = "SYMBOL") %>% pull(ENTREZID) %>% na.omit() %>% unique() %>% as.character(),
  OrgDb = org.Mm.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  universe = universal_genes,
  readable = T,
  pool = T
)

go_gb <- enrichGO(
  gene = AnnotationDbi::select(org.Mm.eg.db, keys = granulosa_b_enriched_genes$gene, columns = "ENTREZID", keytype = "SYMBOL") %>% pull(ENTREZID) %>% na.omit() %>% unique() %>% as.character(),
  OrgDb = org.Mm.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  universe = universal_genes,
  readable = T,
  pool = T
)

chord_data <- bind_rows(
  go_ga@result %>% subset(rownames(.) %in% c("GO:0060326", "GO:0010817")),
  go_gb@result %>% subset(rownames(.) %in% c("GO:0030198", "GO:0061448"))
) %>%
  separate_longer_delim(cols = geneID, delim = "/") %>%
  pivot_wider(id_cols = geneID, names_from = Description, values_from = Count) %>%
  mutate(across(2:5, ~ if_else(is.na(.x), 0, 1))) %>%
  # mutate(GeneRatio = map_dbl(GeneRatio, ~ eval(rlang::parse_expr(.x)))) %>%
  column_to_rownames("geneID")


p1 <- GOChord(chord_data, space = 0.02, gene.space = 0.25, gene.size = 5, ribbon.col = c("#E64B3599", "#4DBBD599", "#00A08799", "#3C548899"))
ggsave(filename = "BEAM-based genes enrichment analysis.pdf", p1, width = 8, height = 8)

p2 <- plot_genes_branched_pseudotime(granulosa_dataset[c("Cyp19a1", "Inhbb", "Col11a1", "Wt1"), ],
  branch_point = 2,
  color_by = "final_cell_label",
  ncol = 1) +
  scale_color_manual(values = c("Granulosa A" = "#F39B7F99",
    "Granulosa B" = "#4DBBD599",
    "Granulosa C" = "#DC000099"))

p2 <- rasterize(p2, "point", dpi = 600)

ggsave(filename = "branched genes along with the pseudotime.pdf", p2, width = 6, height = 8)

# get the gene module score
gene_module_set <- bind_rows(
  go_ga@result %>% subset(rownames(.) %in% c("GO:0060326", "GO:0010817")),
  go_gb@result %>% subset(rownames(.) %in% c("GO:0030198", "GO:0061448"))
) %>%
  dplyr::select(Description, geneID)

for (i in seq(nrow(gene_module_set))) {
  description <- gene_module_set[i, ] %>% pull(Description)
  print(description)
  genes <- gene_module_set[i, ] %>% pull(geneID) %>% str_split("/") %>% unlist()
  print(genes)
  granulosa_obj <- AddModuleScore(granulosa_obj, features = list(genes), name = description)
}

p3 <- FeaturePlot(granulosa_obj, "cell chemotaxis1", cols = c("#114b5f", "#e4fde1", "#f45b69")) + my_theme()
p4 <- FeaturePlot(granulosa_obj, "regulation of hormone levels1", cols = c("#114b5f", "#e4fde1", "#f45b69")) + my_theme()
p5 <- FeaturePlot(granulosa_obj, "connective tissue development1", cols = c("#114b5f", "#e4fde1", "#f45b69")) + my_theme()
p6 <- FeaturePlot(granulosa_obj, "extracellular matrix organization1", cols = c("#114b5f", "#e4fde1", "#f45b69")) + my_theme()

p7 <- map(list(p3, p4, p5, p6), ~ rasterize(.x, "point", dpi = 600))
p7 <- wrap_plots(p7)

ggsave(filename = "enriched-pathway gene module score.pdf", p7, width = 16, height = 8)