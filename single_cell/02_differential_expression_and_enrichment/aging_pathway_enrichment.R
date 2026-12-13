# Purpose: Aging Atlas ORA and incomplete GSEA block

library(tidyverse)
library(clusterProfiler)
library(org.Mm.eg.db)
library(msigdbr)
library(enrichplot)

# load de genes
files <- list.files("C:/Users/76361/OneDrive/桌面/Duan_ovary/enrichment analysis/", pattern = "^de.+csv$", full.names = T, recursive = T)
de_genes <- map(files, read.csv)

# load aging atlas
aging_atlas_files <- list.files("C:/Users/76361/OneDrive/桌面/Duan_ovary/enrichment analysis/compare start and end/", pattern = "Mouse.+csv$", full.names = T)
aging_atlas <- map_dfr(aging_atlas_files, ~ read.csv(.x) %>% mutate(across(everything(), as.character)))


# convert symbols to ids
first <- function(x) {
  x[[1]]
}

gsea_input_de_genes <- map(
  de_genes,
  \(x) {
    gene_names <- expr <- x[["X"]]
    gene_ids <- AnnotationDbi::select(org.Mm.eg.db, keys = gene_names, columns = "ENTREZID", keytype = "SYMBOL", multiVals = first) %>% distinct(ENTREZID, .keep_all = T)
    input <- x %>% left_join(gene_ids, join_by(X == SYMBOL)) %>% arrange(desc(avg_log2FC)) %>% subset(!is.na(ENTREZID))
    foldchange <- input$avg_log2FC
    names(foldchange) <- as.character(input$ENTREZID)
    foldchange
  }
)

names(gsea_input_de_genes) <- basename(files) %>% str_remove("\\.csv")

# genesets1 = msigdbr(species = "Mus musculus", category = "C2", subcategory = "CP")
# genesets2 <-  msigdbr(species = "Mus musculus", category = "C5", subcategory = "GO:BP")
# genesets3 <-  msigdbr(species = "Mus musculus", category = "C5", subcategory = "GO:CC")
# genesets4 <-  msigdbr(species = "Mus musculus", category = "C5", subcategory = "GO:MF")
genesets5 <- msigdbr(species = "Mus musculus", category = "H")

genesets_all <- bind_rows(genesets5)

term2gene <- genesets_all %>% dplyr::select(gs_name, gene_symbol) %>% dplyr::rename(term = gs_name, gene = gene_symbol) %>% mutate(gene = as.character(gene))
term2name <- genesets_all %>% dplyr::select(gs_name, gs_description) %>% dplyr::rename(term = gs_name, name = gs_description)

gsea_results <- map(
  gsea_input_de_genes[5:7],
  ~ GSEA(geneList = .x, TERM2GENE = term2gene)
)

# overrepresentation analysis
filter_de_genes <- map(
  de_genes,
  ~ .x %>% subset(abs(avg_log2FC) > 0.5 & p_val_adj < 0.05)
)

filter_de_genes_down <- map(
  filter_de_genes,
  ~ .x %>% subset(avg_log2FC < 0) %>% arrange(p_val_adj) %>% pull(X)
)

names(filter_de_genes_down) <- basename(files) %>% str_remove("\\.csv")

aging_de_genes_down <- map(filter_de_genes_down, ~ dplyr::intersect(.x, aging_atlas$Symbol))
names(aging_de_genes_down) <- basename(files) %>% str_remove("\\.csv")

aggr_aging_de_genes_down <- list(old = unique(c(aging_de_genes_down[[1]], aging_de_genes_down[[3]])),
  young = unique(c(aging_de_genes_down[[2]], aging_de_genes_down[[4]])))

filter_de_genes_up <- map(
  filter_de_genes,
  ~ .x %>% subset(avg_log2FC > 0) %>% arrange(p_val_adj) %>% pull(X)
)

names(filter_de_genes_up) <- basename(files) %>% str_remove("\\.csv")

aging_de_genes_up <- map(filter_de_genes_up, ~ dplyr::intersect(.x, aging_atlas$Symbol))
names(aging_de_genes_up) <- basename(files) %>% str_remove("\\.csv")

aggr_aging_de_genes_up <- list(old = unique(c(aging_de_genes_up[[1]], aging_de_genes_up[[3]])),
  young = unique(c(aging_de_genes_up[[2]], aging_de_genes_up[[4]])))

go_res_down <- map(
  aggr_aging_de_genes_down,
  ~ enrichGO(
    gene = .x,
    OrgDb = org.Mm.eg.db,
    keyType = "SYMBOL",
    ont = "ALL"
  )
)

go_res_up <- map(
  aggr_aging_de_genes_up,
  ~ enrichGO(
    gene = .x,
    OrgDb = org.Mm.eg.db,
    keyType = "SYMBOL",
    ont = "ALL"
  )
)

hallmark_res_down <- map(
  filter_de_genes_down,
  ~ enricher(
    gene = .x,
    TERM2GENE = term2gene
  )
)

hallmark_res_up <- map(
  filter_de_genes_up,
  ~ enricher(
    gene = .x,
    TERM2GENE = term2gene
  )
)

hallmark_pathways <- c("HALLMARK_ANDROGEN_RESPONSE", "HALLMARK_APOPTOSIS", "HALLMARK_PEROXISOME",
  "HALLMARK_PEROXISOME", "HALLMARK_P53_PATHWAY", "HALLMARK_P53_PATHWAY" # up
)

go_pathways <- c("positive regulation of MAP kinase activity", "positive regulation of kinase activity",
  "negative regulation of hydrolase activity", "", # up
  "regulation of cellular response to growth factor stimulus", "hormone metabolic process",
  "female gonad development", "tissue migration",
  "leukocyte migration", "")

filter_de_genes_up2 <- map(
  filter_de_genes_up,
  \(x) {
    data <- AnnotationDbi::select(org.Mm.eg.db, keys = keys(org.Mm.eg.db), columns = "SYMBOL")
    data2 <- tibble(SYMBOL = x)
    data2 <- data2 %>% left_join(data, by = "SYMBOL") %>% arrange(SYMBOL) %>% distinct(SYMBOL, .keep_all = T) %>% pull(ENTREZID)
    data2 <- data2[!is.na(data2)]
  }
)

# compare cluster between state
state_compare_up <- compareCluster(filter_de_genes_up2[1:4], OrgDb = org.Mm.eg.db, ont = "ALL")
state_compare_down <- compareCluster(aging_de_genes_down[1:4], OrgDb = org.Mm.eg.db, keyType = "SYMBOL", ont = "ALL")

# compare cluster between condition
condition_compare_up <- compareCluster(filter_de_genes_up2[5:7],  OrgDb = org.Mm.eg.db, fun = enrichGO, ont = "ALL", pool = T)
# condition_compare_up <- compareCluster(filter_de_genes_up[5:7], OrgDb = org.Mm.eg.db, fun = enrichGO, ont = "ALL",  keyType = "SYMBOL")

condition_compare_down <- compareCluster(filter_de_genes_down[5:7], OrgDb = org.Mm.eg.db, keyType = "SYMBOL", qvalueCutoff = 0.05, ont = "ALL", pvalueCutoff = 0.01)

# remove redundant pathway terms
simplify_compares <- map(
  list(
    state_compare_up = state_compare_up,
    state_compare_down = state_compare_down,
    condition_compare_up = condition_compare_up,
    condition_compare_down = condition_compare_down
  ),
  ~ clusterProfiler::simplify(.x)
)

# compares <-  list(
#   state_compare_up = state_compare_up,
#   state_compare_down = state_compare_down,
#   condition_compare_up = condition_compare_up,
#   condition_compare_down = condition_compare_down
# )


res <- map(simplify_compares, ~ pairwise_termsim(.x), .progress = T)

map(res, ~ emapplot(.x, 10))
