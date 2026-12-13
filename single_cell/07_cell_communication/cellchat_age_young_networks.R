# Purpose: Build and compare Age and Young CellChat networks

.libPaths(c("/home/tangfeng/R/x86_64-pc-linux-gnu-library/4.3", .libPaths()))
# load packages
library(ggplot2)
library(Seurat)
library(CellChat)
library(tidyverse)
library(qs)
library(ComplexHeatmap)
library(NMF)
library(ggalluvial)


setwd("/mnt/disk2/feng/Duan/cell_communication_analysis/data")

# load file
obj_after_anno <- readRDS("/mnt/disk2/feng/Duan/preprocess_annotation/data/obj_after_anno_2025-02-20.rds")
obj_after_anno[["condition"]] <- str_extract(unlist(obj_after_anno[["group"]]), "[^_]+")

colors <- c("#E64B3599", "#4DBBD599", "#00A08799", "#3C548899", "#F39B7F99", "#8491B499", "#91D1C299", "#DC000099", "#7E614899", "#B09C8599", "#A2005699", "#007B3D99", "#31B7BC99", "#EFD50099", "pink")
names(colors) <- unique(obj_after_anno$final_cell_label)

# split object by condition
obj_per_condition <- SplitObject(obj_after_anno, split.by = "condition")
obj_per_condition <- obj_per_condition[c("Age", "Young")]

# get the normalized counts and cell label for each condition
# then create cell chat object
chat_objs <- map(
  obj_per_condition,
  function(x) {
    Idents(x) <- x$final_cell_label
    x$samples <- x$group
    cell_chat <- createCellChat(object = x, group.by = "ident", assay = "RNA")
  }
)

# set cell chat DB
CellChatDB <- CellChatDB.mouse
showDatabaseCategory(CellChatDB)

# subset cell chat DB for cell2cell communication analysis
CellChatDB_subset <- subsetDB(CellChatDB, search = "Secreted Signaling", key = "annotation")
chat_objs <- map(
  chat_objs,
  function(x) {
    x@DB <- CellChatDB_subset
    x <- subsetData(x)
    future::plan("multisession", workers = 10)
    x <- identifyOverExpressedGenes(x) # identifies over-expressed ligands or receptors in one cell group
    x <- identifyOverExpressedInteractions(x) #  identifies over-expressed ligand-receptor interactions if either ligand or receptor are over-expressed
  }
)

# Compute the communication probability and
# infer cellular communication network
chat_objs <- map(
  chat_objs,
  function(x) {
    computeCommunProb(x, type = "triMean")
  }
)

qs::qsave(chat_objs, "chat_objs.qs", nthreads = 10)

# load cell chat object
chat_objs <- qs::qread("chat_objs.qs", nthreads = 20)

# filter out the cell-cell communication if there are only few cells in certain cell groups
chat_objs <- map(chat_objs, ~ filterCommunication(.x, min.cells = 10, min.samples = 2, rare.keep = TRUE))

# infer the cell-cell communication at a signaling pathway level
chat_objs <- map(chat_objs, ~ computeCommunProbPathway(.x))

# Calculate the aggregated cell-cell communication network
chat_objs <- map(chat_objs, ~ aggregateNet(.x))


# showing the number of interactions or the total interaction strength (weights)
# between any two cell groups using circle plot.
used_colors <- list()
p1 <- imap(
  chat_objs,
  function(x, y) {
    par(mfrow = c(1, 2), xpd = TRUE)
    groupSize <- as.numeric(table(x@idents))
    new_colors <- vector(mode = "character", length = length(unique(x@idents)))
    index <- 1
    for (i in unique(x@idents)) {
      new_colors[index] <- colors[names(colors) == i]
      index <- index + 1
    }
    names(new_colors) <- unique(x@idents)
    used_colors[[y]] <<- new_colors
    netVisual_circle(x@net$count, vertex.weight = groupSize, weight.scale = T, label.edge = F, title.name = "Number of interactions", edge.width.max = 2, color.use = new_colors)
    netVisual_circle(x@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge = F, title.name = "Interaction weights/strength", color.use = new_colors)
  }
)



imap(
  p1,
  \(x, y){
    pdf(paste0(y, "_num_of_cell2cell_interactions(2).pdf"), width = 10, height = 5)
    print(x)
    dev.off()
  }
)

# examine the signaling sent from each cell group
p2 <- map(
  chat_objs,
  function(x) {
    mat <- x@net$weight
    print(nrow(mat))
    par(mfrow = c(3, 5), xpd = TRUE)
    groupSize <- as.numeric(table(x@idents))
    for (i in 1:nrow(mat)) {
      mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
      mat2[i, ] <- mat[i, ]
      netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
    }
  }
)

# Identify signaling roles (e.g., dominant senders, receivers) of cell groups
# as well as the major contributing signaling
chat_objs <- map(
  chat_objs,
  function(x) {
    x <- netAnalysis_computeCentrality(x, slot.name = "netP")
  }
)

# Plot the signaling gene expression distribution using violin/dot plot
plotGeneExpression(chat_objs[[1]], signaling = "AMH", enriched.only = TRUE, type = "violin")

netVisual_heatmap(chat_objs[[1]], signaling = "AMH", color.heatmap = "Reds")
netVisual_aggregate(chat_objs[[1]], signaling = "AMH", layout = "circle")

# Identify signals contributing the most to outgoing or incoming signaling of certain cell groups
p3 <- imap(
  chat_objs,
  \(x, y) {
    netAnalysis_signalingRole_heatmap(x, pattern = "outgoing", title = y)
  }
)

imap(
  p3,
  \(x, y) {
    pdf(paste0(y, "_outgoing_signalling_pattern.pdf"), width = 10, height = 10)
    print(x)
    dev.off()
  }
)


imap(
  chat_objs,
  \(x, y) {
    netAnalysis_signalingRole_heatmap(x, pattern = "incoming", title = y)
  }
)

# Visualize dominant senders (sources) and receivers (targets) in a 2D space
gg1 <- netAnalysis_signalingRole_scatter(chat_objs[[1]])
gg2 <- netAnalysis_signalingRole_scatter(chat_objs[[2]])
gg1 + gg2


# only focus on EGF， IGF and AMH
gg1 <- netAnalysis_signalingRole_scatter(chat_objs[[1]], signaling = c("EGF", "IGF", "AMH"), color.use = used_colors[["Age"]])
gg2 <- netAnalysis_signalingRole_scatter(chat_objs[[2]], signaling = c("EGF", "IGF", "AMH"), color.use = used_colors[["Young"]])
gg1 + gg2
ggsave(gg1, filename = "old_dominant_sender_and_receiver_focus_on_EGF_IGF_AMH(2).pdf", height = 2000, width = 2000, units = "px")
ggsave(gg2, filename = "young_dominant_sender_and_receiver_focus_on_EGF_IGF_AMH(2).pdf", height = 2000, width = 2000, units = "px")

# Identify and visualize outgoing communication pattern of secreting cells
selectK(chat_objs[[1]], pattern = "outgoing") # top k should be 3
selectK(chat_objs[[2]], pattern = "outgoing") # top k should be 2

chat_objs[[1]] <- identifyCommunicationPatterns(chat_objs[[1]], pattern = "outgoing", k = 3)
chat_objs[[2]] <- identifyCommunicationPatterns(chat_objs[[2]], pattern = "outgoing", k = 2)

netAnalysis_river(chat_objs[[1]], pattern = "outgoing", cutoff = 0.3, signaling = c("EGF", "IGF", "AMH"))
netAnalysis_river(chat_objs[[2]], pattern = "outgoing", cutoff = 0.3, signaling = c("EGF", "IGF", "AMH"))

# Identify and visualize outgoing communication pattern of target cells
selectK(chat_objs[[1]], pattern = "incoming") # top k should be 2
selectK(chat_objs[[2]], pattern = "incoming") # top k should be 3

chat_objs[[1]] <- identifyCommunicationPatterns(chat_objs[[1]], pattern = "incoming", k = 2)
chat_objs[[2]] <- identifyCommunicationPatterns(chat_objs[[2]], pattern = "incoming", k = 3)

netAnalysis_river(chat_objs[[1]], pattern = "incoming",  signaling = c("EGF", "IGF", "AMH"))
netAnalysis_river(chat_objs[[2]], pattern = "incoming",  signaling = c("EGF", "IGF", "AMH"))

# Manifold and classification learning analysis of signaling networks
chat_objs <- map(chat_objs, ~ computeNetSimilarity(.x, type = "functional"))
chat_objs <- map(chat_objs, ~ netEmbedding(.x, type = "functional"))


# Visualize cell-cell communication mediated by multiple ligand-receptors or signaling pathways
p4 <- map2(
  chat_objs,
  c(10, 3),
  \(x, y) {
    netVisual_bubble(x, remove.isolate = FALSE, sources.use = y, targets.use = c(1:15),  signaling = c("EGF", "IGF", "AMH", "WNT"))
  }
)

ggsave(p4[[1]], filename = "old_cell-cell_communication_mediated_by_multiple_ligand-receptors_focus_on_EGF_IGF_AMH.pdf", width = 3000, height = 1500, units = "px")

# Compute and visualize the network centrality scores
map(chat_objs, ~ netAnalysis_signalingRole_network(.x, signaling = "EGF", width = 8, height = 2.5, font.size = 10))
map(chat_objs, ~ netAnalysis_signalingRole_network(.x, signaling = "IGF", width = 8, height = 2.5, font.size = 10))


# #########################################################
#                                                         #
# Comparison analysis of multiple datasets using CellChat #
#                                                         #
###########################################################
chat_objs <- map(chat_objs, ~ netAnalysis_computeCentrality(.x))
merge_objs <- mergeCellChat(chat_objs, add.names = names(chat_objs))

# Compare the total number of interactions and interaction strength
gg1 <- compareInteractions(merge_objs, show.legend = F, group = c(1, 2))
gg2 <- compareInteractions(merge_objs, show.legend = F, group = c(1, 2), measure = "weight")
gg1 + gg2

# Compare the number of interactions and interaction strength among different cell populations
# circle plot
par(mfrow = c(1, 2), xpd = TRUE)
netVisual_diffInteraction(merge_objs, weight.scale = T)
netVisual_diffInteraction(merge_objs, weight.scale = T, measure = "weight")

# heatmap
gg1 <- netVisual_heatmap(merge_objs)
gg2 <- netVisual_heatmap(merge_objs, measure = "weight")
gg1 + gg2

# Compare the major sources and targets in a 2D space
# only foucs on Steroidogenesis pathways
gg1 <- netAnalysis_signalingRole_scatter(chat_objs[[1]], signaling = c("EGF", "IGF", "AMH"), color.use = used_colors[["Age"]])
gg2 <- netAnalysis_signalingRole_scatter(chat_objs[[2]], signaling = c("EGF", "IGF", "AMH"), color.use = used_colors[["Young"]])
gg1 + gg2


# Identify the signaling changes of specific cell populations
plots <- map(
  chat_objs[[1]]@meta$final_cell_label %>% unique(),
  ~ netAnalysis_signalingChanges_scatter(merge_objs, idents.use = .x)
)

patchwork::wrap_plots(plots)


# Compare the overall information flow of each signaling pathway or ligand-receptor pair
gg1 <- rankNet(merge_objs, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = NULL, stacked = T, do.stat = TRUE)


# Compare outgoing (or incoming) signaling patterns associated with each cell population
pathway_union <- union(chat_objs[[1]]@netP$pathways, chat_objs[[2]]@netP$pathways)
ht1 <- netAnalysis_signalingRole_heatmap(chat_objs[[1]], pattern = "outgoing", signaling = pathway_union, title = names(chat_objs)[1], width = 5, height = 6, font.size = 5, color.use = used_colors[["Age"]])
ht2 <- netAnalysis_signalingRole_heatmap(chat_objs[[2]], pattern = "outgoing", signaling = pathway_union, title = names(chat_objs)[2], width = 5, height = 6, font.size = 5, color.use = used_colors[["Young"]])
pdf(file = "young and old outgoing signalling pattern.pdf", width = 15, height = 10)
draw(ht1 + ht2, ht_gap = unit(1, "cm"))
dev.off()

ht1 <- netAnalysis_signalingRole_heatmap(chat_objs[[1]], pattern = "incoming", signaling = pathway_union, title = names(chat_objs)[1], width = 5, height = 6, font.size = 5)
ht2 <- netAnalysis_signalingRole_heatmap(chat_objs[[2]], pattern = "incoming", signaling = pathway_union, title = names(chat_objs)[2], width = 5, height = 6, font.size = 5)
draw(ht1 + ht2, ht_gap = unit(0.1, "cm"))


ht1 <- netAnalysis_signalingRole_heatmap(chat_objs[[1]], pattern = "all", signaling = pathway_union, title = names(chat_objs)[1], width = 5, height = 6, font.size = 5)
ht2 <- netAnalysis_signalingRole_heatmap(chat_objs[[2]], pattern = "all", signaling = pathway_union, title = names(chat_objs)[2], width = 5, height = 6, font.size = 5)
draw(ht1 + ht2, ht_gap = unit(0.1, "cm"))

# Identify the up-gulated and down-regulated signaling ligand-receptor pairs
netVisual_bubble(merge_objs)

# Compare the signaling gene expression distribution between different datasets
merge_objs@meta$datasets <- factor(merge_objs@meta$datasets, levels = c("Age", "Young"))
plotGeneExpression(merge_objs, signaling = "IGF", split.by = "datasets", colors.ggplot = T, type = "violin")
plotGeneExpression(merge_objs, signaling = "ACTIVIN", split.by = "datasets", colors.ggplot = T, type = "violin")
plotGeneExpression(merge_objs, signaling = "EGF", split.by = "datasets", colors.ggplot = T, type = "violin")

# compare cell-cell communication using circle plot
pathways.show <- c("IGF")
weight.max <- getMaxWeight(chat_objs, slot.name = c("netP"), attribute = pathways.show) # control the edge weights across different datasets
par(mfrow = c(1, 2), xpd = TRUE)
for (i in 1:length(chat_objs)) {
  netVisual_aggregate(chat_objs[[i]], signaling = pathways.show, layout = "circle",
    edge.weight.max = weight.max[1],
    edge.width.max = 10,
    signaling.name = paste(pathways.show, names(chat_objs)[i]))
}


# luteal -> other cells
p <- netVisual_bubble(merge_objs,
  sources.use = "Luteal",
  targets.use = levels(merge_objs@idents[[1]])[levels(merge_objs@idents[[1]]) != "Luteal"],
  comparison = c(1, 2),
  angle.x = 45,
  signaling = c("IGF", "EGF", "AMH"))

ggsave(p, filename = "old_cell-cell_communication_mediated_by_multiple_ligand-receptors_focus_on_EGF_IGF_AMH(2).pdf", width = 3000, height = 1500, units = "px")
