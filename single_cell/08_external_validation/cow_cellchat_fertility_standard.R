# Purpose: Compare cow fertility CellChat networks with saved publication figures

.libPaths(c("/home/tangfeng/R/x86_64-pc-linux-gnu-library/4.3", .libPaths()))
library(ggplot2, lib.loc = "/usr/local/lib/R/site-library")
library(Matrix, lib.loc = "/usr/lib/R/library")
library(Seurat)
library(NMF)
library(CellChat)
library(tidyverse)
library(qs)
library(ComplexHeatmap)

setwd("/mnt/disk2/feng/Duan/external_validation/data/cow")

# load data
obj_integration <- qs::qread("obj_integration_2025_11_27.qs", nthreads = 20)
obj_integration$condition <- case_when(
  obj_integration$group2 %in% c("OC_LCP_2_1", "OC_LCP_2_2", "OC_LCP_3") ~ "low fertility",
  .default = "high fertility"
)

# split by condition
obj_list <- SplitObject(obj_integration, split.by = "condition")


# create cellchat object
chat_list <- map(
  obj_list,
  \(x) {
    Idents(x) <- x$final_annotation
    x$samples <- x$group2
    cell_chat <- createCellChat(object = x, group.by = "ident", assay = "RNA")
  }
)

# keep level of idents consistent
levels(chat_list[[2]]@idents) <- levels(chat_list[[1]]@idents)

# set the ligand-receptor interaction database
CellChatDB <- CellChatDB.human

# use a subset of CellChatDB for cell-cell communication analysis
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling", key = "annotation") # use Secreted Signaling

# set the used database in the object
chat_list <- map(
  chat_list,
  function(x) {
    x@DB <- CellChatDB.use
    x
  }
)

# subset the expression data of signaling genes for saving computation cost
chat_list <- map(chat_list, ~ subsetData(.x)) # This step is necessary even if using the whole database

future::plan("multisession", workers = 20)
chat_list <- map(chat_list, ~ identifyOverExpressedGenes(.x))
chat_list <- map(chat_list, ~ identifyOverExpressedInteractions(.x))


# Compute the communication probability and
# infer cellular communication network
chat_list <- map(chat_list, ~ computeCommunProb(.x, type = "triMean"))
qs::qsave(chat_list, "chat_list.qs", nthreads = 20)

chat_list <- qs::qread("chat_list.qs", nthreads = 20)
names(chat_list) <- c("low fertility", "high fertility")


# filter out the cell-cell communication if there are only few cells in certain cell groups
chat_list <- map(chat_list, ~ filterCommunication(.x, min.cells = 10, min.samples = 2, rare.keep = TRUE))

# infer the cell-cell communication at a signaling pathway level
chat_list <- map(chat_list, ~ computeCommunProbPathway(.x))

# Calculate the aggregated cell-cell communication network
chat_list <- map(chat_list, ~ aggregateNet(.x))

# Identify signaling roles (e.g., dominant senders, receivers) of cell groups
# as well as the major contributing signaling
chat_list <- map(
  chat_list,
  function(x) {
    netAnalysis_computeCentrality(x, slot.name = "netP")
  }
)

# visualize the interactions weights and counts between cells
map(
  chat_list,
  function(x) {
    par(mfrow = c(1, 2), xpd = TRUE)
    netVisual_circle(x@net$count, vertex.weight = rowSums(x@net$count), weight.scale = T, label.edge = F, title.name = "Number of interactions")
    netVisual_circle(x@net$weight, vertex.weight = rowSums(x@net$weight), weight.scale = T, label.edge = F, title.name = "Interaction weights/strength")
  }
)


# examine the signaling sent from each cell group
map(
  chat_list,
  function(x) {
    par(mfrow = c(4, 4), xpd = TRUE)
    cellchat <- x
    mat <- cellchat@net$weight
    # print(mat)
    groupSize <- as.numeric(table(cellchat@idents))
    for (x in cellchat@meta$final_annotation %>% unique()) {
      mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
      mat2[x, ] <- mat[x, ]
      netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = x, arrow.size = 0.05, arrow.width = 0.5)
    }
  }
)

colors <- scPalette(11)
names(colors) <- levels(chat_list[[1]]@idents)

# Visualize dominant senders (sources) and receivers (targets) in a 2D space
# Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
# or focused on steoidogenic signalling
p0 <- imap(
  chat_list,
  function(x, y) {
    par(mfrow = c(1, 2), xpd = TRUE)
    cellchat <- x
    gg1 <- netAnalysis_signalingRole_scatter(cellchat) + scale_color_manual(values = colors) +
      theme(
        axis.line.x.bottom = element_blank(),
        axis.line.y.left = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA)
      )
    gg2 <- netAnalysis_signalingRole_scatter(cellchat, signaling = c("EGF", "IGF", "AMH")) +
      scale_color_manual(values = colors) +
      theme(
        axis.line.x.bottom = element_blank(),
        axis.line.y.left = element_blank(),
        panel.border = element_rect(color = "black", fill = NA)
      )
    fig <- gg1 + gg2 + ggtitle(y)
    ggsave(plot = fig, filename = paste0(y, " dominant sender and receiver with or without focusing on steroidogenic signalling.pdf"), width = 3000, height = 1500, units = "px")
  }
)


# merge cellchat objects to generate an intergated one
all_chat <- mergeCellChat(chat_list, add.names = names(chat_list))


# compare the total number of interactions and interaction strength
gg1 <- compareInteractions(all_chat, show.legend = F, group = c(1, 2), color.use = c("#DC0000FF",  "#3C5488FF")) +
  theme(
    panel.border = element_rect(colour = "black", fill = NA),
    axis.line.x.bottom = element_blank(),
    axis.line.y.left = element_blank()
  )

gg2 <-  compareInteractions(all_chat, show.legend = F, group = c(1, 2), measure = "weight", color.use = c("#DC0000FF",  "#3C5488FF")) +
  theme(
    panel.border = element_rect(colour = "black", fill = NA),
    axis.line.x.bottom = element_blank(),
    axis.line.y.left = element_blank()
  )

p1 <- patchwork::wrap_plots(gg1, gg2)
ggsave(plot = p1, filename = "number of inferred interactions and interaction stregenth in each condition.pdf", width = 2000, height = 1500, units = "px")


# differential number of interactions or interaction strength among different cell populations across two datasets
color_order <- c("Endothelial Cells", "Luteal cells", "Stromal/Theca Cells",
  "Macrophages", "Lymphatic Endothelial Cells", "T cells",
  "Granulosa Cells", "Smooth Muscle Cells", "Pericytes",
  "Proliferating cells", "NK cells")

new_colors <- colors[map_int(color_order, ~ which(.x == names(colors)))]
gg1 <- netVisual_heatmap(all_chat, color.use = new_colors, color.heatmap = c("#c621e5", "#6ef195"))
gg2 <- netVisual_heatmap(all_chat, measure = "weight", color.use = new_colors, color.heatmap = c("#c621e5", "#6ef195"))
p2 <- gg1 + gg2
pdf("differential number of inferred interactions and interaction stregenth per cell type.pdf", width = 12, height = 6)
p2
dev.off()


# chord  plot
pathways.show <- c("IGF")
high_fertility_colors <- colors[map_int(levels(chat_list[["high fertility"]]@idents), ~ which(.x == names(colors)))]
pdf("chord plot showing cell2cell with IGF signalling focus.pdf", width = 15, height = 10)
par(mfrow = c(1, 2), xpd = TRUE)
for (i in 1:length(chat_list)) {
  if (i == 2) {
    netVisual_aggregate(chat_list[[i]], signaling = pathways.show, color.use = high_fertility_colors, layout = "circle", signaling.name = paste(pathways.show, names(chat_list)[i]), sources.use = "Luteal cells")
  } else {
    netVisual_aggregate(chat_list[[i]], signaling = pathways.show, layout = "circle", signaling.name = paste(pathways.show, names(chat_list)[i]), sources.use = "Luteal cells")

  }
}
dev.off()

netVisual_aggregate(chat_list[[1]], signaling = "AMH", layout = "circle", sources.use = "Luteal cells")


# Compare outgoing (or incoming) signaling patterns associated with each cell population
pathway_union <- union(chat_list[[1]]@netP$pathways, chat_list[[2]]@netP$pathways)

ht1 <- netAnalysis_signalingRole_heatmap(chat_list[[1]], pattern = "outgoing", signaling = c("AMH", "IGF", "EGF", "WNT"), title = names(chat_list)[1], width = 5, height = 6)
ht2 <- netAnalysis_signalingRole_heatmap(chat_list[[2]], pattern = "outgoing", signaling = c("AMH", "IGF", "EGF", "WNT"), title = names(chat_list)[2], width = 5, height = 6)
draw(ht1 + ht2, ht_gap = unit(1, "cm"), height = unit(10, "cm"))


# Identify the up-gulated and down-regulated signaling ligand-receptor pairs

# luteal -> granulosa cells and Stroma/Theca cells
p4 <- netVisual_bubble(all_chat,
  sources.use = c("Luteal cells"),
  targets.use = c("Granulosa Cells", "Stromal/Theca Cells"),
  comparison = c(1, 2),
  angle.x = 45,
  signaling = c("IGF", "EGF", "AMH", "WNT")) +
  coord_flip()

pdf("ligand and receptor pairs for luteal to other cell types .pdf", width = 6, height = 4)
p4
dev.off()

# check the communications between steroidogeic cells (Stroma A/B, theca, luteal, granulosa A/B/C) and oocytes
pathways_show <- c("IGF", "EGF", "AMH", "WNT")
plots <- map(
  pathways_show,
  function(x) {
    par(mfrow = c(1, 2), xpd = TRUE)
    ht <- list()
    for (i in 1:length(chat_list)) {
      ht[[i]] <- netVisual_heatmap(chat_list[[i]],
        signaling = x,
        color.heatmap = "Reds",
        title.name = paste(x, "signaling ", names(chat_list)[i]),
        sources.use =  c(1, 5, 6, 7, 10, 12, 13),
        targets.use = 2)
    }
    draw(ht[[1]] + ht[[2]], ht_gap = unit(0.5, "cm"))
  }
)
