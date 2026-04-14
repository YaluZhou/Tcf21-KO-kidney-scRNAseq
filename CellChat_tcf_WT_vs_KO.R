library(CellChat)
library(patchwork)
library(ComplexHeatmap)
library(Seurat)

## Reproducibility
set.seed(42)

# ============================================================
# Load Seurat object (required before running any section below)
# ============================================================
tcf.combined <- readRDS("Kidney_Tcf21_KO_vs_WT_Seurat.rds")
DefaultAssay(tcf.combined) <- "RNA"
Idents(tcf.combined) <- "celltype"

# ============================================================
# PART 1: Create CellChat Objects (run separately for WT & KO)
# ============================================================

# --- Helper function: build one CellChat object from a Seurat subset ---
build_cellchat <- function(seurat_obj, db = CellChatDB.mouse, ppi = PPI.mouse) {
  data.input <- GetAssayData(seurat_obj, assay = "RNA", layer = "data")
  labels     <- Idents(seurat_obj)
  meta       <- data.frame(group = labels, row.names = names(labels))

  cc <- createCellChat(object = data.input, meta = meta, group.by = "group")
  cc <- addMeta(cc, meta = meta)
  cc <- setIdent(cc, ident.use = "group")

  cc@DB <- db

  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- projectData(cc, ppi)

  cc <- computeCommunProb(cc)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  cc <- netAnalysis_computeCentrality(cc, slot.name = "netP")

  return(cc)
}

# --- Split Seurat object by genotype and build CellChat objects ---
cellchat.WT <- build_cellchat(subset(tcf.combined, subset = genotype == "WT"))
cellchat.KO <- build_cellchat(subset(tcf.combined, subset = genotype == "KO"))

saveRDS(cellchat.WT, file = "cellchat_WT.rds")
saveRDS(cellchat.KO, file = "cellchat_KO.rds")

# Export all inferred L-R interactions as table
write.table(subsetCommunication(cellchat.WT), "cellchat_WT_LR_interactions.txt", sep = "\t", quote = FALSE)
write.table(subsetCommunication(cellchat.KO), "cellchat_KO_LR_interactions.txt", sep = "\t", quote = FALSE)


# ============================================================
# PART 2: Single-object Visualization (WT & KO separately)
# ============================================================

visualize_single <- function(cc, label = "WT") {

  groupSize <- as.numeric(table(cc@idents))

  # -- Circle plots: overall interactions --
  par(mfrow = c(1, 2), xpd = TRUE)
  netVisual_circle(cc@net$count,  vertex.weight = groupSize, weight.scale = TRUE,
                   label.edge = FALSE, title.name = paste(label, "- Number of interactions"))
  netVisual_circle(cc@net$weight, vertex.weight = groupSize, weight.scale = TRUE,
                   label.edge = FALSE, title.name = paste(label, "- Interaction strength"))

  # -- Per cell-type outgoing signaling --
  mat <- cc@net$weight
  n   <- nrow(mat)
  ncols_plot <- min(4, n)
  nrows_plot <- ceiling(n / ncols_plot)
  par(mfrow = c(nrows_plot, ncols_plot), xpd = TRUE)
  for (i in 1:n) {
    mat2        <- matrix(0, nrow = n, ncol = n, dimnames = dimnames(mat))
    mat2[i, ]   <- mat[i, ]
    netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = TRUE,
                     edge.weight.max = max(mat), title.name = rownames(mat)[i])
  }
}

visualize_single(cellchat.WT, label = "WT")
visualize_single(cellchat.KO, label = "KO")


# ============================================================
# PART 3: Merge & Comparative Analysis (WT vs KO)
# ============================================================

# --- Load saved objects if starting fresh ---
# cellchat.WT <- readRDS("cellchat_WT.rds")
# cellchat.KO <- readRDS("cellchat_KO.rds")

object.list <- list(WT = cellchat.WT, KO = cellchat.KO)
# NOTE: Do NOT run mergeCellChat here. Because KO contains a new cell type,
# liftCellChat must be run first (see PART 4). The merge is performed there.
# cellchat <- mergeCellChat(object.list, add.names = names(object.list))


# -- 3.1 Total interactions & strength --
gg1 <- compareInteractions(cellchat, show.legend = FALSE, group = c(1, 2))
gg2 <- compareInteractions(cellchat, show.legend = FALSE, group = c(1, 2), measure = "weight")
gg1 + gg2

# -- 3.2 Differential interactions: circle plots --
par(mfrow = c(1, 2), xpd = TRUE)
netVisual_diffInteraction(cellchat, weight.scale = TRUE)
netVisual_diffInteraction(cellchat, weight.scale = TRUE, measure = "weight")

# -- 3.3 Differential interactions: heatmaps --
gg1 <- netVisual_heatmap(cellchat)
gg2 <- netVisual_heatmap(cellchat, measure = "weight")
gg1 + gg2

# -- 3.4 Per-condition circle plots (normalized edge weights) --
weight.max <- getMaxWeight(object.list, attribute = c("idents", "count"))
par(mfrow = c(1, 2), xpd = TRUE)
for (i in seq_along(object.list)) {
  netVisual_circle(object.list[[i]]@net$count,
                   weight.scale = TRUE, label.edge = FALSE,
                   edge.weight.max = weight.max[2], edge.width.max = 12,
                   title.name = paste0("Number of interactions - ", names(object.list)[i]))
}

# -- 3.5 Signaling role scatter (sources vs targets in 2D) --
num.link     <- sapply(object.list, function(x) rowSums(x@net$count) + colSums(x@net$count) - diag(x@net$count))
weight.MinMax <- c(min(num.link), max(num.link))
gg <- lapply(seq_along(object.list), function(i) {
  netAnalysis_signalingRole_scatter(object.list[[i]],
                                    title = names(object.list)[i],
                                    weight.MinMax = weight.MinMax)
})
patchwork::wrap_plots(plots = gg)

# -- 3.6 Information flow comparison (pathway-level) --
gg1 <- rankNet(cellchat, mode = "comparison", stacked = TRUE,  do.stat = TRUE)
gg2 <- rankNet(cellchat, mode = "comparison", stacked = FALSE, do.stat = TRUE)
gg1 + gg2

# -- 3.7 Outgoing & incoming signaling role heatmaps --
pathway.union <- union(object.list[[1]]@netP$pathways, object.list[[2]]@netP$pathways)

ht1 <- netAnalysis_signalingRole_heatmap(object.list[[1]], pattern = "outgoing",
                                          signaling = pathway.union,
                                          title = names(object.list)[1], width = 10, height = 16)
ht2 <- netAnalysis_signalingRole_heatmap(object.list[[2]], pattern = "outgoing",
                                          signaling = pathway.union,
                                          title = names(object.list)[2], width = 10, height = 16)
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))

ht1 <- netAnalysis_signalingRole_heatmap(object.list[[1]], pattern = "incoming",
                                          signaling = pathway.union,
                                          title = names(object.list)[1], width = 10, height = 18,
                                          color.heatmap = "GnBu")
ht2 <- netAnalysis_signalingRole_heatmap(object.list[[2]], pattern = "incoming",
                                          signaling = pathway.union,
                                          title = names(object.list)[2], width = 10, height = 18,
                                          color.heatmap = "GnBu")
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))

# -- 3.8 Bubble plot: all L-R pairs WT vs KO (adjust sources/targets as needed) --
netVisual_bubble(cellchat,
                 comparison = c(1, 2),
                 angle.x    = 45,
                 remove.isolate = FALSE)

# -- 3.9 Set factor level for gene expression split plots --
cellchat@meta$datasets <- factor(cellchat@meta$datasets, levels = c("WT", "KO"))


# ============================================================
# PART 4: Lift up (only needed if WT & KO have different cell types)
# ============================================================

# The KO dataset contains a new cell type not present in Ctrl.
# liftCellChat is therefore required to unify cell type compositions before merging.
# Run this block BEFORE the merge in PART 3.

group.new   <- levels(cellchat.WT@idents)   # use Ctrl cell types as reference
cellchat.KO <- liftCellChat(cellchat.KO, group.new)

# Re-run the merge with lifted KO object
object.list <- list(WT = cellchat.WT, KO = cellchat.KO)
cellchat    <- mergeCellChat(object.list, add.names = names(object.list), cell.prefix = TRUE)
