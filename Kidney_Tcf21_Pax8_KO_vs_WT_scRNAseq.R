### ============================================================
### scRNA-seq Analysis: Kidney Tcf21/Pax8 KO vs WT
###
### Samples:
###   Sample 12 - WT control  (Tcf21 fl/fl,  Pax8 WT/WT)    [Cre negative]
###   Sample 14 - WT control  (Tcf21 WT/fl,  Pax8 WT/Cre)   [Cre positive control]
###   Sample 13 - KO          (Tcf21 fl/fl,  Pax8 WT/Cre)
###   Sample 15 - KO          (Tcf21 fl/fl,  Pax8 WT/Cre)
###
### Strategy: Samples 12 & 14 merged as WT; Samples 13 & 15 merged as KO
### Clustering: dims = 1:30, resolution = 0.5
### ============================================================


## Reproducibility
set.seed(42)

## ── 1. Load packages ──────────────────────────────────────────
library(Seurat)
library(patchwork)
library(tidyverse)
library(dplyr)
library(ggplot2)
library(cowplot)
library(scDblFinder)
library(SingleCellExperiment)


## ── 2. Load raw data ──────────────────────────────────────────
# Each folder should contain barcodes.tsv.gz, features.tsv.gz, matrix.mtx.gz
# from Cell Ranger v7.1.0 output

s12.counts <- Read10X(data.dir = "./raw_data/sample_12/")
s12 <- CreateSeuratObject(counts = s12.counts, project = "WT_12", min.cells = 3, min.features = 200)

s13.counts <- Read10X(data.dir = "./raw_data/sample_13/")
s13 <- CreateSeuratObject(counts = s13.counts, project = "KO_13", min.cells = 3, min.features = 200)

s14.counts <- Read10X(data.dir = "./raw_data/sample_14/")
s14 <- CreateSeuratObject(counts = s14.counts, project = "WT_14", min.cells = 3, min.features = 200)

s15.counts <- Read10X(data.dir = "./raw_data/sample_15/")
s15 <- CreateSeuratObject(counts = s15.counts, project = "KO_15", min.cells = 3, min.features = 200)


## ── 3. Calculate mitochondrial percentage ─────────────────────
# Mouse mitochondrial genes are prefixed with "mt-"
s12[["percent.mt"]] <- PercentageFeatureSet(s12, pattern = "^mt-")
s13[["percent.mt"]] <- PercentageFeatureSet(s13, pattern = "^mt-")
s14[["percent.mt"]] <- PercentageFeatureSet(s14, pattern = "^mt-")
s15[["percent.mt"]] <- PercentageFeatureSet(s15, pattern = "^mt-")


## ── 4. QC visualization (before filtering) ────────────────────
for (obj in list(s12, s13, s14, s15)) {
  print(VlnPlot(obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3))
  p1 <- FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "percent.mt")
  p2 <- FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
  print(p1 + p2)
}


## ── 5. Filter low-quality cells ───────────────────────────────
# Thresholds: nFeature_RNA 200–6000, percent.mt < 10%
s12 <- subset(s12, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 10)
s13 <- subset(s13, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 10)
s14 <- subset(s14, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 10)
s15 <- subset(s15, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 10)


## ── 6. Doublet detection and removal ──────────────────────────
remove_doublets <- function(seurat_obj) {
  sce <- as.SingleCellExperiment(seurat_obj)
  sce <- scDblFinder(sce, verbose = TRUE, nfeatures = 1000)
  seurat_obj <- AddMetaData(seurat_obj,
                            col.name = "DoubletScore",
                            metadata = sce$scDblFinder.score)
  seurat_obj <- AddMetaData(seurat_obj,
                            col.name = "DoubletClass",
                            metadata = sce$scDblFinder.class)
  seurat_obj <- subset(seurat_obj, subset = DoubletClass == "singlet")
  return(seurat_obj)
}

s12 <- remove_doublets(s12)
s13 <- remove_doublets(s13)
s14 <- remove_doublets(s14)
s15 <- remove_doublets(s15)


## ── 7. Add genotype metadata ──────────────────────────────────
s12$genotype <- "Ctrl"
s13$genotype <- "KO"
s14$genotype <- "Ctrl"
s15$genotype <- "KO"


## ── 8. Normalize and find variable features ───────────────────
sc.list <- list(s12, s13, s14, s15)
sc.list <- lapply(sc.list, function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
  return(x)
})


## ── 9. Integration ────────────────────────────────────────────
features  <- SelectIntegrationFeatures(object.list = sc.list)
sc.anchors <- FindIntegrationAnchors(object.list = sc.list, anchor.features = features)
tcf.combined <- IntegrateData(anchorset = sc.anchors)


## ── 10. Dimension reduction and clustering ────────────────────
DefaultAssay(tcf.combined) <- "integrated"

tcf.combined <- ScaleData(tcf.combined, verbose = FALSE)
tcf.combined <- RunPCA(tcf.combined, npcs = 50, verbose = FALSE)

# Elbow plot to verify PC selection
ElbowPlot(tcf.combined, ndims = 50)

# dims = 1:30 selected based on elbow plot
tcf.combined <- RunUMAP(tcf.combined, reduction = "pca", dims = 1:30)
tcf.combined <- FindNeighbors(tcf.combined, reduction = "pca", dims = 1:30)
tcf.combined <- FindClusters(tcf.combined, resolution = 0.5)


## ── 11. UMAP visualization ────────────────────────────────────
DimPlot(tcf.combined, reduction = "umap", label = TRUE, repel = TRUE)
DimPlot(tcf.combined, reduction = "umap", group.by = "orig.ident")
DimPlot(tcf.combined, reduction = "umap", split.by = "genotype")


## ── 12. Find cluster markers ──────────────────────────────────
DefaultAssay(tcf.combined) <- "RNA"
sc.markers <- FindAllMarkers(tcf.combined, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.table(sc.markers, "tcf_all_markers.txt", sep = "\t", quote = FALSE, row.names = FALSE)


## ── 13. Cell type annotation ──────────────────────────────────
tcf.combined <- RenameIdents(tcf.combined,
  '11' = "PT",
  '24' = "PEC",
  '25' = "Podocyte",
  '0'  = "TAL",
  '1'  = "MTAL",
  '2'  = "MTAL",
  '3'  = "CTAL",
  '4'  = "CTAL",
  '10' = "New_TAL",
  '21' = "TAL_Proliferating",
  '28' = "MD",
  '18' = "DTL_ATL",
  '5'  = "DCT",
  '6'  = "DCT",
  '7'  = "DCT_CNT",
  '8'  = "PC",
  '9'  = "PC",
  '13' = "PC",
  '14' = "PC",
  '17' = "ICA",
  '20' = "ICB",
  '23' = "Epi_Proliferating",
  '30' = "Uro",
  '22' = "Mesangial_Cell",
  '16' = "Pericyte",
  '26' = "Fibroblast",
  '15' = "EC",
  '12' = "Macrophage",
  '27' = "Neutrophil",
  '29' = "Dendritic_Cell",
  '19' = "T_Cell",
  '32' = "T_Proliferating",
  '31' = "B_Cell"
)

# Add cell type to metadata
tcf.combined$celltype <- Idents(tcf.combined)

# Create combined celltype_genotype label for downstream comparisons
tcf.combined$celltype.genotype <- paste(Idents(tcf.combined), tcf.combined$genotype, sep = "_")


## ── 14. Final UMAP with cell type labels ──────────────────────
DimPlot(tcf.combined, reduction = "umap", label = TRUE, repel = TRUE)


## ── 15. Save Seurat object ────────────────────────────────────
saveRDS(tcf.combined, file = "Kidney_Tcf21_KO_vs_WT_Seurat.rds")
