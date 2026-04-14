## Reproducibility
set.seed(42)

## Set data directory (change this to the folder containing your input files)
data_dir <- "."   # default: same folder as this script

## Load packages
library(Seurat)
library(patchwork)
library(tidyr)
library(dplyr)
library(ggplot2)
library(cowplot)
library(CellChat)
library("scProportionTest")
library(RColorBrewer)
library(pheatmap)
library(ggbreak)
library(presto)
library(scales)
library(ComplexHeatmap)
library(circlize)

## Load Data
tcf.combined <- readRDS("Kidney_Tcf21_KO_vs_WT_Seurat.rds")
DefaultAssay(tcf.combined) <- "RNA"
tcf.combined <- NormalizeData(tcf.combined)
Idents(tcf.combined) <- "celltype"

#----------------------------FIGURE 2----------------------------#
#Figure 2A
DimPlot(tcf.combined) +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_text(size = 30),
        legend.text = element_text(size = 30))

#Figure 2B
VlnPlot(tcf.combined, features = "Tcf21", split.by = "genotype") +
  theme(axis.text.y = element_text(size = 40),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.y = element_text(size = 40),
        axis.title.x = element_blank(),
        legend.text = element_text(size = 40),
        plot.title = element_blank())

#Figure 2C
Podo <- subset(tcf.combined, idents = "Podocyte")
VlnPlot(Podo, features = "Tcf21", split.by = "genotype") +
  theme(axis.text.y = element_text(size = 40),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.y = element_text(size = 40),
        axis.title.x = element_blank(),
        legend.text = element_text(size = 40),
        plot.title = element_blank())

Fib <- subset(tcf.combined, idents = "Fibroblast")
VlnPlot(Fib, features = "Tcf21", split.by = "genotype") +
  theme(axis.text.y = element_text(size = 40),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.y = element_text(size = 40),
        axis.title.x = element_blank(),
        legend.text = element_text(size = 40),
        plot.title = element_blank())

#Figure 2D
FeaturePlot(Podo, features = "Tcf21", split.by = "genotype") &
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_text(size = 30),
        plot.title = element_text(size = 30))

FeaturePlot(Fib, features = "Tcf21", split.by = "genotype") &
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_text(size = 30),
        plot.title = element_text(size = 30))

#Figure 2E
library("scProportionTest")
prop_test <- sc_utils(tcf.combined)
prop_test <- permutation_test(
  prop_test,
  cluster_identity = "celltype.new",   
  sample_1 = "Ctrl",
  sample_2 = "KO",                 
  sample_identity = "genotype"     
)
p <- permutation_plot(prop_test)
p +
  theme(
    axis.text = element_text(size = 20),
    axis.title.y = element_blank(),
    axis.title.x = element_text(size = 20),
    legend.text = element_text(size = 20),
    legend.title = element_blank())

#Figure 2F
DimPlot(tcf.combined, split.by = "genotype") +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_text(size = 20),
        strip.text = element_text(size = 20),
        legend.text = element_blank())

#----------------------------FIGURE 3----------------------------#
#Podocyte differentially expressed gene (DEG) analysis
#Subcluster analysis done first on podocytes to remove poor quality/contaminating cells followed by DEG analysis
Podosub1 <- subset(tcf.combined, idents = c("Podocyte"), subset = nFeature_RNA > 500 & nFeature_RNA < 6000 & percent.mt < 10)
DefaultAssay(Podosub1) <- "RNA"
Podosub1 <- NormalizeData(Podosub1)
genotypes <- unique(Podosub1$genotype)

#SET UP OBJECTS
genotype_list <- list()
for (g in genotypes) {
  genotype_list[[g]] <- subset(Podosub1, subset = genotype == g)
}

#FIND VARIABLE FEATURES IN EACH OBJECT
genotype_list <- lapply(genotype_list, function(v) { 
  v <- NormalizeData(v)
  v <- FindVariableFeatures(object = v, selection.method = "vst", nfeatures = 8000, verbose = FALSE)
})

#FIND INTEGRATION FEATURES
features <- SelectIntegrationFeatures(object.list = genotype_list)

#RUN PCA ON EACH OBJECT
genotype_list <- lapply(genotype_list, function(v) {
  v <- ScaleData(v, verbose = FALSE)
  v <- RunPCA(v, npcs = 50, verbose = FALSE)
})
p1 <- ElbowPlot(genotype_list[[1]], ndims = 50)
p2 <- ElbowPlot(genotype_list[[2]], ndims = 50)
p1 + p2 #Podosub1_ElbowPlots

#FIND ANCHORS FOR INTEGRATION
anchors <- FindIntegrationAnchors(object.list = genotype_list, dims = 1:20) 
#INTEGRATE DATASETS
Podosub1.integrated <- IntegrateData(anchorset = anchors, dims = 1:20) 

#CLUSTERING
DefaultAssay(Podosub1.integrated) <- "integrated"
Podosub1.integrated <- ScaleData(Podosub1.integrated, verbose = FALSE)
Podosub1.integrated <- RunPCA(Podosub1.integrated, npcs = 50, verbose = FALSE)
ElbowPlot(Podosub1.integrated, ndims = 50) #Podosub1.integrated_ElbowPlot
Podosub1.integrated <- RunUMAP(Podosub1.integrated, reduction = "pca", dims = 1:15)
Podosub1.integrated <- FindNeighbors(Podosub1.integrated, reduction = "pca", dims = 1:15)
Podosub1.integrated <- FindClusters(Podosub1.integrated, resolution = 0.2) 
#VISUALIZE
DimPlot(Podosub1.integrated, reduction = "umap", label = TRUE)
DimPlot(Podosub1.integrated, reduction = "umap", split.by = "genotype", label = FALSE) #Podosub1.integrated_DimPlot

#SWITCH TO RNA ASSAY
DefaultAssay(Podosub1.integrated) <- "RNA"
Podosub1.integrated <- JoinLayers(Podosub1.integrated)
Podosub1.integrated <- NormalizeData(Podosub1.integrated)

VlnPlot(Podosub1.integrated, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3) #QC check - Podosub1.integrated_QC_VlnPlot
VlnPlot(Podosub1.integrated, features = c("Akap12", "Cldn1")) #Podosub1.integrated_PECmarker_VlnPlot
VlnPlot(Podosub1.integrated, features = c("R3hdml", "Nphs1", "Wt1", "Nphs2"), ncol = 2) #Podosub1.integrated_PODOmarker_VlnPlot

saveRDS(Podosub1.integrated, file = "Podosub1.integrated.rds")
Podosub1.integrated <- readRDS("Podosub1.integrated.rds")
DefaultAssay(Podosub1.integrated) <- "RNA"
Podosub1.integrated <- NormalizeData(Podosub1.integrated)

Podo.filtered <- subset(Podosub1.integrated, idents = c("0", "1", "2")) #New object with cluster 3 filtered out because it's PECs
Podo.filtered <- NormalizeData(Podo.filtered)
VlnPlot(Podo.filtered, features = c("R3hdml"), split.by = "genotype") 
DimPlot(Podo.filtered, reduction = "umap", label = TRUE)

saveRDS(Podo.filtered, file = "Podo.filtered.rds")
Podo.filtered <- readRDS("Podo.filtered.rds")
DefaultAssay(Podo.filtered) <- "RNA"
Podo.filtered <- NormalizeData(Podo.filtered)

#DEGs used for Figure 3A
Idents(Podo.filtered) <- "genotype"
deg <- FindMarkers(Podo.filtered, ident.1 = "KO", ident.2 = "Ctrl", verbose = FALSE)
write.table(deg, "DEG_Podo.filtered_KO_vs_Ctrl.txt", sep ="\t") 

#Figure 3F
data2 <- read.csv("DN_Podo_PEA.csv", sep =",", header = TRUE, stringsAsFactors = FALSE)
data2 <- data2 %>%
  mutate(Pathway = reorder(Pathway, OddsRatio))
#Bar Plot
ggplot(data2, aes(x=reorder(Pathway,-OddsRatio), y=OddsRatio, fill=padjust))+geom_col(position="dodge", width=0.9, linewidth=0.5)+coord_flip()+scale_fill_gradient(low="blue", high="red", limit = c(1,5))+xlab("")+theme_bw()+
  theme(
    panel.grid.major = element_blank(),panel.grid.minor = element_blank(),panel.border = element_blank(),axis.line = element_line(color = "black")) + theme(
      axis.text.x = element_blank (), axis.ticks.x = element_blank(),        
      axis.text.y = element_text(size = 18, color = "black"),        
      axis.title.x = element_text(size = 20, color = "black"),      
      axis.title.y = element_text(size = 20, color = "black"),   
      legend.text = element_text(size = 14, color = "black"),       
      legend.title = element_text(size = 16, color = "black")) +  scale_x_discrete(labels = label_wrap(29))

#Figure 3G
data1 <- read.csv("UP_Podo_PEA.csv", sep =",", header = TRUE, stringsAsFactors = FALSE)
data1 <- data1 %>%
  mutate(Pathway = reorder(Pathway, OddsRatio))
#Bar Plot
ggplot(data1, aes(x=reorder(Pathway,-OddsRatio), y=OddsRatio, fill=padjust))+geom_col(position="dodge", width=0.9, linewidth=0.5)+coord_flip()+scale_fill_gradient(low="blue", high="red", limit = c(1,5))+xlab("")+theme_bw()+
  theme(
    panel.grid.major = element_blank(),panel.grid.minor = element_blank(),panel.border = element_blank(),axis.line = element_line(color = "black")) + theme(
      axis.text.x = element_blank (), axis.ticks.x = element_blank(),       
      axis.text.y = element_text(size = 18, color = "black"),        
      axis.title.x = element_text(size = 20, color = "black"),      
      axis.title.y = element_text(size = 20, color = "black"),   
      legend.text = element_text(size = 14, color = "black"),       
      legend.title = element_text(size = 16, color = "black")) +  scale_x_discrete(labels = label_wrap(29))

#----------------------------FIGURE 4----------------------------#
#DEGs used for Figure 4A
PEC <- subset(tcf.combined, idents = c("PEC"))
PEC <- NormalizeData(PEC)
Idents(PEC) <- "genotype"
deg <- FindMarkers(PEC, ident.1 = "KO", ident.2 = "Ctrl", verbose = FALSE)
write.table(deg, "DEG_PEC_KO_vs_Ctrl.txt", sep ="\t")

Mesangial <- subset(tcf.combined, idents = c("Mesangial_Cell"))
Mesangial <- NormalizeData(Mesangial)
Idents(Mesangial) <- "genotype"
deg <- FindMarkers(Mesangial, ident.1 = "KO", ident.2 = "Ctrl", verbose = FALSE)
write.table(deg, "DEG_Mesangial_KO_vs_Ctrl.txt", sep ="\t")

#SUBCLUSTER EC cluster to get DEGs for glomerular endothelial cells (GECs)
# ============================================================
# PART 1: Extract EC Subset from tcf.combined
# ============================================================

# Extract endothelial cells (adjust the cell type label to match your annotation)
ec.combined <- subset(tcf.combined, idents = "EC")

# Reset to RNA assay before re-processing
DefaultAssay(ec.combined) <- "RNA"


# ============================================================
# PART 2: Subclustering Pipeline (with integration by genotype,
#         matching the approach used for Podocyte and PEC subclustering)
# ============================================================

# Split by genotype for integration
ec_genotypes <- unique(ec.combined$genotype)
ec_list <- list()
for (g in ec_genotypes) {
  ec_list[[g]] <- subset(ec.combined, subset = genotype == g)
}

# Normalize and find variable features per genotype
ec_list <- lapply(ec_list, function(v) {
  v <- NormalizeData(v)
  v <- FindVariableFeatures(v, selection.method = "vst", nfeatures = 8000, verbose = FALSE)
})

# Select integration features
ec_features <- SelectIntegrationFeatures(object.list = ec_list)

# Scale and run PCA per genotype
ec_list <- lapply(ec_list, function(v) {
  v <- ScaleData(v, verbose = FALSE)
  v <- RunPCA(v, npcs = 50, verbose = FALSE)
})
p1 <- ElbowPlot(ec_list[[1]], ndims = 50)
p2 <- ElbowPlot(ec_list[[2]], ndims = 50)
p1 + p2 # EC_ElbowPlots

# Find anchors and integrate
ec_anchors <- FindIntegrationAnchors(object.list = ec_list, anchor.features = ec_features, dims = 1:20)
ec.combined <- IntegrateData(anchorset = ec_anchors, dims = 1:20)

# Cluster on integrated assay
DefaultAssay(ec.combined) <- "integrated"
ec.combined <- ScaleData(ec.combined, verbose = FALSE)
ec.combined <- RunPCA(ec.combined, npcs = 30, verbose = FALSE)

# Inspect PCA
VizDimLoadings(ec.combined, dims = 1:2, reduction = "pca")
DimPlot(ec.combined, reduction = "pca")
ElbowPlot(ec.combined, ndims = 30)

# JackStraw to assess significance of PCs
ec.combined <- JackStraw(ec.combined, num.replicate = 100)
ec.combined <- ScoreJackStraw(ec.combined, dims = 1:20)
JackStrawPlot(ec.combined, dims = 1:20)

# Use top 15 PCs for UMAP and clustering
ec.combined <- RunUMAP(ec.combined, reduction = "pca", dims = 1:15)
ec.combined <- FindNeighbors(ec.combined, reduction = "pca", dims = 1:15)
ec.combined <- FindClusters(ec.combined, resolution = 0.5)

# Check number of clusters
table(Idents(ec.combined))   # should give 8 subclusters (0–7)

# UMAP colored by subcluster
DimPlot(ec.combined, reduction = "umap", label = TRUE, pt.size = 0.5) +
  ggtitle("EC Subclusters")

# UMAP split by genotype (WT vs KO)
DimPlot(ec.combined, reduction = "umap", split.by = "genotype",
        label = TRUE, pt.size = 0.5) +
  ggtitle("EC Subclusters by Genotype")


# ============================================================
# PART 3: GEC Marker Validation (Cluster 0 = GEC)
# ============================================================

# Visualize canonical GEC markers: Plat and Pi16
FeaturePlot(ec.combined, features = c("Plat", "Pi16"),
            reduction = "umap", cols = c("lightgrey", "red"))

VlnPlot(ec.combined, features = c("Plat", "Pi16"),
        pt.size = 0, group.by = "seurat_clusters")

DotPlot(ec.combined, features = c("Plat", "Pi16"),
        group.by = "seurat_clusters") +
  RotatedAxis()

# Label cluster 0 as GEC
ec.combined <- RenameIdents(ec.combined, "0" = "GEC")

# Optional: re-plot UMAP with GEC labeled
DimPlot(ec.combined, reduction = "umap", label = TRUE, pt.size = 0.5) +
  ggtitle("EC Subclusters (Cluster 0 = GEC)")

# Switch to RNA assay for DEG analysis (matching Podo/PEC workflow)
DefaultAssay(ec.combined) <- "RNA"
ec.combined <- JoinLayers(ec.combined)
ec.combined <- NormalizeData(ec.combined)


# ============================================================
# PART 4: Differential Expression — KO vs WT
# ============================================================

# --- 4.1 DE across ALL EC subclusters combined ---
Idents(ec.combined) <- "genotype"   # switch identity to genotype

de_all_EC <- FindMarkers(
  ec.combined,
  ident.1      = "KO",
  ident.2      = "Ctrl",
  test.use     = "wilcox",
  logfc.threshold = 0.25,
  min.pct      = 0.1,
  verbose      = FALSE
)
de_all_EC <- de_all_EC[order(de_all_EC$avg_log2FC, decreasing = TRUE), ]
write.csv(de_all_EC, "DE_KO_vs_WT_allEC.csv", quote = FALSE)

head(de_all_EC, 20)


# --- 4.2 DE within GEC (Cluster 0) only: KO vs WT ---
Idents(ec.combined) <- "seurat_clusters"   # switch back to subcluster identity

de_GEC <- FindMarkers(
  ec.combined,
  ident.1      = "KO",
  ident.2      = "Ctrl",
  group.by     = "genotype",
  subset.ident = "0",             # cluster 0 = GEC
  test.use     = "wilcox",
  logfc.threshold = 0.25,
  min.pct      = 0.1,
  verbose      = FALSE
)
de_GEC <- de_GEC[order(de_GEC$avg_log2FC, decreasing = TRUE), ]
write.csv(de_GEC, "DE_KO_vs_WT_GEC_cluster0.csv", quote = FALSE)

head(de_GEC, 20)


#SUBCLUSTER analysis of parietal epithelial cells (PECs)
PECsub1 <- subset(tcf.combined, idents = c("PEC"), subset = nFeature_RNA > 500 & nFeature_RNA < 6000 & percent.mt < 10)
DefaultAssay(PECsub1) <- "RNA"
PECsub1 <- NormalizeData(PECsub1)
genotypes <- unique(PECsub1$genotype)

#SET UP OBJECTS
genotype_list <- list()
for (g in genotypes) {
  genotype_list[[g]] <- subset(PECsub1, subset = genotype == g)
}

#NORMALIZE AND IDENTIFY VARIABLE FEATURES FOR EACH DATASET INDEPENDENTLY
genotype_list <- lapply(genotype_list, function(v) { 
  v <- NormalizeData(v)
  v <- FindVariableFeatures(object = v, selection.method = "vst", nfeatures = 8000, verbose = FALSE)
})

#SELECT FEATURES THAT ARE REPEATEDLY VARIABLE ACROSS DATASETS FOR INTEGRATION
features <- SelectIntegrationFeatures(object.list = genotype_list)

#RUN PCA ON EACH OBJECT
genotype_list <- lapply(genotype_list, function(v) {
  v <- ScaleData(v, verbose = FALSE)
  v <- RunPCA(v, npcs = 50, verbose = FALSE)
})
p1 <- ElbowPlot(genotype_list[[1]], ndims = 50)
p2 <- ElbowPlot(genotype_list[[2]], ndims = 50)
p1 + p2 #PECsub1_ElbowPlots

#FIND ANCHORS FOR INTEGRATION
anchors <- FindIntegrationAnchors(object.list = genotype_list, anchor.features = features, dims = 1:20) 
#INTEGRATE DATASETS
PECsub1.integrated <- IntegrateData(anchorset = anchors, dims = 1:20) 

#CLUSTERING
DefaultAssay(PECsub1.integrated) <- "integrated"
PECsub1.integrated <- ScaleData(PECsub1.integrated, verbose = FALSE)
PECsub1.integrated <- RunPCA(PECsub1.integrated, npcs = 50, verbose = FALSE)
ElbowPlot(PECsub1.integrated, ndims = 50) #PECsub1.integrated_ElbowPlot
PECsub1.integrated <- RunUMAP(PECsub1.integrated, reduction = "pca", dims = 1:15)
PECsub1.integrated <- FindNeighbors(PECsub1.integrated, reduction = "pca", dims = 1:15)
PECsub1.integrated <- FindClusters(PECsub1.integrated, resolution = 0.4) #Res 0.5 creates too many separate clusters
#VISUALIZE
DimPlot(PECsub1.integrated, reduction = "umap", label = TRUE)
DimPlot(PECsub1.integrated, reduction = "umap", split.by = "genotype", label = FALSE) #PECsub1.integrated_DimPlot

#SWITCH TO RNA ASSAY
DefaultAssay(PECsub1.integrated) <- "RNA"
PECsub1.integrated <- JoinLayers(PECsub1.integrated)
PECsub1.integrated <- NormalizeData(PECsub1.integrated)

#QC check
VlnPlot(PECsub1.integrated, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3) #PECsub1.integrated_QC_VlnPlot

saveRDS(PECsub1.integrated, file = "PECsub1.integrated.rds")
PECsub1.integrated <- readRDS("PECsub1.integrated.rds")

#FIND MARKERS
PECsub1.markers <- FindAllMarkers(PECsub1.integrated, only.pos = TRUE)
PECsub1.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1)
write.table(PECsub1.markers, "PECsub1_markers.txt", sep ="\t")

#Look at PEC marker expression - cluster 4 has very low PEC marker expression and very few unique markers
VlnPlot(PECsub1.integrated, features = c("Cldn1", "Akap12", "Pax2", "Pax8"), ncol = 4) #PECsub1.integrated_PECmarker_VlnPlot

#New object with Cluster 4 filtered out as it has very few markers and does not express PEC markers
PEC.filtered <- subset(PECsub1.integrated, idents = c("0", "1", "2", "3")) 
PEC.filtered <- NormalizeData(PEC.filtered)

saveRDS(PEC.filtered, file = "PEC.filtered.rds")
PEC.filtered <- readRDS("PEC.filtered.rds")

#Figure 4B
DimPlot(PEC.filtered, reduction = "umap", label = FALSE, split.by = "genotype") +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    legend.title = element_text(size = 30),
    legend.text = element_text(size = 30),
    axis.title.x = element_text(size = 30),
    axis.title.y = element_text(size = 30),
    strip.text = element_text(size = 30)
  )

#Figure 4C
VlnPlot(PEC.filtered, features = c("Sox9", "Cd9", "Cd44"), ncol = 1, split.by = "genotype") &
  theme(
    axis.text.x = element_text(size = 30),
    axis.text.y = element_text(size = 30),
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 30),
    legend.text = element_text(size = 30),
    plot.title = element_text(size = 30)
  )

#FIND MARKERS
PEC.filtered.markers <- FindAllMarkers(PEC.filtered, only.pos = TRUE)
PEC.filtered.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1)
write.table(PEC.filtered.markers, "PEC.filtered.markers.txt", sep ="\t")

#FIGURE 4G - MSigDB Hallmark Pathways enriched in markers of PEC0 subcluster
data1 <- read.csv("PEC0_PEA.csv", sep =",", header = TRUE, stringsAsFactors = FALSE)
data1 <- data1 %>%
  mutate(Pathway = reorder(Pathway, OddsRatio))
#Bar Plot
ggplot(data1, aes(x=reorder(Pathway,-OddsRatio), y=OddsRatio, fill=padjust))+geom_col(position="dodge", width=0.9, linewidth=0.5)+coord_flip()+scale_fill_gradient(low="blue", high="red", limit = c(3,10))+xlab("")+theme_bw()+
  theme(
    panel.grid.major = element_blank(),panel.grid.minor = element_blank(),panel.border = element_blank(),axis.line = element_line(color = "black")) + theme(
      axis.text.x = element_blank(), axis.ticks.x = element_blank(),        
      axis.text.y = element_text(size = 18, color = "black"),        
      axis.title.x = element_text(size = 20, color = "black"),      
      axis.title.y = element_text(size = 20, color = "black"),   
      legend.text = element_text(size = 14, color = "black"),       
      legend.title = element_text(size = 16, color = "black")) +  scale_x_discrete(labels = label_wrap(20))

#FIGURE 4H - MSigDB Hallmark Pathways enriched in markers of PEC3 subcluster
data2 <- read.csv("PEC3_PEA.csv", sep =",", header = TRUE, stringsAsFactors = FALSE)
data2 <- data2 %>%
  mutate(Pathway = reorder(Pathway, OddsRatio))
#Bar Plot
ggplot(data2, aes(x=reorder(Pathway,-OddsRatio), y=OddsRatio, fill=padjust))+geom_col(position="dodge", width=0.9, linewidth=0.5)+coord_flip()+scale_fill_gradient(low="blue", high="red", limit = c(1,35))+xlab("")+theme_bw()+
  theme(
    panel.grid.major = element_blank(),panel.grid.minor = element_blank(),panel.border = element_blank(),axis.line = element_line(color = "black")) + theme(
      axis.text.x = element_blank(), axis.ticks.x = element_blank(),        
      axis.text.y = element_text(size = 18, color = "black"),        
      axis.title.x = element_text(size = 20, color = "black"),      
      axis.title.y = element_text(size = 20, color = "black"),   
      legend.text = element_text(size = 14, color = "black"),       
      legend.title = element_text(size = 16, color = "black")) +  scale_x_discrete(labels = label_wrap(18))

#----------------------------FIGURE 5----------------------------#
#Figure 5A
all_TAL <- subset(tcf.combined, idents = c("New_TAL", "TAL", "CTAL", "MTAL", "TAL_Proliferating"))
FeaturePlot(all_TAL, features = c("Slc12a1", "Umod", "Krt19"), split.by = "genotype") &
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_text(size = 30),
        plot.title = element_text(size = 30))

VlnPlot(all_TAL, features = "Krt19", pt.size = 0) + 
  theme(
    plot.title = element_text(size = 20),   
    axis.title = element_text(size = 20),   
    axis.text.y = element_text(size = 20),   
    legend.text = element_text(size = 20),  
    axis.text.x = element_text(angle = 0, size = 20, hjust = 0.5) 
  )

#Figure 5D
DEGs <- FindMarkers(tcf.combined, ident.1 = c("New_TAL"), ident.2 = c("CTAL", "MTAL", "TAL", "TAL_Proliferating"), min.pct = 0.25)
write.table(DEGs, "DEG_newTAL_vs_allTAL.txt", sep ="\t")

#MSigDB Hallmark pathways enriched in genes upregulated in newTAL vs. remaining TAL clusters
data1 <- read.csv("newTAL_UP_PEA.csv", sep =",", header = TRUE, stringsAsFactors = FALSE)
data1 <- data1 %>%
  mutate(Pathway = reorder(Pathway, OddsRatio))
#Bar Plot
ggplot(data1, aes(x=reorder(Pathway,-OddsRatio), y=OddsRatio, fill=padjust))+geom_col(position="dodge", width=0.9, linewidth=0.5)+coord_flip()+scale_fill_gradient(low="blue", high="red", limit = c(1,35))+xlab("")+theme_bw()+
  theme(
    panel.grid.major = element_blank(),panel.grid.minor = element_blank(),panel.border = element_blank(),axis.line = element_line(color = "black")) + theme(
      axis.text.x = element_blank(), axis.ticks.x = element_blank(),        
      axis.text.y = element_text(size = 18, color = "black"),        
      axis.title.x = element_text(size = 20, color = "black"),      
      axis.title.y = element_text(size = 20, color = "black"),   
      legend.text = element_text(size = 14, color = "black"),       
      legend.title = element_text(size = 16, color = "black")) +  scale_x_discrete(labels = label_wrap(25))

#Figure 5E - MODULE SCORE and HEATMAP for TAL (using Favire et al TALnew markers)
TALnew <- c("Kcnh1", "Clu", "Dcdc2a", "Gm32461", "Cp", "Rerg", "Adamts1", "Runx1", "Mapk4", "Ncam1", "Creb5", "Ifitm10", "2610307P16Rik", "Ctnnd2", "Plce1", "Thsd7a", "Frmpd4", "Vegfc", "Osmr", "Spns2", "Rcan2", "Trpm6", "Adamts16", "Prickle2", "Them7", "Samd5", "Bnc2", "Spp1", "Mcc", "Pea15a", "Hnf4g", "Col4a1", "Gramd1b", "Atp11a", "Samd4", "Sdk1", "Nfkbiz", "Srgap1", "Kcnc2", "Naaladl2", "Col18a1", "Sbno2", "Cdh3", "Tacc2", "Airn", "Sh3d19", "Sema3c", "Dleu2", "Tsc22d1", "Dysf", "Il34", "Map3k1", "Cadps2", "Sorbs2", "Rbms3", "Maml3", "Kctd1")
tcf.combined <- AddModuleScore(tcf.combined, features = list(TALnew), name="TALnew")
all_TAL <- subset(tcf.combined, idents = c("New_TAL", "TAL", "CTAL", "MTAL", "TAL_Proliferating"))
FeaturePlot(all_TAL, features = "TALnew1", label = FALSE, repel = TRUE) + scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu"))) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 20),
    axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 20),
    plot.title = element_text(size = 20)
  )

#----------------------------SUPPLEMENTAL FIGURE 1----------------------------#
#Supplemental Figure 1B
marker_genes <- c("Slc34a1", "Lrp2", "Pck1", "Cp", "Cldn1", "Akap12", "Wt1", "Nphs1", "Nphs2", "Slc12a1", "Umod", "Ptger3", "Gabrp", "Wnt10a", "Rerg", "Krt19", "Nos1", "Thsd4", "Tshz2", "Bst1", "Slc12a3", "Trpm6", "Calb1", "Scnn1b", "Scnn1g", "Kit", "Aqp6", "Slc26a4", "Hmx2", "Mki67", "Cenpf", "Top2a", "Upk1b", "Upk3a", "Pdgfrb", "Serpine2", "Myh11", "Pdgfra", "Lama2", "Col15a1", "Flt1", "Cdh5", "Ctss", "Fcer1g", "S100a8", "S100a9", "Clec9a", "Itgae", "Itl", "Cd247", "Cd79a", "Cd79b")
dot_plot <- DotPlot(tcf.combined, features = marker_genes, group.by = "celltype.new") + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 18), axis.text.y = element_text(size = 18), axis.title.x = element_blank(), axis.title.y = element_blank()) + scale_color_viridis_c(direction = -1) + coord_flip()
dot_plot

#----------------------------SUPPLEMENTAL FIGURE 2----------------------------#
#Supplemental Figure 2C - Collagen related genes in podocytes
Podo.filtered <- ScaleData(Podo.filtered, features = c("Plod2", "Sod3", "Ccdc80", "Cxcl12", "Pkm", "Fras1", "Angptl7", "Timp3", "Ctsh", "Ccn2", "Fgfr2", "Cdon", "S100a10", "Ctsb", "Colgalt2", "Col1a2", "Pxdn", "Cyp1b1", "Loxl2", "Pcolce", "Col18a1"))
cells_ordered <- Cells(Podo.filtered)[order(Idents(Podo.filtered))]
DoHeatmap(Podo.filtered,
          features = c("Colgalt2", "Col1a2", "Pxdn", "Cyp1b1", "Loxl2", "Pcolce", "Col18a1", "Plod2", "Sod3", "Ccdc80", "Cxcl12", "Pkm", "Fras1", "Angptl7", "Timp3", "Ctsh", "Ccn2", "Fgfr2", "Cdon", "S100a10", "Ctsb"),
          cells = cells_ordered,
          group.by = "genotype") +
  scale_fill_gradientn(colors = c("purple", "black", "yellow")) +   
  theme(axis.text.y = element_text(size = 20, color = "black"),
        strip.text = element_text(size = 20, color = "black"),
        legend.title = element_text(size = 20, color = "black"),
        legend.text = element_text(size = 20, color = "black"))

#Supplemental Figure 2D - EMT related genes in podocytes
Podo.filtered <- ScaleData(Podo.filtered, features = c("Tgfbr3", "Col1a2", "Itga2", "Gpc1", "Cdh11", "Pcolce", "Fstl1", "Loxl2", "Cxcl12", "Gadd45b", "Tnfrsf12a", "Cald1", "Spp1", "Timp3", "Gas1", "Plod2", "Ccn2", "Vim", "Ccn1", "Mylk"))
cells_ordered <- Cells(Podo.filtered)[order(Idents(Podo.filtered))]
DoHeatmap(Podo.filtered,
          features = c("Tgfbr3", "Col1a2", "Itga2", "Gpc1", "Cdh11", "Pcolce", "Fstl1", "Loxl2", "Cxcl12", "Gadd45b", "Tnfrsf12a", "Cald1", "Spp1", "Timp3", "Gas1", "Plod2", "Ccn2", "Vim", "Ccn1", "Mylk"),
          cells = cells_ordered,
          group.by = "genotype") +
  scale_fill_gradientn(colors = c("purple", "black", "yellow")) +   
  theme(axis.text.y = element_text(size = 20, color = "black"),
        strip.text = element_text(size = 20, color = "black"),
        legend.title = element_text(size = 20, color = "black"),
        legend.text = element_text(size = 20, color = "black"))

#----------------------------SUPPLEMENTAL FIGURE 4----------------------------#
#Supplemental Figure 4A
all_TAL <- subset(tcf.combined, idents = c("New_TAL", "TAL", "CTAL", "MTAL", "TAL_Proliferating"))
VlnPlot(all_TAL, features = "Tcf21", split.by = "genotype") +
  theme(axis.text.y = element_text(size = 20),
        axis.text.x = element_text(angle = 315, size = 20, hjust = 0),
        axis.title.y = element_text(size = 30),
        axis.title.x = element_blank(),
        legend.text = element_text(size = 30),
        plot.title = element_blank())

#Supplemental Figure 4B
G1_to_S <- read.table(file.path(data_dir, "G1_to_S.txt"), quote="\"", comment.char="")
G1_to_S <- G1_to_S$V1

#Violin plot of G1 to S score in all TAL clusters
all_TAL <- AddModuleScore(all_TAL, features = list(G1_to_S), name="G1_to_S")
VlnPlot(all_TAL, features = "G1_to_S1", pt.size = 0) + 
  theme(
    plot.title = element_blank(),    # Main plot title (e.g., "Krt19")
    axis.title.x = element_blank(),    # X and Y axis titles
    axis.text.y = element_text(size = 30),   # Y-axis labels (numbers)
    legend.text = element_blank(),   # Legend text
    legend.title = element_blank(),  # Legend title
    axis.text.x = element_text(angle = 0, size = 30, hjust = 0.5) # X-axis labels
  )

#Heatmap of G1 to S genes in all TAL clusters
my_colors <- colorRampPalette(c("purple", "black", "yellow"))(100)
A2 <- G1_to_S
X_A2 <- AverageExpression(all_TAL, group.by = c("ident"), return.seurat = F)
exprs.A2 <- as.data.frame(X_A2$RNA)
exprs.A2 <- exprs.A2 %>%
  filter(rowSums(. != 0) > 0)
exprs.A2 <- exprs.A2 %>%
  mutate(gene = rownames(exprs.A2))
exprs.filtered.A2 <- exprs.A2 %>%
  filter(gene %in% A2)
exprs.filtered.A2 <- exprs.filtered.A2 %>%
  dplyr::select(-gene)
# Ensure the matrix is numeric and scaled
mat_scaled <- t(scale(t(as.matrix(exprs.filtered.A2))))
col_max <- max(abs(mat_scaled), na.rm = TRUE)
col_breaks <- c(-col_max, 0, col_max)
col_fun <- colorRamp2(col_breaks, c("purple", "black", "yellow"))
# Create the heatmap with ComplexHeatmap, placing row labels on the left
A2.heatmap_complex <- Heatmap(
  mat_scaled,
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE, # This controls showing them
  row_names_side = "left", # <- moves gene names to the left
  row_names_gp = gpar(fontsize = 6), # Font size for row names
  column_names_gp = gpar(fontsize = 20), # Example font size for column names
  height = unit(nrow(mat_scaled) * 4, "pt"),
  width = unit(ncol(mat_scaled) * 30, "pt")
)
#Plot heatmap
A2.heatmap_complex

#Supplemental Figure 4C
G2_to_M <- read.table(file.path(data_dir, "G2_to_M.txt"), quote="\"", comment.char="")
G2_to_M <- G2_to_M$V1

#Violin plot of G2 to M score in all TAL clusters
all_TAL <- AddModuleScore(all_TAL, features = list(G2_to_M), name="G2_to_M")
VlnPlot(all_TAL, features = "G2_to_M1", pt.size = 0) + 
  theme(
    plot.title = element_blank(),    # Main plot title (e.g., "Krt19")
    axis.title.x = element_blank(),    # X and Y axis titles
    axis.text.y = element_text(size = 30),   # Y-axis labels (numbers)
    legend.text = element_blank(),   # Legend text
    legend.title = element_blank(),  # Legend title
    axis.text.x = element_text(angle = 0, size = 30, hjust = 0.5) # X-axis labels
  )

#Heatmap of G2 to M genes in all TAL clusters
my_colors <- colorRampPalette(c("purple", "black", "yellow"))(100)
A3 <- G2_to_M
X_A3 <- AverageExpression(all_TAL, group.by = c("ident"), return.seurat = F)
exprs.A3 <- as.data.frame(X_A3$RNA)
exprs.A3 <- exprs.A3 %>%
  filter(rowSums(. != 0) > 0)
exprs.A3 <- exprs.A3 %>%
  mutate(gene = rownames(exprs.A3))
exprs.filtered.A3 <- exprs.A3 %>%
  filter(gene %in% A3)
exprs.filtered.A3 <- exprs.filtered.A3 %>%
  dplyr::select(-gene)
# Ensure the matrix is numeric and scaled
mat_scaled <- t(scale(t(as.matrix(exprs.filtered.A3))))
col_max <- max(abs(mat_scaled), na.rm = TRUE)
col_breaks <- c(-col_max, 0, col_max)
col_fun <- colorRamp2(col_breaks, c("purple", "black", "yellow"))
# Create the heatmap with ComplexHeatmap, placing row labels on the left
A3.heatmap_complex <- Heatmap(
  mat_scaled,
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE, # This controls showing them
  row_names_side = "left", # <- moves gene names to the left
  row_names_gp = gpar(fontsize = 6), # Font size for row names
  column_names_gp = gpar(fontsize = 20), # Example font size for column names
  height = unit(nrow(mat_scaled) * 4, "pt"),
  width = unit(ncol(mat_scaled) * 30, "pt")
)
#Plot heatmap
A3.heatmap_complex

#----------------------------SUPPLEMENTAL FIGURE 5----------------------------#
#Supplemental Figure 5A
my_colors <- colorRampPalette(c("purple", "black", "yellow"))(100)
A1 <- c("Kcnh1", "Clu", "Dcdc2a", "Gm32461", "Cp", "Rerg", "Adamts1", "Runx1", "Mapk4", "Ncam1", "Creb5", "Ifitm10", "2610307P16Rik", "Ctnnd2", "Plce1", "Thsd7a", "Frmpd4", "Vegfc", "Osmr", "Spns2", "Rcan2", "Trpm6", "Adamts16", "Prickle2", "Them7", "Samd5", "Bnc2", "Spp1", "Mcc", "Pea15a", "Hnf4g", "Col4a1", "Gramd1b", "Atp11a", "Samd4", "Sdk1", "Nfkbiz", "Srgap1", "Kcnc2", "Naaladl2", "Col18a1", "Sbno2", "Cdh3", "Tacc2", "Airn", "Sh3d19", "Sema3c", "Dleu2", "Tsc22d1", "Dysf", "Il34", "Map3k1", "Cadps2", "Sorbs2", "Rbms3", "Maml3", "Kctd1")
X_A1 <- AverageExpression(all_TAL, group.by = c("ident"), return.seurat = F)
exprs.A1 <- as.data.frame(X_A1$RNA)
exprs.A1 <- exprs.A1 %>%
  filter(rowSums(. != 0) > 0)
exprs.A1 <- exprs.A1 %>%
  mutate(gene = rownames(exprs.A1))
exprs.filtered.A1 <- exprs.A1 %>%
  filter(gene %in% A1)
exprs.filtered.A1 <- exprs.filtered.A1 %>%
  dplyr::select(-gene)
# Ensure the matrix is numeric and scaled
mat_scaled <- t(scale(t(as.matrix(exprs.filtered.A1))))
col_max <- max(abs(mat_scaled), na.rm = TRUE)
col_breaks <- c(-col_max, 0, col_max)
col_fun <- colorRamp2(col_breaks, c("purple", "black", "yellow"))
# Create the heatmap with ComplexHeatmap, placing row labels on the left
A1.heatmap_complex <- Heatmap(
  mat_scaled,
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE, # This controls showing them
  row_names_side = "left", # <- moves gene names to the left
  row_names_gp = gpar(fontsize = 10), # Font size for row names
  column_names_gp = gpar(fontsize = 10), # Example font size for column names
  height = unit(nrow(mat_scaled) * 8, "pt"),
  width = unit(ncol(mat_scaled) * 20, "pt")
)
#Plot heatmap
A1.heatmap_complex

#----------------------------SUPPLEMENTAL FIGURE 6----------------------------#
cellchat.KO <- readRDS("cellchat_tcf21.ko_new.rds")

#Supplemental Figure 6A - Heatmap for Tcf21-KO CellChat dataset
count <- netVisual_heatmap(cellchat.KO, measure = "count", sources.use = (1:27), targets.use = (1:27)) #number of interactions
strength <- netVisual_heatmap(cellchat.KO, measure = "weight", sources.use = (1:27), targets.use = (1:27)) #interaction strength

#Supplemental Figure 6B
netVisual_chord_gene(cellchat.KO, sources.use = c(20), targets.use = c(4:8), signaling = c("TGFb"),legend.pos.x = 8, lab.cex = 1.3, small.gap = 7, big.gap = 20)

#Supplemental Figure 6C
netVisual_chord_gene(cellchat.KO, sources.use = c(4:8), targets.use = c(20), signaling = c("WNT", "NOTCH", "JAM", "EDN", "SEMA6", "PROS", "EPHB"),legend.pos.x = 8, lab.cex = 1.3, small.gap = 7, big.gap = 20)