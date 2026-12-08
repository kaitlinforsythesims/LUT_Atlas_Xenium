---
title: "LUT_Atlas_Xenium"
---

#### SCRIPT_1 ####

# Purpose: Join multiple LUT atlas slides per organ type, initial object prep
# Next: Batch correction


#Import packages
library(Seurat)
library(future)
options(future.globals.maxSize = 50 * 1024^3)
plan(sequential)
library(ggplot2)
library(arrow)
library(sf)
library(cowplot)
library(grid)
library(UCell)
library(patchwork)
library(dplyr)
library(tibble)
library(dittoSeq)
library(BPCells)
library(SeuratObject)
library(SeuratDisk)
library(harmony)
library(gridExtra)
set.seed(42)


# Import pre-process function
preprocess <-function(x, cluster.res = 2, default.res = "RNA_snn_res.2")       # Choose resolution(s) #
{
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, nfeatures = 5500)
  x <- ScaleData(x)
  x <- RunPCA(x, npcs = 30, features = rownames(x))

  # Cluster and UMAP
  x <- FindNeighbors(x, reduction = "pca", dims = 1:20)
  x <- FindClusters(x, resolution = cluster.res)
  x <- RunUMAP(x, dims = 1:20)

  return(x) 
}


# Import slide 1
path <- "path/to/outputfolder"

# Load the Xenium data
xen.obj.1 <- LoadXenium(path, fov = "fov")

# Check cell number # 0 cells
table(xen.obj.1@meta.data$orig.ident)

# Add slide # column to metadata
xen.obj.1$sample <- "617" # Add slide identifier tag as a metadata column
table(xen.obj.1@meta.data$sample)

# remove cells with 5 counts
xen.obj.1 <- subset(xen.obj.1, subset = nCount_Xenium > 5)

# Check cell number # 0 cells
table(xen.obj.1@meta.data$orig.ident)


# Import slide 2
path <- "path/to/outputfolder2"

# Load the Xenium data
xen.obj.2 <- LoadXenium(path, fov = "fov")

# Check cell number # 0 cells
table(xen.obj.2@meta.data$orig.ident)

# Add slide # column to metadata
xen.obj.2$sample <- "691" # Add slide identifier tag as a metadata column
table(xen.obj.2@meta.data$sample)

# remove cells with 5 counts
xen.obj.2 <- subset(xen.obj.2, subset = nCount_Xenium > 5)

# Check cell number # 0 cells
table(xen.obj.2@meta.data$orig.ident)


# Merge
xen.obj.1@meta.data <- cbind(Cell.ID = rownames(xen.obj.1@meta.data), xen.obj.1@meta.data)
xen.obj.2@meta.data <- cbind(Cell.ID = rownames(xen.obj.2@meta.data), xen.obj.2@meta.data)

xen.merge <- merge(xen.obj.1, xen.obj.2, add.cell.ids = c("617", "691")) # Add slide identifier tag to cell IDs


# Layers per slide
Layers(xen.merge[["Xenium"]])

## Can't join images layers


# Use BPCells to back new object
# Use the combined layers to export a new count layer

# Write counts to BPCells
counts_view <- GetAssayData(xen.merge, assay = "Xenium", layer = "counts")
write_matrix_dir(counts_view, dir = "path/to/BPCells_output_folder")


# Load count layer

# Create new BPCells-backed object
xen.mat <- open_matrix_dir(dir = "path/to/BPCells_output_folder")

xen.mat <- Azimuth:::ConvertEnsembleToSymbol(mat = xen.mat, species = "human")
xenium.obj <- CreateSeuratObject(counts = xen.mat, project = "comb_all")


# Transfer metadata by matching cell names
xenium.obj@meta.data <- xen.merge@meta.data[colnames(xenium.obj), , drop = FALSE]

# Sanity check 
stopifnot(all(rownames(xenium.obj@meta.data) == colnames(xenium.obj)))


# Overwrite images data in original object
xenium.obj@images <- xen.merge@images
xenium.obj@images


# Check for consistency of cell IDs
head(Cells(xenium.obj))
head(xenium.obj$Cell.ID)


# Fix mismatch
xenium.obj$Cell.ID <- Cells(xenium.obj)


# Check
head(Cells(xenium.obj))
head(xenium.obj$Cell.ID)


# Save new RDS obj
saveRDS(xenium.obj, "/path/to/BPCells.rds")


### Initial QC ###

# Check cell number # 818,083 cells # 2,203,612 cells
table(xenium.obj@meta.data$orig.ident)

# Pre-process function
xenium.obj <- preprocess(xenium.obj) 

# Plot PCA to visualize data and potential outliers
## Can group by multiple categories to see how data is separating (group.by=)

DimPlot(xenium.obj, reduction = "pca")
ggsave("/path/to/plot.png", width = 11, height = 8.5, units = "in")


# Elbow plot to visualize dataset dimensionality
## Determine how many dims to use for UMAP/FindNeighbors
ElbowPlot(xenium.obj)
ggsave("/path/to/plot.png", width = 11, height = 8.5, units = "in")


# Get the cluster IDs in numeric order
cluster_levels <- sort(as.numeric(unique(as.character(xenium.obj$RNA_snn_res.2))))

# Set the factor levels
xenium.obj$RNA_snn_res.2 <- factor(xenium.obj$RNA_snn_res.2, levels = as.character(cluster_levels))


# nCount Violin plot to compare RNA transcript counts across clusters
VlnPlot(xenium.obj, features = "nCount_Xenium", group.by = "RNA_snn_res.2", pt.size = 0, sort=TRUE) + NoLegend()
ggsave("/path/to/plot.png", width = 22, height = 8.5, units = "in")


# Save QC version of xenium.obj
saveRDS(xenium.obj, "/path/to/obj.rds")




#### Script_2 ####

# Purpose: Batch correction before cell annotation, compare to PCA/UMAP without harmony
# Next: lineage annotation

preprocess_harmony <-function(x, cluster.res = 2.0, default.res = "RNA_snn_res.2")
{
  # x <- NormalizeData(x)
  # x <- FindVariableFeatures(x, nfeatures = 5500)
  # x <- ScaleData(x)
  # x <- RunPCA(x, npcs = 30, features = rownames(x))
  x <- RunHarmony(x, group.by.vars = "sample")

  # Cluster and UMAP
  x <- FindNeighbors(x, reduction = "harmony", dims = 1:20)
  x <- FindClusters(x, resolution = cluster.res)
  x <- RunUMAP(x, reduction = "harmony",  dims = 1:20)

  return(x)
}


# Rename sample column
colnames(xenium.obj@meta.data)[colnames(xenium.obj@meta.data) == "slide_id"] <- "sample"
table(xenium.obj@meta.data$sample)


# PCA plot to visualize slides/samples
## Can group by multiple categories to see how data is separating (group.by=)
DimPlot(xenium.obj, reduction = "pca", group.by="sample")
ggsave("/path/to/plot.png", width = 11, height = 8.5, units = "in")


# UMAP to visualize slides/samples
DimPlot(xenium.obj, reduction = "umap", group.by="sample")
ggsave("/path/to/plot.png", width = 11, height = 8.5, units = "in")


### Harmony ###

# Harmony
xenium.obj <- preprocess_harmony(xenium.obj)


### Initial QC ###

# Plot Harmony
DimPlot(xenium.obj, reduction = "harmony", group.by = "sample")
ggsave("/path/to/plot.png", width = 11, height = 8.5, units = "in")


# Plot PCA labeled by sample
DimPlot(xenium.obj, reduction = "pca", group.by = "sample")
ggsave("/path/to/plot.png", width = 11, height = 8.5, units = "in")


# Plot Harmony vln plot
VlnPlot(xenium.obj, features = "harmony_1", group.by = "sample", pt.size = 0.1)
ggsave("/path/to/plot.png", width = 11, height = 8.5, units = "in")


# Plot UMAP
DimPlot(xenium.obj, reduction = "umap", group.by = "sample")
ggsave("/path/to/plot.png", width = 11, height = 8.5, units = "in")


# Plot UMAP
DimPlot(xenium.obj, reduction = "umap")
ggsave("/path/to/plot.png", width = 11, height = 8.5, units = "in")


### Save .rds ###
# Save xenium.obj as an RDS for future use
saveRDS(xenium.obj, "/path/to/obj.rds")




#### SCRIPT_3 ####

 
# Purpose: Clean up general junk, lineage-based annotations
# Next: cell-type annotations


# Set identity
Idents(xenium.obj) <- xenium.obj@meta.data$RNA_snn_res.2


# Find markers
all.markers_2.0 <- FindAllMarkers (xenium.obj, logfc.threshold = 1, only.pos = TRUE)
write.csv(all.markers_2.0, "/path/to/marker_list.csv")


# Get the cluster IDs in numeric order
cluster_levels <- sort(as.numeric(unique(as.character(xenium.obj$RNA_snn_res.2))))

# Set the factor levels
xenium.obj$RNA_snn_res.2 <- factor(xenium.obj$RNA_snn_res.2, levels = as.character(cluster_levels))


# Plot UMAP
DimPlot(xenium.obj, reduction = "umap", label = TRUE) + NoLegend()
ggsave("/path/to/plot.png", width = 11, height = 8.5, units = "in")


# Marker list
# Schwann: "CDH19"
# Endothelia: "CCL2", "PROX1", "ACKR1", "SELP", "PECAM1", "CDH5", "GJA5", "HEY1", "ANGPT2"
# Epithelia: "EPCAM", "KRT5", "KRT19", "UPK1A", "KRT13", "KLK3", "GABRP", "CP", "LY6D", "LYPD3", "DUOXA2", "NKX3-1", 
## "TPH1", "TPH2" "SCG2", "FOXI1", "KRT6A", "CRNN", "KRT14", "S100A2"
# Muscle: "ACTA2", "BCAM", "MCAM", "CD36", "RGS5", "SMTN", "TNNI1", "TNNI2", "MYF5", "MYLK", "STEAP4"
# Fibroblasts: "PDGFRA", "NGFR", "MYOC", "PCOLCE2", "DPT", "FBLN2", "PI16", "SFRP4", "CXCL14", "HHIP", "SLPI"
## "PRLR", "FAP", "HAS1", "HAS2", "GAS1"
# Leukocytes: "PTPRC", "CD3E", "CD4", "CD8A", "MS4A1", "MS4A2", "MZB1", "C1QB", "SIGLEC1", "GZMK", "CD163", "CLEC9A", "CLEC10A", "FCGR3B"
# Proliferating: "MKi67", "TOP2A", "PCNA"


# Updated marker list
marker_list <- c("CDH19", "CCL2", "PROX1", "ACKR1", "SELP", "PECAM1", "CDH5", "GJA5", "HEY1", "ANGPT2", "EPCAM", "KRT5", "KRT19", "UPK1A", "KRT13", "KLK3", "GABRP", "CP", "LY6D", "LYPD3", "DUOXA2", 
"NKX3-1", "TPH1", "TPH2", "SCG2", "FOXI1", "KRT6A", "CRNN", "KRT14", "S100A2", "ACTA2", "BCAM", "MCAM", "CD36", "RGS5", "SMTN", "TNNI1", "TNNI2", "MYF5", "MYLK", "STEAP4", "PDGFRA", "NGFR", "MYOC", 
"PCOLCE2", "DPT", "FBLN2", "PI16", "SFRP4", "CXCL14", "HHIP", "SLPI", "PRLR", "FAP", "HAS1", "HAS2", "GAS1", "PTPRC", "CD3E", "CD4", "CD8A", "MS4A1", "MS4A2", "MZB1", "C1QB", "SIGLEC1", "GZMK", 
"CD163", "CLEC9A", "CLEC10A", "FCGR3B", "MKi67", "TOP2A", "PCNA")


# Feature plot of known markers of multiple cell types/lineages
DotPlot(xenium.obj, features = marker_list)


# Add log1p_nCount_RNA, log1p_nFeatures
xenium.obj@meta.data$nCount_Xenium_log <- log1p(xenium.obj@meta.data$nCount_Xenium)
xenium.obj@meta.data$nFeature_Xenium_log <- log1p(xenium.obj@meta.data$nFeature_Xenium)


# Feature plot
FeaturePlot(xenium.obj, reduction = "umap", features = "nCount_Xenium_log", label = TRUE)
ggsave("/path/to/plot.png", width = 11, height = 8.5, units = "in")


# Plot just cluster 17
# Create a column for cluster 17
xenium.obj@meta.data$cluster_highlight <- ifelse(xenium.obj@meta.data$RNA_snn_res.2 %in% c(17), 1, 0)

# Create UMAP feature plot with highlighted clusters
FeaturePlot(xenium.obj,
           features = "cluster_highlight",
           cols = c("lightgrey", "red"),
order = TRUE) +
 ggtitle("UMAP - Cluster 17 Highlighted") +
 theme(legend.position = "right")
ggsave("/path/to/plot.png", width = 11, height = 8.5, units = "in")


# Violin plots
VlnPlot(xenium.obj, features = "nCount_Xenium_log", group.by = "RNA_snn_res.2") + NoLegend()
ggsave("/path/to/plot.png", width = 11, height = 8.5, units = "in")

VlnPlot(xenium.obj, features = "nCount_Xenium", group.by = "RNA_snn_res.2") + NoLegend()
ggsave("/path/to/plot.png", width = 11, height = 8.5, units = "in")


# Plot individual markers in res = 2.0
FeaturePlot(xenium.obj, reduction = "umap", features = "TPH1", label = TRUE)
ggsave("/path/to/plot.png", width = 11, height = 8.5, units = "in")

# Re-cluster at a higher resolution if needed

# Save new version of xenium.obj
saveRDS(xenium.obj, "/path/to/obj.rds")



### Lineage annotations ###

# Use file below to import cluster annotations
## File structure: Create a .csv file thst contains column "RNA_snn_res.3" which contains cluster numbers and column "lineage" which contains the new lineage name


# Read annotation file
lineage_annotations <- read.csv("/path/to/file.csv",stringsAsFactors = FALSE)

# Create cluster -> lineage lookup
lineage_map <- setNames(lineage_annotations$lineage, as.character(lineage_annotations$RNA_snn_res.3))

# Assign lineage to each cell
xenium.obj@meta.data$lineage <- lineage_map[as.character(xenium.obj@meta.data$RNA_snn_res.7)]

table(xenium.obj@meta.data$orig.ident)


# Check
table(xenium.obj@meta.data$lineage)
Idents(xenium.obj) <- xenium.obj@meta.data$lineage

# Plot
DimPlot(xenium.obj, reduction = "umap", label = TRUE) + NoLegend()
ggsave("/path/to/plot", width = 11, height = 8.5, units = "in")


# Save obj
saveRDS(xenium.obj, "/path/to/obj.rds")



### Split by lineage ###
lineage_list <-SplitObject(xenium.obj, split.by = "lineage")


# Export lineage assignments for Xenium Explorer


# Split by sample
sample_list <- SplitObject(xenium.obj, split.by = "sample")

# Output directory
out_dir <- "/path/to/output"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
 
# Rename Cell.IDs  for each slide + export
for (sample_name in c("617", "691")) {

  obj <- sample_list[[sample_name]]
  
  # Create cell_groups using original approach
  cell_groups <- obj@meta.data %>%
    tibble::rownames_to_column(var = "cell_id") %>%
    dplyr::select(cell_id, group = lineage)
  
  # Remove slide prefix from cell_id
  cell_groups$cell_id <- sub(pattern = paste0("^", sample_name, "_"), replacement = "", x = cell_groups$cell_id)
    # Remove slide prefix from cell_id
  cell_groups$cell_id <- sub(pattern = paste0("^", sample_name, "_"), replacement = "", x = cell_groups$cell_id)
  
  # Write per-slide CSV
  write.csv(cell_groups, file = file.path(out_dir, paste0("Comb_sample_annot_XE_label_", sample_name, ".csv")), row.names = FALSE)

}


# Export lineage assignments for Xenium Explorer
# Split by sample (slide) and lineage

# Output directory
out_dir <- "/path/to/output"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# Split each sample by lineage
sample_lineage_list <- list()

for (sample_name in names(sample_list)) {

  obj <- sample_list[[sample_name]]

  lineage_list <- SplitObject(obj, split.by = "lineage")

  for (lineage_name in names(lineage_list)) 
    {

    # Create name such as 617_Epithelia
    obj_name <- paste(sample_name, lineage_name, sep = "_")

    sample_lineage_list[[obj_name]] <- lineage_list[[lineage_name]]

    # Create cell_groups data frame
    cell_groups <- lineage_list[[lineage_name]]@meta.data %>%
      tibble::rownames_to_column(var = "cell_id") %>%
      dplyr::select(cell_id, group = lineage)

    # Remove sample prefix once
    cell_groups$cell_id <- sub(pattern = paste0("^", sample_name, "_"), replacement = "", x = cell_groups$cell_id)

    # Export CSV
    write.csv(cell_groups, file = file.path(out_dir, paste0("Comb_lineage_annot_XE_label_", sample_name, "_", lineage_name, ".csv")), row.names = FALSE)
    }
}

# Optional: create the individual sample-lineage objects in the global environment
for (obj_name in names(sample_lineage_list)) {
  assign(obj_name, sample_lineage_list[[obj_name]], envir = .GlobalEnv)
}




### Pre-process lineage objects ###

# Import lineage objs

# Create list of lineage objs
lineage_objs <- list(epi.obj=epi.obj, fib.obj=fib.obj, str.obj=str.obj, leuko.obj=leuko.obj, endo.obj=endo.obj, glia.obj=glia.obj)


# Preprocessing function
preprocess <- function(x, cluster.res = 1) {
  
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, nfeatures = 5500)
  x <- ScaleData(x, features = VariableFeatures(x))
  x <- RunPCA(x, npcs = 30, features = VariableFeatures(x))

  # Cluster and UMAP
  x <- FindNeighbors(x, reduction = "pca", dims = 1:20)
  x <- FindClusters(x, resolution = cluster.res)
  x <- RunUMAP(x, reduction = "pca", dims = 1:20
  )

  return(x)
}


# Pre-process all lineage objs

# Output directory
out_dir <- "/path/to/output_folder"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Preprocess and save each object
for (obj_name in names(lineage_objs)) {
  
  message("Processing: ", obj_name)
  
  # Run preprocessing
  lineage_objs[[obj_name]] <- preprocess(lineage_objs[[obj_name]], cluster.res = 1)
  
  # Save processed Seurat object
  saveRDS(lineage_objs[[obj_name]], file = file.path(out_dir, paste0("20260909_comb_", obj_name, "_processed.rds")))
  
  message("Saved: ", obj_name)
  
}













