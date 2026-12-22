library(Seurat)
library(tidyverse)
library(patchwork)
library(stats)

# --- 1. DATA LOADING & OBJECT CREATION ---
# Load the matrix (assuming your file is in the working directory)
counts_raw <- read.csv("data.csv", row.names = 1, check.names = FALSE)

# Clean columns (removing the last 4 if they are non-count metadata columns as per your original code)
counts_clean <- counts_raw[, 1:(ncol(counts_raw) - 4)]

# Load the metadata
metadata <- read.csv("metadata.csv", stringsAsFactors = FALSE)
keep_col<- c("Sample_Name","cell_id","Experiment","derived_from_hesc.ipsc","source_name","wt.mut","hd.asd")
metadata_subset <- metadata[ , keep_col]

rownames(metadata_subset) <- metadata_subset$Sample_Name


# Create the Seurat object
# Note: Using 'ipsc_seurat' as the master object
ipsc_seurat <- CreateSeuratObject(counts = counts_clean, 
                                  project = "iPSC_HD", 
                                  meta.data = metadata_subset)

# --- 2. QUALITY CONTROL ---
ipsc_seurat[["percent.mt"]] <- PercentageFeatureSet(ipsc_seurat, pattern = "^MT-")

VlnPlot(ipsc_seurat, 
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),group.by = "wt.mut")

# Subset based on your specific thresholds
ipsc_seurat <- subset(ipsc_seurat, 
                      subset = nFeature_RNA > 6000 & 
                        nFeature_RNA < 9600 & 
                        nCount_RNA < 2200000 & 
                        percent.mt < 10)

# --- 3. FILTERING FOR HD AND DIFFERENTIATION STATE ---
# Only keep Huntington's related samples (WT and HD Mutants)
seurat_hd <- subset(ipsc_seurat, subset = hd.asd == "HD")


# Normalize first so the N-E Index calculation is comparable across cells
seurat_hd <- NormalizeData(seurat_hd, normalization.method = "LogNormalize", scale.factor = 10000)

seurat_hd$NANOG_exp <- FetchData(seurat_hd, vars = "NANOG")[,1]
seurat_hd <- subset(seurat_hd, subset = NANOG_exp < 0.1)



# Identify variable features to use for correlation
seurat_hd <- FindVariableFeatures(seurat_hd, nfeatures = 2000)
# --- 5. STANDARD DOWNSTREAM ANALYSIS ---
seurat_hd <- ScaleData(seurat_hd, vars.to.regress = "percent.mt")
seurat_hd <- RunPCA(seurat_hd, npcs = 30, verbose = FALSE)
ElbowPlot(seurat_hd, ndims = 30)
seurat_hd <- RunUMAP(seurat_hd, dims = 1:20)

# Clustering
seurat_hd <- FindNeighbors(seurat_hd, dims = 1:20)
seurat_hd <- FindClusters(seurat_hd, resolution = 0.5)




# Visualize
p1 <- DimPlot(seurat_hd, reduction = "umap", group.by = "seurat_clusters", label = TRUE)
p2 <- DimPlot(seurat_hd, reduction = "umap", group.by = "wt.mut")
p1 + p2

DimPlot(seurat_hd, reduction = "umap") + ggtitle("Cleaned Neural Population")
VlnPlot(seurat_hd, features = c("NES", "TUBB3", "POU5F1", "NANOG"), ncol = 2)
FeaturePlot(seurat_hd, features = c("NES", "TUBB3", "POU5F1", "NANOG"))
# --- 6. DIFFERENTIAL EXPRESSION (DEGs) ---
# Explicitly set the identity to the Mutant vs WT column
Idents(seurat_hd) <- "wt.mut"

# Use 'JoinLayers' if using Seurat v5 to ensure counts are accessible

seurat_hd <- JoinLayers(seurat_hd)

ipsc_hd_markers <- FindMarkers(seurat_hd, 
                               ident.1 = "MUT", 
                               ident.2 = "WT",
                               test.use = "wilcox",
                               min.pct = 0.1,
                               logfc.threshold = 0.25)

head(ipsc_hd_markers, 100)

significant_degs <- ipsc_hd_markers[ipsc_hd_markers$p_val_adj < 0.05 & abs(ipsc_hd_markers$avg_log2FC) > 1, ]
head(significant_degs, 21)

write.csv(ipsc_hd_markers, "ipsc_markers_final.csv")
write.csv(significant_degs, "markers_significant_final.csv")

saveRDS(seurat_hd,"seuart_final1.rds")


srt<-readRDS("seuart_final1.rds")

Idents(srt) <- "seurat_clusters"

cluster_markers <- FindAllMarkers(
  srt,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)


library(dplyr)

top_markers <- cluster_markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10)

print(top_markers)

cluster_annotation <- c(
  "0" = "Cycling",
  "1" = "Differentiating",
  "2" = "Stress"
)

clusters <- srt@meta.data$seurat_clusters
clusters <- as.character(clusters)
celltype_vec <- cluster_annotation[clusters]
names(celltype_vec) <- colnames(srt)
srt$celltype <- celltype_vec


write.csv(cluster_markers,"ipsc_cluster_markers.csv")
saveRDS(srt,"seurat_all_marker.rds")
srt<-readRDS("seurat_all_marker.rds")