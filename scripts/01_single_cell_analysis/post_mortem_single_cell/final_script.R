# includes all the steps of the second step
library(Seurat)
library(ggplot2)
library(BiocManager)
library(dplyr)
library(tibble)
library(stringr)
library(Matrix)
library(celda)
library(SingleCellExperiment)
library(scran)
library(scDblFinder)
library(harmony)
library(presto)
library(qs)


#1_LOADING

#load data and metadata
metadata<-read.csv("SraRunTable.csv", stringsAsFactors = FALSE)


file_list<- list.files(pattern = "_mat.csv")


seurat_list<- lapply(file_list,function(f){
  raw_counts<- read.csv(f, row.names=1, check.names=FALSE)
  gsm_id<- str_extract(f, "GSM[0-9]+")
  
  obj<-CreateSeuratObject(counts = as.matrix(raw_counts),project = gsm_id)
  obj$filename<- f
  obj$gsm_id<- gsm_id
  rm(raw_counts)
  gc()

  return(obj)
})

#combine tha samples
names(seurat_list) <- str_extract(file_list, "GSM[0-9]+")

seurat<- merge(
  x= seurat_list[[1]],
  y= seurat_list[-1],
  add.cell.ids= names(seurat_list)
)

qsave(seurat,"combined_seurat.qs")

#2_QC_FILTERING

cat("Total cells before filtering:", ncol(seurat), "\n\n")


# -----------------------------
# Calculate mitochondrial %
# -----------------------------

cat("Calculating mitochondrial percentage...\n")

seurat[["percent.mt"]] <- PercentageFeatureSet(
  seurat,
  pattern = "^MT-"
)

cat("percent.mt added to metadata\n\n")


# -----------------------------
# Apply QC filters
# -----------------------------

cat("Applying QC filters...\n")

cat("Filtering criteria:\n")
cat("nFeature_RNA > 350\n")
cat("nFeature_RNA < 6000\n")
cat("nCount_RNA < 20000\n\n")

cells_before <- ncol(seurat)

seurat <- subset(
  seurat,
  subset =
    nFeature_RNA > 350 &
    nFeature_RNA < 6000 &
    nCount_RNA < 20000
)

cells_after <- ncol(seurat)

cat("Filtering complete\n")
cat("Cells before filtering:", cells_before, "\n")
cat("Cells after filtering :", cells_after, "\n")
cat("Cells removed         :", cells_before - cells_after, "\n\n")


#3-CLEANING

cat("Total cells:", ncol(seurat), "\n\n")

# -----------------------------
# Split by sample
# -----------------------------

cat("Splitting object by gsm_id...\n")

sample_list <- SplitObject(seurat, split.by = "gsm_id")

cat("Total samples:", length(sample_list), "\n\n")

rm(seurat)
gc()

# -----------------------------
# Process each sample
# -----------------------------

processed_list <- lapply(names(sample_list), function(sample_name) {

  cat("Processing sample:", sample_name, "\n")

  x <- sample_list[[sample_name]]

  cat("Cells before cleaning:", ncol(x), "\n")

  # Convert to SingleCellExperiment
  sce <- as.SingleCellExperiment(x)

  # Ambient RNA removal
  cat("Running decontX...\n")
  sce <- decontX(sce)

  # Doublet detection
  cat("Running scDblFinder...\n")
  sce <- scDblFinder(sce)

  # Add corrected counts
  x[["decontXcounts"]] <- CreateAssayObject(
    counts = decontXcounts(sce)
  )

  # Store doublet information
  x$doublet_class <- sce$scDblFinder.class
  x$doublet_score <- sce$scDblFinder.score
  x$contamination_est <- sce$decontX_contamination

  # Count doublets
  dbl_count <- sum(x$doublet_class == "doublet")
  singlet_count <- sum(x$doublet_class == "singlet")

  cat("Doublets detected:", dbl_count, "\n")

  # Remove doublets
  x <- subset(x, subset = doublet_class == "singlet")

  cat("Cells after doublet removal:", ncol(x), "\n\n")

  rm(sce)
  gc()

  return(x)

})

cat("All samples processed\n\n")

# -----------------------------
# Merge cleaned samples
# -----------------------------

cat("Merging cleaned samples...\n")

seurat_clean <- merge(
  processed_list[[1]],
  y = processed_list[-1]
)

cat("Merge complete\n")
cat("Total cells after merge:", ncol(seurat_clean), "\n\n")

# -----------------------------
# Set default assay
# -----------------------------

DefaultAssay(seurat_clean) <- "decontXcounts"

cat("Default assay set to decontXcounts\n\n")

# -----------------------------
# Save cleaned object
# -----------------------------

cat("Saving cleaned object...\n")

qsave(seurat_clean, "seurat_clean.qs")

cat("Saved: seurat_clean.rds\n\n")

#4_norm_pca

cat("Total cells:", ncol(seurat), "\n")
cat("Total genes:", nrow(seurat), "\n\n")

# Ensure correct assay
DefaultAssay(seurat) <- "decontXcounts"

cat("Default assay:", DefaultAssay(seurat), "\n\n")

# -----------------------------
# Normalization
# -----------------------------

cat("Running NormalizeData...\n")

seurat <- NormalizeData(
  seurat,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = TRUE
)

cat("Normalization complete\n\n")

# -----------------------------
# Find variable genes
# -----------------------------

cat("Finding variable features...\n")

seurat <- FindVariableFeatures(
  seurat,
  selection.method = "vst",
  nfeatures = 2000,
  verbose = TRUE
)

cat("Variable feature selection complete\n")

cat("Number of HVGs:", length(VariableFeatures(seurat)), "\n\n")

# Save variable genes
cat("Saving variable feature list...\n")

write.table(
  VariableFeatures(seurat),
  "variable_features.txt",
  row.names = FALSE,
  col.names = FALSE,
  quote = FALSE
)

cat("Variable features saved to variable_features.txt\n\n")

# -----------------------------
# Scaling with regression
# -----------------------------

cat("Running ScaleData...\n")

seurat <- ScaleData(
  seurat,
  features = VariableFeatures(seurat),
  vars.to.regress = c("percent.mt", "contamination_est"),
  verbose = TRUE
)

cat("Scaling complete\n\n")

# -----------------------------
# PCA
# -----------------------------

cat("Running PCA...\n")

seurat <- RunPCA(
  seurat,
  features = VariableFeatures(seurat),
  npcs = 50,
  verbose = TRUE
)

write.csv(
  Embeddings(seurat, "pca"),
  "pca_embeddings.csv"
)
cat("PCA saved\n")

cat("PCA complete\n\n")

# -----------------------------
# Save elbow plot as PDF
# -----------------------------

cat("Saving elbow plot...\n")

pdf("elbow_plot.pdf", width = 10, height = 8)

ElbowPlot(seurat, ndims = 50)

dev.off()

cat("Elbow plot saved as elbow_plot.pdf\n\n")



#5_HAR_ANNO

cat("Cells:", ncol(seurat), "\n")
cat("Genes:", nrow(seurat), "\n\n")

DefaultAssay(seurat) <- "decontXcounts"

# -----------------------------
# Harmony integration
# -----------------------------

cat("Running Harmony integration...\n")

seurat <- RunHarmony(
  object = seurat,
  reduction = "pca",
  dims.use = 1:30,
  group.by.vars = c("BioSample","batch"),
  assay.use = "decontXcounts",
  verbose = TRUE
)

cat("Harmony integration complete\n\n")
# -----------------------------
# UMAP
# -----------------------------

cat("Running UMAP...\n")

seurat <- RunUMAP(
  object = seurat,
  reduction = "harmony",
  dims = 1:30,
  n.neighbors = 30,
  verbose = TRUE
)

cat("UMAP completed\n\n")

# -----------------------------
# Neighbor graph
# -----------------------------

cat("Building neighbor graph...\n")

seurat <- FindNeighbors(
  object = seurat,
  reduction = "harmony",
  dims = 1:30,
  k.param = 20
)

cat("Neighbor graph built\n\n")

# -----------------------------
# Clustering
# -----------------------------

cat("Running clustering...\n")

seurat <- FindClusters(
  object = seurat,
  resolution = 0.8,
  algorithm= 4
)

cat("Clustering complete\n")
cat("Number of clusters:", length(unique(Idents(seurat))), "\n\n")

# -----------------------------
# Save cluster assignments
# -----------------------------

cat("Saving cluster assignments...\n")

cluster_assignments <- data.frame(
  cell = colnames(seurat),
  cluster = Idents(seurat)
)

write.csv(
  cluster_assignments,
  "cluster_assignments.csv",
  row.names = FALSE
)

write.csv(
  cbind(seurat@meta.data, cluster = Idents(seurat)),
  "cell_metadata_with_clusters.csv"
)

cat("Cluster assignments saved\n\n")

# -----------------------------
# Save UMAP coordinates
# -----------------------------

cat("Saving UMAP coordinates...\n")

umap_coords <- Embeddings(seurat, "umap")

write.csv(
  umap_coords,
  "umap_coordinates.csv"
)

cat("UMAP coordinates saved\n\n")

# -----------------------------
# Cluster UMAP plot
# -----------------------------

cat("Saving cluster UMAP plot...\n")

pdf("umap_clusters.pdf", width = 10, height = 8)

print(
  DimPlot(
    seurat,
    reduction = "umap",
    raster = FALSE,
    label = TRUE,
    label.size = 6
  ) +
    ggtitle("UMAP by Clusters")
)

dev.off()

cat("Cluster UMAP saved\n\n")

# -----------------------------
# Grade visualization
# -----------------------------

cat("Saving grade,batch,biosample UMAP plot...\n")

pdf("umap_by_grade.pdf", width = 10, height = 8)

print(
  DimPlot(
    seurat,
    reduction = "umap",
    group.by = "grade",
    raster = TRUE
  ) +
    ggtitle("UMAP by Disease Grade")
)

dev.off()

cat("Grade UMAP saved\n")

pdf("umap_biosample.pdf", width = 10, height = 8)

print(
  DimPlot(
    seurat,
    reduction = "umap",
    group.by = "BioSample",
    raster = TRUE
) + ggtitle("UMAP colored by Donor (BioSample)")
)

dev.off()

cat("Biosample UMAP saved\n")

pdf("umap_batch.pdf", width = 10, height = 8)

print(
  DimPlot(
    seurat,
    reduction = "umap",
    group.by = "batch",
    raster = TRUE
  ) +
    ggtitle("UMAP by Batch")
)

dev.off()

cat("Batch UMAP saved\n\n")

cat("Saving intermediate integrated Seurat object...\n")

qsave(seurat, "seurat_integrated_only.qs")

cat("Object saved\n\n")

# -----------------------------
# Marker gene detection
# -----------------------------

cat("Ensuring correct assay for marker detection...\n")
DefaultAssay(seurat) <- "decontXcounts"


cat("Finding cluster markers...\n")

markers <- FindAllMarkers(
  object = seurat,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25,
  test.use = "wilcox"
)

cat("Marker detection complete\n\n")

# Save marker table

cat("Saving marker table...\n")

write.csv(
  markers,
  "cluster_markers.csv",
  row.names = FALSE
)

cat("Cluster markers saved\n\n")

# -----------------------------
# Top markers for quick inspection
# -----------------------------

top10 <- markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10)

write.csv(
  top10,
  "top10_markers_per_cluster.csv",
  row.names = FALSE
)

cat("Top markers saved\n\n")

# -----------------------------
# Save cluster metadata
# -----------------------------

cat("Saving metadata...\n")

write.csv(
  seurat@meta.data,
  "cell_metadata.csv"
)

cat("Metadata saved\n\n")

# -----------------------------
# Save final object
# -----------------------------

cat("Saving final integrated Seurat object...\n")

qsave(seurat, "seurat_integrated_marked.qs")

cat("Object saved\n\n")

#ANNOTATE

DefaultAssay(seurat) <- "decontXcounts"

marker_list <- list(
  Neuron = c("MAP2", "RBFOX3", "SNAP25", "SYT1"),
  Astrocyte = c("GFAP", "AQP4", "SLC1A2"),
  Microglia = c("CX3CR1", "P2RY12", "TMEM119"),
  Oligodendrocyte = c("MBP", "MOG", "PLP1"),
  OPC = c("PDGFRA", "CSPG4"),
  Endothelial = c("CLDN5", "FLT1"),
  Pericyte = c("PDGFRB", "RGS5")
)

pdf("marker_dotplot.pdf", width = 12, height = 8)
print(
  DotPlot(seurat, features = unique(unlist(marker_list))) +
    RotatedAxis()
)
dev.off()

cluster_annotation <- c(
  "0" = "Neuron",
  "1" = "Neuron",
  "2" = "Astrocyte",
  "3" = "Microglia",
  "4" = "Oligodendrocyte",
  "5" = "OPC"
)


cluster_ids <- levels(seurat)

remove_clusters <- c("15","21","22","28")

celltype_list <- list(
  Neuron = c("4","8","6","10","11","12","13","14","16","17","19","20","24","29"),
  Astrocyte = c("3","7","9","23","27","30","31"),
  Oligodendrocyte = c("1","2","18","25","26"),
  OPC = c("5"))

seurat$celltype <- "Unknown"

for(ct in names(celltype_list)){
  clusters <- celltype_list[[ct]]

  cells <- WhichCells(seurat, idents = clusters)

  seurat$celltype[cells] <- ct
}


pdf("umap_celltypes.pdf", width = 10, height = 8)
print(
  DimPlot(seurat, reduction = "umap", group.by = "celltype", label = TRUE)
)
dev.off()

DefaultAssay(seurat) <- "decontXcounts"

cat("Cells:", ncol(seurat), "\n")
cat("Genes:", nrow(seurat), "\n\n")

cat("Creating neuron subsets...\n")

# Define the clusters you want to OMIT
clusters_to_remove <- c(15,21,22,28) 

# Keep everything EXCEPT those clusters
neurons <- subset(
  seurat, 
  idents = setdiff(Idents(seurat), clusters_to_remove)
)

cat("created neuron subset...\n")
cat("saving..\n")
qsave(neurons,
      "neurons_subset_new.qs")
cat("neuron subset...\n")   

#REPROCESSS

DefaultAssay(neurons) <- "decontXcounts"

cat("Neuron cells:", ncol(neurons), "\n\n")

# -----------------------------
# Normalize
# -----------------------------

neurons <- NormalizeData(
  object = neurons,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = TRUE
)

neurons <- FindVariableFeatures(
  object = neurons,
  selection.method = "vst",
  nfeatures = 2000,
  verbose = TRUE
)

write.csv(
  VariableFeatures(neurons),
  "neuronal_variable_features.csv",
  row.names = FALSE
)

neurons <- ScaleData(
  object = neurons,
  features = VariableFeatures(neurons),
  vars.to.regress = c("percent.mt", "contamination_est"),
  verbose = TRUE
)

# -----------------------------
# PCA
# -----------------------------

neurons <- RunPCA(
  object = neurons,
  features = VariableFeatures(neurons),
  npcs = 30,
  verbose = TRUE
)

pdf("neuronal_elbow_plot.pdf")
ElbowPlot(neurons, ndims = 30)
dev.off()

# -----------------------------
# Harmony
# -----------------------------

neurons <- RunHarmony(
  object = neurons,
  group.by.vars = c("BioSample","batch"),
  reduction.use = "pca",
  dims.use = 1:20,
  assay.use = "decontXcounts",
  verbose = TRUE
)

# -----------------------------
# UMAP
# -----------------------------

neurons <- RunUMAP(
  object = neurons,
  reduction = "harmony",
  dims = 1:20,
  verbose = TRUE
)

neurons <- FindNeighbors(
  object = neurons,
  reduction = "harmony",
  dims = 1:20,
  k.param = 20
)

neurons <- FindClusters(
  object = neurons,
  resolution = 0.6,
  verbose = TRUE
)

# -----------------------------
# UMAP plots
# -----------------------------

pdf("neuronal_umap_clusters.pdf")
DimPlot(neurons, label=TRUE)
dev.off()

pdf("neuronal_umap_grade.pdf")
DimPlot(neurons, group.by="grade")
dev.off()

pdf("neuronal_umap_batch.pdf")
DimPlot(neurons, group.by="batch")
dev.off()

# -----------------------------
# Save object
# -----------------------------

qsave(
  neurons,
  "neurons_reprocessed_new.qs"
)

#DEG_ANALYSIS

DefaultAssay(neurons) <- "decontXcounts"

Idents(neurons) <- "grade"

cat("Grades detected:\n")
print(table(Idents(neurons)))

# -----------------------------
# DEG function
# -----------------------------

run_deg <- function(stage){
  
  cat("Running DEG:", stage,"vs Control\n")
  
  deg <- FindMarkers(
    object = neurons,
    ident.1 = stage,
    ident.2 = "Control",
    assay = "decontXcounts",
    test.use = "wilcox",
    logfc.threshold = 0.25,
    min.pct = 0.1
  )
  
  write.csv(
    deg,
    paste0("DEG_",stage,"_vs_Control.csv")
  )
  
  return(deg)
}

# -----------------------------
# Run all comparisons
# -----------------------------

deg_hdj <- run_deg("HDJ")
deg_hd1 <- run_deg("HD1")
deg_hd2 <- run_deg("HD2")
deg_hd3 <- run_deg("HD3")
deg_hd4 <- run_deg("HD4")


significant_degs_hdj <- deg_hdj[deg_hdj$p_val_adj < 0.05 & abs(deg_hdj$avg_log2FC) > 1, ]
write.csv(significant_degs_hdj,"sig_hdj.csv")

significant_degs_hd1 <- deg_hd1[deg_hd1$p_val_adj < 0.05 & abs(deg_hd1$avg_log2FC) > 1, ]
write.csv(significant_degs_hd1,"sig_hd1.csv")

significant_degs_hd2 <- deg_hd2[deg_hd2$p_val_adj < 0.05 & abs(deg_hd2$avg_log2FC) > 1.5, ]
write.csv(significant_degs_hd2,"sig_hd2.csv")


significant_degs_hd3 <- deg_hd3[deg_hd3$p_val_adj < 0.05 & abs(deg_hd3$avg_log2FC) > 1, ]
write.csv(significant_degs_hd3,"sig_hd3.csv")

significant_degs_hd4 <- deg_hd4[deg_hd4$p_val_adj < 0.05 & abs(deg_hd4$avg_log2FC) > 1.5, ]
write.csv(significant_degs_hd4,"sig_hd4.csv")

sig_ipsc<-markers_new[markers_new$p_val < 0.05 & abs(markers_new$avg_log2FC) > 1, ]
write.csv(sig_ipsc,"significant_degs_ipsc")
# -----------------------------
# Save DEG summaries
# -----------------------------

deg_counts <- data.frame(
  comparison = c("HDJ","HD1","HD2","HD3","HD4"),
  genes = c(
    nrow(deg_hdj),
    nrow(deg_hd1),
    nrow(deg_hd2),
    nrow(deg_hd3),
    nrow(deg_hd4)
  )
)



write.csv(deg_counts,"DEG_summary_counts.csv",row.names=FALSE)

cat("DEG analysis completed\n\n")


#final_aaanotation

Idents(neurons) <- "seurat_clusters"
 cluster_markers <- FindAllMarkers(
  neurons,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

library(dplyr)

top_markers <- cluster_markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10)
 print(top_markers,n=Inf)

cluster_annotation_final <- c(
  "0"  = "Oligodendrocyte",
  "1"  = "Oligodendrocyte",
  "2"  = "Microglia",
  "3"  = "Neuron",
  "4"  = "Neuron",
  "5"  = "OPC",
  "6"  = "Neuron",
  "7"  = "Microglia",
  "8"  = "Endothelial",
  "9"  = "Neuron",
  "10" = "Neuron",
  "11" = "Neuron",
  "12" = "Neuron",
  "13" = "Other",  
  "14" = "Neuron",
  "15" = "Astrocyte",
  "16" = "Neuron",
  "17" = "Neuron",
  "18" = "Microglia",
  "19" = "Oligodendrocyte",
  "20" = "Neuron",
  "21" = "Neuron",
  "22" = "Endothelial",
  "23" = "Microglia",
  "24" = "Neuron",
  "25" = "Neuron",
  "26" = "Neuron"
)
clusters <- as.character(neurons$seurat_clusters)
celltype_vec <- cluster_annotation_final[clusters]
names(celltype_vec) <- colnames(neurons)
neurons$celltype <- celltype_vec
table(neurons$celltype)

qsave(srt,"nueron_last_all_marked_annotated.qs")

cat("DONE")
   

