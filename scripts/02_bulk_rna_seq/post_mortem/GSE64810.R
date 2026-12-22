library(edgeR)
library(limma)
library(Glimma)
library(gplots)
library(org.Mm.eg.db)
library(RColorBrewer)
library(DESeq2)
library(dplyr)
library(tidyverse)


data <- read.table("GSE64810_raw_counts_GRCh38.p13_NCBI.tsv", header = TRUE, sep = "\t", check.names = FALSE)
write.csv(data, "data_RAW.csv", row.names = FALSE)

counts <- read.csv("data_RAW.csv", row.names = 1, check.names = FALSE)

counts <- as.matrix(counts)

head(counts)
View(counts)
dim(counts)
colSums(counts)
colSums(counts > 0)

library(org.Hs.eg.db)
library(AnnotationDbi)
rownames(counts) <- as.character(rownames(counts))

mapping <- mapIds(
  org.Hs.eg.db,
  keys = rownames(counts),
  column = "SYMBOL",
  keytype = "ENTREZID",
  multiVals = "first"
)

counts$symbol <- mapping

counts <- as.data.frame(counts)
counts <- counts[!is.na(counts$symbol), ]

rownames(counts) <- make.unique(as.character(counts$symbol))
counts$symbol <- NULL 


metadata<-read.csv("SraRunTable.csv")
rownames(metadata)<-metadata$Sample.Name
metadata[is.na(metadata)] <- 0
all(colnames(counts) == rownames(metadata))

metadata$vonsattel_grade <- factor(metadata$vonsattel_grade, levels = c("0","3","4"))
metadata$age_of_death <- factor(metadata$age_of_death)



dds2 <- DESeqDataSetFromMatrix(countData = counts,
                              colData = metadata,
                              design = ~ age_of_death + vonsattel_grade)

keep <- rowSums(counts(dds) >= 10) >= 3
dds2 <- dds2[keep,]
saveRDS(dds2,"dds_GSE64810.rds")

dds <- DESeq(dds)

hd3_vs_control_markers<-results(dds,contrast = c("vonsattel_grade","3","0"))
hd4_vs_control_markers<-results(dds,contrast = c("vonsattel_grade","4","0"))
hd4_vs_hd3_markers<-results(dds, contrast = c("vonsattel_grade","4","3"))

vsd <- vst(dds, blind=FALSE)
plotPCA(vsd, intgroup=c("diagnosis", "vonsattel_grade"))

write.csv(hd3_vs_control_markers,"hd3_control_markers.csv")
write.csv(hd4_vs_control_markers,"hd4_control_markers.csv")
write.csv(hd4_vs_hd3_markers,"hd4_hd3_markers.csv")

hd3_bulk<-read.csv("hd3_control_markers.csv")
hd4_bulk<-read.csv("hd4_control_markers.csv")
hd4_hd3<-read.csv("hd4_hd3_markers.csv")

sig_bulk_HD3<-hd3_bulk %>% as.data.frame() %>% rownames_to_column("gene") %>% filter(padj < 0.05, abs(log2FoldChange)>1)
sig_bulk_HD4<-hd4_bulk %>% as.data.frame() %>% rownames_to_column("gene") %>% filter(padj < 0.05, abs(log2FoldChange)>1)
sig_HD4vs3<-hd4_hd3 %>% as.data.frame() %>% rownames_to_column("gene") %>% filter(padj < 0.05, abs(log2FoldChange)>1)
write.csv(sig_bulk_HD3,"hd3_control_sig_markers.csv")
write.csv(sig_bulk_HD4,"hd4_control_sig_markers.csv")
write.csv(sig_HD4vs3,"hd4_hd3_sig_markers.csv")


sig_degs_hd4 <- hd4[hd4$p_val_adj < 0.05 & abs(hd4$avg_log2FC) > 1, ]
sig_degs_hd3 <- hd3[hd3$p_val_adj < 0.05 & abs(hd3$avg_log2FC) > 1, ]

up_genes_ipsc_hd3   <- sig_degs_hd3 %>% filter(avg_log2FC>0)
down_genes_ipsc_hd3 <- sig_degs_hd3 %>% filter(avg_log2FC<0)
up_genes_ipsc_hd4   <- sig_degs_hd4 %>% filter(avg_log2FC>0)
down_genes_ipsc_hd4 <- sig_degs_hd4 %>% filter(avg_log2FC<0)

up_genes_bulk_hd3   <- sig_bulk_HD3 %>% filter(log2FoldChange>0)
up_genes_bulk_hd4   <- sig_bulk_HD3 %>% filter(log2FoldChange>0)
down_genes_bulk_hd3 <- sig_bulk_HD4 %>% filter(log2FoldChange<0)
down_genes_bulk_hd4 <- sig_bulk_HD4 %>% filter(log2FoldChange<0)

hd3_up_list<-list(
  up_genes_ipsc_hd3$X,
  up_genes_bulk_hd3$gene
)
hd3_down_list<-list(
  down_genes_ipsc_hd3$X,
  down_genes_bulk_hd3$gene
)
hd3_list<-list(
  sig_degs_hd3$X,
  sig_bulk_HD3$gene
)

hd4_up_list<-list(
  up_genes_ipsc_hd4$X,
  up_genes_bulk_hd4$gene
)
hd4_down_list<-list(
  down_genes_ipsc_hd4$X,
  down_genes_bulk_hd4$gene
)
hd4_list<-list(
  sig_degs_hd4$X,
  sig_bulk_HD4$gene
)

coreintersection_hd3<-Reduce(intersect,hd3_list)
upintersection_hd3<-Reduce(intersect,hd3_up_list)
downintersection_hd3<-Reduce(intersect,hd3_down_list)

coreintersection_hd4<-Reduce(intersect,hd4_list)
upintersection_hd4<-Reduce(intersect,hd4_up_list)
downintersection_hd4<-Reduce(intersect,hd4_down_list)

cat(
  "shared_all:", print(coreintersection_hd4), "\n",
  "up_shared:", print(upintersection_hd4),"\n",
  "down_share:", print(downintersection_hd4),"\n")

