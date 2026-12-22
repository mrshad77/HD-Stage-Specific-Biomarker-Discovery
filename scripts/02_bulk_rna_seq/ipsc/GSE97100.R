
# Bulk raw count matrix (genes x samples)
bulk_counts <- read.csv("GSE97100_RAW.csv", row.names = 1)

#chaging entrez into symbols
library(org.Hs.eg.db)
library(AnnotationDbi)
rownames(bulk_counts) <- as.character(rownames(bulk_counts))

mapping <- mapIds(
  org.Hs.eg.db,
  keys = rownames(bulk_counts),
  column = "SYMBOL",
  keytype = "ENTREZID",
  multiVals = "first"
)
bulk_counts$symbol <- mapping
bulk_counts <- bulk_counts[!is.na(bulk_counts$symbol), ]

library(dplyr)

bulk_counts <- bulk_counts %>%
  group_by(symbol) %>%
  summarise(across(where(is.numeric), sum))

bulk_counts <- as.data.frame(bulk_counts)
rownames(bulk_counts) <- bulk_counts$symbol
bulk_counts$symbol <- NULL

write.csv(bulk_counts,"GSE97100_RAW_symbol.csv")

# Metadata for bulk
bulk_meta <- read.csv("metadata.csv")


library(dplyr)



rownames(bulk_meta)<- bulk_meta$Sample_Name
bulk_meta$Sample_Name<- NULL
bulk_meta<-as.data.frame(bulk_meta)
# Must contain:
# sample_id, condition (Control/Disease)
# 1. Initialize everyone as Batch_B
bulk_meta$batch <- "Batch_B"

# 2. Assign the two 'high' PCA samples to Batch_A
# Using row names is safest to ensure the right samples are picked
bulk_meta[c("GSM2551615", "GSM2551616"), "batch"] <- "Batch_A"

# 3. Make it a factor for the DESeq2 model
bulk_meta$batch <- as.factor(bulk_meta$batch)




colSums(bulk_counts)
colSums(bulk_counts > 0)
bulk_counts <- bulk_counts[rowSums(bulk_counts) > 10, ]
#DESEQ2

library(ggplot2)
library(DESeq2)

dds <- DESeqDataSetFromMatrix(
  countData = bulk_counts,
  colData   = bulk_meta,
  design    = ~ batch + condition 
)

vsd1 <- vst(dds, blind = TRUE)

pdf("pca_plot.pdf")
plotPCA(vsd1, intgroup = "condition")
dev.off()


# Filter low count genes
dds <- dds[rowSums(counts(dds)) > 10, ]
saveRDS(dds,"dds_GSE97100.rds")

dds <- DESeq(dds)

res_bulk <- results(dds, contrast = c( "condition","HD", "Control"))
res_bulk <- as.data.frame(res_bulk)
res_bulk$gene <- rownames(res_bulk)
write.csv(res_bulk,"markers.csv")
