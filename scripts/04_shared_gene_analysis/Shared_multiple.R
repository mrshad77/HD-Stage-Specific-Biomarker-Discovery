# ==========================================
# HD Comparison & Functional Analysis Script
# ==========================================
library(tidyverse)
library(UpSetR)
library(pheatmap)
library(clusterProfiler)
library(org.Hs.eg.db)

ipsc<-read.csv("ipsc_markers_final.csv")
hdj<-read.csv("DEG_HDJ_vs_Control.csv")
hd1<-read.csv("DEG_HD1_vs_Control.csv")
hd2<-read.csv("DEG_HD2_vs_Control.csv")
hd3<-read.csv("DEG_HD3_vs_Control.csv")
hd4<-read.csv("DEG_HD4_vs_Control.csv")
##########################################################
# --- 1. SETTINGS & INPUTS ---
fdr_cutoff <- 0.05
lfc_cutoff <- 1

# Add or remove sets here. The rest of the script will adapt!
deg_lists <- list(
 # Ensure these objects exist in your environment
  ipsc = ipsc,
  HD1  = hd1,
  HD2  = hd2, 
  HD3  = hd3,
  HD4  = hd4,
  HDJ = hdj
)

# --- 2. AUTOMATED PREPARATION ---
# Function to clean and filter each dataframe
process_df <- function(df) {
  if(!"gene" %in% colnames(df)) df$gene <- df$X
  df %>% filter(p_val_adj < fdr_cutoff, abs(avg_log2FC) >= lfc_cutoff)
}

sig_results <- lapply(deg_lists, process_df)

# Separate into UP and DOWN lists
up_genes_list   <- lapply(sig_results, function(x) x$gene[x$avg_log2FC > 0])
down_genes_list <- lapply(sig_results, function(x) x$gene[x$avg_log2FC < 0])
all_genes_list  <- lapply(sig_results, function(x) x$gene)
############################################################################
# --- 1. DEFINE THRESHOLDS ---
fdr_cutoff <- 0.05
lfc_cutoff <- 0.25
ipsc_lfc_cutoff <- 0.5# Your specific threshold for iPSC

# --- 2. UPDATED PROCESSING FUNCTION ---
# We use Map instead of lapply to access the names of the list
process_df_custom <- function(df, name) {
  # Standardize gene column
  if(!"gene" %in% colnames(df)) df$gene <- df$X
  
  # Determine which LFC cutoff to use
  current_lfc <- if(name == "ipsc") ipsc_lfc_cutoff else lfc_cutoff
  
  # Filter
  df %>% filter(p_val_adj < fdr_cutoff, abs(avg_log2FC) >= current_lfc)
}

deg_lists <- list(
  # Ensure these objects exist in your environment
  ipsc = ipsc,
  HD1  = hd1,
  HD2  = hd2, 
  HD3  = hd3,
  HD4  = hd4,
  HDJ = hdj
)

# Use mapply or Map to pass both the dataframes and their names
sig_results <- Map(process_df_custom, deg_lists, names(deg_lists))

# --- 3. SEPARATE INTO UP/DOWN (Same as before) ---
up_genes_list   <- lapply(sig_results, function(x) x$gene[x$avg_log2FC > 0])
down_genes_list <- lapply(sig_results, function(x) x$gene[x$avg_log2FC < 0])
all_genes_list  <- lapply(sig_results, function(x) x$gene)


# --- 3. CORE GENE EXTRACTION ---
# Finds genes present in EVERY set provided above
core_up   <- Reduce(intersect, up_genes_list)
core_down <- Reduce(intersect, down_genes_list)
core_all  <- Reduce(intersect, all_genes_list)

cat("Summary of Core Genes across ALL sets:\n",
    "Total Shared:", print(core_all), "\n",
    "Shared UP:", print(core_up), "\n",
    "Shared DOWN:", print(core_down), "\n")

# --- 4. VISUALIZATION: UPSET PLOT ---
# Shows complex overlaps between all 6 sets
pdf("HD_Overlap_UpSet.pdf", width = 10, height = 7)
upset(fromList(all_genes_list), nsets = length(deg_lists), order.by = "freq", 
      main.bar.color = "steelblue", sets.bar.color = "gray40")
dev.off()

# --- 5. FUNCTIONAL ENRICHMENT (GO) ---
run_go <- function(genes, title) {
  if(length(genes) < 5) {
    message(paste("Too few genes for GO in:", title))
    return(NULL)
  }
  
  # Convert symbols to Entrez
  ids <- bitr(genes, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")
  
  # Run Enrichment
  ego <- enrichGO(gene = ids$ENTREZID, OrgDb = org.Hs.eg.db, ont = "BP", 
                  pAdjustMethod = "BH", pvalueCutoff = 0.05)
  return(ego)
}

ego_up   <- run_go(core_up, "Core UP Genes")
ego_down <- run_go(core_down, "Core DOWN Genes")

# Plot if results exist
if(!is.null(ego_up))   { pdf("GO_Core_UP.pdf");   print(dotplot(ego_up) + ggtitle("Core UP"));   dev.off() }
if(!is.null(ego_down)) { pdf("GO_Core_DOWN.pdf"); print(dotplot(ego_down) + ggtitle("Core DOWN")); dev.off() }

# --- 6. EXPORT RESULTS ---
write.csv(data.frame(Gene = core_all), "core_all_shared_genes.csv", row.names = FALSE)
write.csv(data.frame(Gene = core_up),   "core_up_shared.csv",   row.names = FALSE)
write.csv(data.frame(Gene = core_down), "core_down_shared.csv", row.names = FALSE)


syn_hub<-read.csv("hd3_down_hub.csv")
syn<-syn_hub$Name

length(intersect(syn,down_genes_list$HD1))
length(intersect(down_genes_list$HD3,down_genes_list$))