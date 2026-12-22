library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(dplyr)
library(ggplot2)

# -----------------------------
# DEG datasets
# -----------------------------

deg_lists <- list(
  ipsc = ipsc,
  hd1  = hd1,
  hd2  = hd2,
  hd3  = hd3,
  hd4  = hd4,
  hdj  = hdj
)

# Convert X column → rownames
deg_lists <- lapply(deg_lists, function(df){
  
  df <- as.data.frame(df)
  
  rownames(df) <- df$X
  df$X <- NULL
  
  return(df)
})


# -----------------------------
# Convert gene symbols safely
# -----------------------------

convert_ids <- function(genes){
  
  ids <- bitr(
    genes,
    fromType="SYMBOL",
    toType="ENTREZID",
    OrgDb=org.Hs.eg.db
  )
  
  ids <- ids[!duplicated(ids$ENTREZID), ]
  
  return(ids$ENTREZID)
}

# -----------------------------
# Enrichment function
# -----------------------------

run_enrichment <- function(deg, name){
  
  up_genes   <- rownames(deg[deg$avg_log2FC > 0, ])
  down_genes <- rownames(deg[deg$avg_log2FC < 0, ])
  
  up_ids   <- convert_ids(up_genes)
  down_ids <- convert_ids(down_genes)
  
  # Skip if too few genes
  if(length(up_ids) < 10 | length(down_ids) < 10){
    cat("Skipping", name, "- too few genes\n")
    return(NULL)
  }
  
  # -------------------------
  # GO enrichment
  # -------------------------
  
  go_up <- enrichGO(
    gene = up_ids,
    OrgDb = org.Hs.eg.db,
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    readable = TRUE
  )
  
  go_down <- enrichGO(
    gene = down_ids,
    OrgDb = org.Hs.eg.db,
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    readable = TRUE
  )
  
  # -------------------------
  # KEGG enrichment
  # -------------------------
  
  kegg_up <- enrichKEGG(
    gene = up_ids,
    organism = "hsa",
    pvalueCutoff = 0.05
  )
  
  kegg_down <- enrichKEGG(
    gene = down_ids,
    organism = "hsa",
    pvalueCutoff = 0.05
  )
  
  # -------------------------
  # Save results
  # -------------------------
  
  write.csv(as.data.frame(go_up), paste0(name,"_GO_UP.csv"), row.names=FALSE)
  write.csv(as.data.frame(go_down), paste0(name,"_GO_DOWN.csv"), row.names=FALSE)
  
  write.csv(as.data.frame(kegg_up), paste0(name,"_KEGG_UP.csv"), row.names=FALSE)
  write.csv(as.data.frame(kegg_down), paste0(name,"_KEGG_DOWN.csv"), row.names=FALSE)
  
  # -------------------------
  # Generate plots
  # -------------------------
  
  pdf(paste0(name,"_GO_plots.pdf"))
  
  if(nrow(as.data.frame(go_up)) > 0){
    print(dotplot(go_up, showCategory=15) + ggtitle(paste(name,"GO UP")))
  }
  
  if(nrow(as.data.frame(go_down)) > 0){
    print(dotplot(go_down, showCategory=15) + ggtitle(paste(name,"GO DOWN")))
  }
  
  dev.off()
  
  pdf(paste0(name,"_KEGG_plots.pdf"))
  
  if(nrow(as.data.frame(kegg_up)) > 0){
    print(dotplot(kegg_up, showCategory=15) + ggtitle(paste(name,"KEGG UP")))
  }
  
  if(nrow(as.data.frame(kegg_down)) > 0){
    print(dotplot(kegg_down, showCategory=15) + ggtitle(paste(name,"KEGG DOWN")))
  }
  
  dev.off()
  
}

# -----------------------------
# Run enrichment
# -----------------------------

for(n in names(deg_lists)){
  
  cat("Running enrichment:", n, "\n")
  
  run_enrichment(deg_lists[[n]], n)
  
}

cat("All enrichment completed\n")