library(Seurat)         # ST framework (preprocessing, DR, clustering,...)
library(SeuratObject)   # Loading ST data
library(sctransform)    # SCT method for normalization, transformation, scaling
library(MAST)           # DEG analysis
library(RColorBrewer)   # Color palettes
library(tidyverse)      # Data wrangling, plotting, fs for files
library(pbapply)        # Progress bar for apply
library(fs)             # File/directory handling
library(ggrepel)        # Avoid ggplot label overlap
library(readxl)         # Read excel sheets
library(patchwork)      # Plot alignment (preferred Seurat solution)
library(ggrepel)
library(tidyr)
library(purrr)

OUTPUT_PATH <- "/local/"

calculate_markers <- possibly(function(samples, cluster) {
  as.data.frame(FindMarkers(samples, subset.ident = cluster, ident.1 = "Old", ident.2 = "Young", group.by = "Age",
              test.use = "MAST", assay = "RNA", only.pos = FALSE, min.cells.group = 3, logfc.threshold=logfc.threshold
  ))
  
 
}, tibble())


logfc.threshold <- 0.25

for (bregma in 1:5) {
  print(paste0("Calculate DEGs for brain", bregma))
  brain <- readRDS(paste0("/local/", bregma, "_annotated.rds"))
  brain <- NormalizeData(brain, normalization.method = "LogNormalize", assay = "RNA")
  Idents(brain) = brain$cluster_annotation
  
  degs <- brain$cluster_annotation %>% unique() %>%
    map(., function(cluster) {
      # If there are no cells in either group, this will fail, so use "possibly" from purrr
      # return an empty tibble in that case
      calculate_markers(brain, cluster) %>%
        rownames_to_column(var = "gene") %>% mutate(cluster = cluster)
    }) %>% bind_rows()
  
  degs <- subset(degs, p_val_adj < 0.001)
  write_csv(degs, file.path(paste0(OUTPUT_PATH, "degs_brain", bregma, ".csv")))
}



