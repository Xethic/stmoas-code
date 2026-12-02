library(reticulate)
Sys.unsetenv("RETICULATE_PYTHON")
use_condaenv("seurat5", required=T)
library(Seurat)
library(patchwork)
library(fs)
library(yaml)
library(future)
library(readxl)
library(dplyr)
library(pheatmap)
library(gridExtra)
library(grid)

args <- commandArgs(trailingOnly = TRUE)
bin_size <- sub("--bin_size=", "", args[grep("--bin_size=", args)])
bregmas <- c("1", "2", "3", "4", "5")
logfc.threshold <- 0.25

if (bin_size == "cellbin") {
  folder <- bin_size
} else {
  folder <- paste0("bin", bin_size)
}

print(paste0("Calculating markers for ", folder))


markers <- lapply(bregmas, function(bregma) {
  
  brain <- readRDS(paste0("/local/", folder, "/brain", bregma, ".rds"))
  DefaultAssay(brain) <- "RNA"
  Idents(brain) <- "seurat_clusters"
  print(paste0("Calculate markers for bregma ", bregma))
  brain <- NormalizeData(brain, normalization.method = "LogNormalize", assay = "RNA")
  clmarkers <- FindAllMarkers(brain, assay="RNA", slot="data", logfc.threshold=logfc.threshold, test.use="MAST", min.pct=0.1, verbose=T, only.pos=T, random.seed=42, latent.vars=c("Sample"), return.thresh = 0.01, densify=F)
  clmarkers <- subset(clmarkers, p_val_adj < 0.001)
  write.csv(clmarkers, paste0("/local/", folder, "/markers", bregma, ".csv"))
})




