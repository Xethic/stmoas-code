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
library(cowplot)
library(ggplot2)

brain1 <- readRDS(paste0("/local/"))

brain1 <- NormalizeData(brain1, normalization.method = "LogNormalize", assay = "RNA")
DefaultAssay(brain1) <- "RNA"
brain1$Age <- factor(brain1$Age, levels = c("Young", "Middle", "Old"))


genes <- c("C1qa", "C2", "C3", "C4b", "Hc") # C4a not found

genes <- list(
  early_classical_complement_pathway = list("C1qa", "C2", "C3", "C4b", "Hc"), # C4a not found in STOmics data
  early_lectin_complement_pathway = list("Masp1", "Masp2", "Mbl1", "Mbl2"),
  early_alternative_complement_pathway = list("Cfb", "Cfd", "Cfp"),
  middle = list("C3", "Hc"),
  late = list("Hc", "C6", "C7", "C8a", "C8b", "C9"),
  inhibitors = list("Serping1", "Cd55", "Cd59a", "Cd59b", "C4bp", "Cfh"),
  receptors = list("Cr1l", "Cr2", "Itgam", "Itgax", "Itgb2", "C3ar1", "C5ar1", "C5ar2"),
  other = list("Ifi27l2a", "Cd74", "Prlr")
)

genes <- list(
  other = list("Ifi27l2a", "Cd74", "Prlr")
)

# Classical complement
for (pathway in names(genes)) {
  pathway_genes <- genes[[pathway]]
  for (gene in pathway_genes) {
    vln_plot <- VlnPlot(brain1, 
            features = gene, 
            assay = "RNA", 
            group.by = "cluster_annotation", 
            split.by = "Age",
            cols = Brain_clusters,
            ncol = 2) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
      coord_cartesian(clip = "off") +
      scale_x_discrete(expand = expansion(add = 0)) +
      theme(plot.margin = margin(10, 30, 10, 30))
    vln_plot <- vln_plot + 
      theme(plot.margin = margin(1, 1, 1, 20, "cm")) +
      theme(aspect.ratio=1/4)
    print(vln_plot)
    ggsave(paste0("/local/", pathway, "/", gene, ".png"), plot = vln_plot, width = 40, height = 10)
  }
}



brain1_C2_start <- readRDS(paste0("/local/"))
brain1_C2 = CreateSeuratObject(brain1_C2_start@assays$Spatial@counts)
brain1_C2@reductions$spatial = brain1_C2_start@reductions$spatial
brain1_C2 <- transform_coordinates(brain1_C2, 95)
brain1_C2 <- NormalizeData(brain1_C2, normalization.method = "LogNormalize", assay = "RNA")
FeaturePlot(brain1_C2, "C4b", reduction = "spatial") + ylim(-7000, 7000) + xlim(-7000, 7000) +
  scale_color_gradientn(colors = c("#f7fbff", "#7fcdbb", "#2c7fb8", "#053061"), limits = c(0, 6)) + 
  ylim(-7000, 7000) + 
  xlim(-7000, 7000)



brain1_E4_start <- readRDS(paste0("/local/"))
brain1_E4 = CreateSeuratObject(brain1_E4_start@assays$Spatial@counts)
brain1_E4@reductions$spatial = brain1_E4_start@reductions$spatial
brain1_E4 <- transform_coordinates(brain1_E4, 90)
brain1_E4 <- NormalizeData(brain1_E4, normalization.method = "LogNormalize", assay = "RNA")
FeaturePlot(brain1_E4, "C4b", reduction = "spatial") +
  scale_color_gradientn(colors = c("#f7fbff", "#a8e6cf", "#56c7a1", "#3a7fa7", "#2b2a4f"), limits = c(0, 6)) + 
  ylim(-7000, 7000) + 
  xlim(-7000, 7000)






brain1_cell <- readRDS(paste0("/local/"))
brain1_cell <- NormalizeData(brain1_cell, normalization.method = "LogNormalize", assay = "RNA")
cluster_map <- c("1" = "Neurons", "2" = "Oligodendrocytes", "3" = "Neurons",
                 "4" = "Neurons", "5"="Neurons", "6" = "Astrocytes",
                 "7" = "Excitatory Neurons", "8" = "Thalamic Neurons", "9" = "Inhibitory Neurons",
                 "10" = "Hypothalamic Neurons", "11" = "Meningeal cells", "12" = " Magnocellular Neurons (Hypothalamus)", 
                 "13" = "Choroid Plexus Epithelial Cells")
brain1_cell$cluster_annotation <- plyr::mapvalues(brain1_cell$seurat_clusters, names(cluster_map), cluster_map)
Idents(brain1_cell) <- brain1_cell$cluster_annotation

vln_plot <- VlnPlot(brain1_cell, 
                    features = "Trem2", 
                    assay = "RNA", 
                    group.by = "seurat_clusters", 
                    split.by = "Age",
                    cols = Brain_clusters,
                    ncol = 2) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  coord_cartesian(clip = "off") +
  scale_x_discrete(expand = expansion(add = 0))

print(vln_plot)

