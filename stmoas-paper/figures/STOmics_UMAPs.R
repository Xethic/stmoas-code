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
library(data.table)
library(ggplot2)
library(stringr)
library(pals)

Clusters = c("#1F1F1F", "#D8AD0B", "#73517C", "#D67724", "#96B3D0",
             "#AC002C", "#AB9F79", "#767675", "#027A4D", "#C38599", "#065C94",
             "#D18978", "#55497C", "#DB9408", "#924961", "#C4BC01", "#7A2A18",
             "#7EA203", "#5E3D13", "#BA5A42", "#21391A", "#5C5C5C",
             "#FFD461", "#B182BC", "#FFA875", "#B6DBFF", "#F54E65", "#D9C897",
             "#A7A7A5", "#4CAF7E", "#FFA9C5", "#5793D0", "#FFB3A3", "#8E7EC4",
             "#FFBF78", "#E17296", "#EBE235", "#C06255", "#A6D042", "#98775B",
             "#FF8568", "#63735F")
Clusters_alt = unname(pals::polychrome(36))

Brain_clusters = list("Amygdala 1" ="#9BC388", "Amygdala 2" = "#D18FB2", "Basolateral amygdalar nucleus" = "#385A82", "Striatum" = "#B5B0B1",
                      "Endopiriform nucleus" = "#804C22", "Entorhinal area" = "#9C382D", "Cortex layer I" = "#F5E085", "Cortex layer II" = "#88B3E3",
                      "Cortex layer III" = "#D73880", "Cortex layer IV" = "#6C468F", "Cortex layer V" = "#EE882D", "Cortex layer VI" = "#6E468E",
                      "Retrospinal area" = "#804C22", "Retrospinal area 1" = "#804C22", "Retrospinal area 2" = "#804C22", "Cortical subplate" = "#FFCF00", "Outer cortical plate" = "#88B3E3", "Inner cortical plate" = "#6C468F",
                      "CA1 & CA3" = "#3E509B", "CA1-CA3" = "#3E509B", "CA1 & CA2" = "#3E509B", "CA3" = "#3E509B",  "CA1-CA3 (Pyramidal layer)" = "#C6B2CD", "CA1 & CA3 (Pyramidal layer)" = "#C6B2CD",
                      "Dentate gyrus" = "#33A6C2", "Molecular layer" = "#C6B2CD", "Stratum radiatum" = "#C6B2CD", "Stratum oriens" = "#C6B2CD", "Hypothalamus" = "#01733A","Hypothalamus (Ventromedial nucleus)"= "#C6B2CD",
                      "Thalamic reticular nucleus" = "#73AD4B", "Globus pallidus" = "#FFC676", "Choroid plexus" = "#CEC02D", "Thalamus 1" = "#4072B6",
                      "Thalamus 2 & 3" = "#FBA49B", "Ventricle" = "#878339", "White matter" = "#CB392F",
                      "Piriform area" = "#f46d43", "Midbrain" = "#9426A1", "Substantia nigra" = "#7fbc41",
                      "Pons" = "#80cdc1", "Retrohippocampal region" = "#bf812d", "Immune cells" = "#fb9a99", "Cerebrovasculature" = "#000000",
                      "Cerebellum" = "#ccebc5",
                      "Tissue border" = "#FFFFFF", "Unknown" = "#000000")

OUTPUT_PATH <- "/local/stomics_aging_mouse_brain/results/Figures/S7"

composition_piechart <- function(tissue.obj, ccolors){
  comp_all <- data.frame(table(tissue.obj$cluster_annotation))
  setorder(comp_all, -Freq)
  comp_all$Var1 <- factor(comp_all$Var1,levels=unique(comp_all$Var1))
  p1 <- ggplot(comp_all, aes(x="", y=Freq, fill=Var1)) +
    geom_bar(stat="identity", width=1, color="white") +
    scale_fill_manual("Annotated cluster", labels=function(x){str_wrap(x,width=30)}, values=ccolors) +
    coord_polar("y", start=0, direction=-1) +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5, size=10), legend.title = element_text(size=10), legend.text = element_text(size=8), legend.key.size = unit(0.1, 'cm')) +
    guides(fill = guide_legend(ncol=2))
  return(p1)
}


brain1 <- readRDS(paste0("/local/stomics_preprocessing_pipeline/results/integrated_seurat/integrated_objects/bin200/brain1.rds"))
Idents(brain1) <- brain1$seurat_clusters
umap_brain1 <- DimPlot(brain1, reduction="umap", cols=Clusters_alt) + labs(x="UMAP 1", y="UMAP 2", color="Expression cluster", title="Brain1") + theme(aspect.ratio=1, legend.title = element_text(size=10), legend.text = element_text(size=8), legend.key.size = unit(0.1, 'cm'), plot.title = element_text(hjust = 0.5)) + guides(color = guide_legend(override.aes = list(size = 0.5)))
ggsave("STOmics_Brain1_integrated_UMAP_colored_by_Seurat_cluster_recolored.pdf", plot = umap_brain1, device = "pdf", path = OUTPUT_PATH, width = 4, height=4, dpi = 300)

brain2 <- readRDS(paste0("/local/stomics_preprocessing_pipeline/results/integrated_seurat/integrated_objects/bin200/brain2.rds"))
Idents(brain2) <- brain2$seurat_clusters
umap_brain2 <- DimPlot(brain2, reduction="umap", cols=Clusters_alt) + labs(x="UMAP 1", y="UMAP 2", color="Expression cluster", title="Brain2") + theme(aspect.ratio=1, legend.title = element_text(size=10), legend.text = element_text(size=8), legend.key.size = unit(0.1, 'cm'), plot.title = element_text(hjust = 0.5)) + guides(color = guide_legend(override.aes = list(size = 0.5)))
ggsave("STOmics_Brain2_integrated_UMAP_colored_by_Seurat_cluster_recolored.pdf", plot = umap_brain2, device = "pdf", path = OUTPUT_PATH, width = 4, height=4, dpi = 300)

brain3 <- readRDS(paste0("/local/stomics_preprocessing_pipeline/results/integrated_seurat/integrated_objects/bin200/brain3.rds"))
Idents(brain3) <- brain3$seurat_clusters
umap_brain3 <- DimPlot(brain3, reduction="umap", cols=Clusters_alt) + labs(x="UMAP 1", y="UMAP 2", color="Expression cluster", title="Brain3") + theme(aspect.ratio=1, legend.title = element_text(size=10), legend.text = element_text(size=8), legend.key.size = unit(0.1, 'cm'), plot.title = element_text(hjust = 0.5)) + guides(color = guide_legend(override.aes = list(size = 0.5)))
ggsave("STOmics_Brain3_integrated_UMAP_colored_by_Seurat_cluster_recolored.pdf", plot = umap_brain3, device = "pdf", path = OUTPUT_PATH, width = 4, height=4, dpi = 300)

brain4 <- readRDS(paste0("/local/stomics_preprocessing_pipeline/results/integrated_seurat/integrated_objects/bin200/brain4.rds"))
Idents(brain4) <- brain4$seurat_clusters
umap_brain4 <- DimPlot(brain4, reduction="umap", cols=Clusters_alt) + labs(x="UMAP 1", y="UMAP 2", color="Expression cluster", title="Brain4") + theme(aspect.ratio=1, legend.title = element_text(size=10), legend.text = element_text(size=8), legend.key.size = unit(0.1, 'cm'), plot.title = element_text(hjust = 0.5)) + guides(color = guide_legend(override.aes = list(size = 0.5)))
ggsave("STOmics_Brain4_integrated_UMAP_colored_by_Seurat_cluster_recolored.pdf", plot = umap_brain4, device = "pdf", path = OUTPUT_PATH, width = 4, height=4, dpi = 300)

brain5 <- readRDS(paste0("/local/stomics_preprocessing_pipeline/results/integrated_seurat/integrated_objects/bin200/brain5.rds"))
Idents(brain5) <- brain5$seurat_clusters
umap_brain5 <- DimPlot(brain5, reduction="umap", cols=Clusters_alt) + labs(x="UMAP 1", y="UMAP 2", color="Expression cluster", title="Brain5") + theme(aspect.ratio=1, legend.title = element_text(size=10), legend.text = element_text(size=8), legend.key.size = unit(0.1, 'cm'), plot.title = element_text(hjust = 0.5)) + guides(color = guide_legend(override.aes = list(size = 0.5)))
ggsave("STOmics_Brain5_integrated_UMAP_colored_by_Seurat_cluster_recolored.pdf", plot = umap_brain5, device = "pdf", path = OUTPUT_PATH, width = 4, height=4, dpi = 300)


brain1 <- readRDS("/local/stomics_aging_mouse_brain/results/annotated_objects/bin200/brain1_annotated.rds") 
comp_brain1 <- composition_piechart(brain1, Brain_clusters) + ggtitle("Brain1")
ggsave("Spot_cluster_piechart_Brain1.pdf", plot=comp_brain1, device = "pdf", path=OUTPUT_PATH, width = 5, height=2, dpi=300)

brain2 <- readRDS("/local/stomics_aging_mouse_brain/results/annotated_objects/bin200/brain2_annotated.rds") 
comp_brain2 <- composition_piechart(brain2, Brain_clusters) + ggtitle("Brain2")
ggsave("Spot_cluster_piechart_Brain2.pdf", plot=comp_brain2, device = "pdf", path=OUTPUT_PATH, width = 5, height=2, dpi=300)

brain3 <- readRDS("/local/stomics_aging_mouse_brain/results/annotated_objects/bin200/brain3_annotated.rds") 
comp_brain3 <- composition_piechart(brain3, Brain_clusters) + ggtitle("Brain3")
ggsave("Spot_cluster_piechart_Brain3.pdf", plot=comp_brain3, device = "pdf", path=OUTPUT_PATH, width = 5, height=2, dpi=300)

brain4 <- readRDS("/local/stomics_aging_mouse_brain/results/annotated_objects/bin200/brain4_annotated.rds") 
comp_brain4 <- composition_piechart(brain4, Brain_clusters) + ggtitle("Brain4")
ggsave("Spot_cluster_piechart_Brain4.pdf", plot=comp_brain4, device = "pdf", path=OUTPUT_PATH, width = 5, height=2, dpi=300)

brain5 <- readRDS("/local/stomics_aging_mouse_brain/results/annotated_objects/bin200/brain5_annotated.rds") 
comp_brain5 <- composition_piechart(brain5, Brain_clusters) + ggtitle("Brain5")
ggsave("Spot_cluster_piechart_Brain5.pdf", plot=comp_brain5, device = "pdf", path=OUTPUT_PATH, width = 5, height=2, dpi=300)
