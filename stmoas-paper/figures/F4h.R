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

OUTPUT_PATH <- "/local/"


## BRAIN1

# Young
brain1_C2_start <- readRDS(paste0("/local/"))
brain1_C2 = CreateSeuratObject(brain1_C2_start@assays$Spatial@counts)
brain1_C2@reductions$spatial = brain1_C2_start@reductions$spatial
brain1_C2 <- transform_coordinates(brain1_C2, 95, mirror_x = TRUE)
brain1_C2 <- NormalizeData(brain1_C2, normalization.method = "LogNormalize", assay = "RNA")




C4b_young <- FeaturePlot(brain1_C2, "C4b", reduction = "spatial") + ylim(-7000, 7000) + xlim(-7000, 7000) +
  scale_color_gradientn(colors = c("#f7fbff", "#7fcdbb", "#2c7fb8", "#053061"), limits = c(0, 6)) + 
  labs(x="Spatial Dim 1", y="Spatial Dim 2") +
  ylim(-7000, 7000) + 
  xlim(-7000, 7000)
ggsave("Brain1_bin20_C4b_young.pdf", plot = C4b_young, device = "pdf", path = OUTPUT_PATH, width = 12, height=10, dpi = 300)

Apoe_young <- FeaturePlot(brain1_C2, "Apoe", reduction = "spatial") + ylim(-7000, 7000) + xlim(-7000, 7000) +
  scale_color_gradientn(colors = c("#f7fbff", "#7fcdbb", "#2c7fb8", "#053061"), limits = c(0, 6)) + 
  labs(x="Spatial Dim 1", y="Spatial Dim 2") +
  ylim(-7000, 7000) + 
  xlim(-7000, 7000)
ggsave("Brain1_bin20_Apoe_young.pdf", plot = Apoe_young, device = "pdf", path = OUTPUT_PATH, width = 12, height=10, dpi = 300)

Gfap_young <- FeaturePlot(brain1_C2, "Gfap", reduction = "spatial") + ylim(-7000, 7000) + xlim(-7000, 7000) +
  scale_color_gradientn(colors = c("#f7fbff", "#7fcdbb", "#2c7fb8", "#053061"), limits = c(0, 6)) + 
  labs(x="Spatial Dim 1", y="Spatial Dim 2") +
  ylim(-7000, 7000) + 
  xlim(-7000, 7000)
ggsave("Brain1_bin20_Gfap_young.pdf", plot = Gfap_young, device = "pdf", path = OUTPUT_PATH, width = 12, height=10, dpi = 300)

Mbp_young <- FeaturePlot(brain1_C2, "Mbp", reduction = "spatial") + ylim(-7000, 7000) + xlim(-7000, 7000) +
  scale_color_gradientn(colors = c("#f7fbff", "#7fcdbb", "#2c7fb8", "#053061"), limits = c(0, 6)) + 
  labs(x="Spatial Dim 1", y="Spatial Dim 2") +
  ylim(-7000, 7000) + 
  xlim(-7000, 7000)
ggsave("Brain1_bin20_Mbp_young.pdf", plot = Mbp_young, device = "pdf", path = OUTPUT_PATH, width = 12, height=10, dpi = 300)

# Old
brain1_E4_start <- readRDS(paste0("/local/"))
brain1_E4 = CreateSeuratObject(brain1_E4_start@assays$Spatial@counts)
brain1_E4@reductions$spatial = brain1_E4_start@reductions$spatial
brain1_E4 <- transform_coordinates(brain1_E4, 90, mirror_x = TRUE)
brain1_E4 <- NormalizeData(brain1_E4, normalization.method = "LogNormalize", assay = "RNA")



C4b_old <- FeaturePlot(brain1_E4, "C4b", reduction = "spatial") +
  scale_color_gradientn(colors = c("#f7fbff", "#a8e6cf", "#56c7a1", "#3a7fa7", "#2b2a4f"), limits = c(0, 6)) + 
  labs(x="Spatial Dim 1", y="Spatial Dim 2") +
  ylim(-7000, 7000) + 
  xlim(-7000, 7000)
ggsave("Brain1_bin20_C4b_old.pdf", plot = C4b_old, device = "pdf", path = OUTPUT_PATH, width = 12, height=10, dpi = 300)

Apoe_old <- FeaturePlot(brain1_E4, "Apoe", reduction = "spatial") + ylim(-7000, 7000) + xlim(-7000, 7000) +
  scale_color_gradientn(colors = c("#f7fbff", "#7fcdbb", "#2c7fb8", "#053061"), limits = c(0, 6)) + 
  labs(x="Spatial Dim 1", y="Spatial Dim 2") +
  ylim(-7000, 7000) + 
  xlim(-7000, 7000)
ggsave("Brain1_bin20_Apoe_old.pdf", plot = Apoe_old, device = "pdf", path = OUTPUT_PATH, width = 12, height=10, dpi = 300)

Gfap_old <- FeaturePlot(brain1_E4, "Gfap", reduction = "spatial") + ylim(-7000, 7000) + xlim(-7000, 7000) +
  scale_color_gradientn(colors = c("#f7fbff", "#7fcdbb", "#2c7fb8", "#053061"), limits = c(0, 6)) + 
  labs(x="Spatial Dim 1", y="Spatial Dim 2") +
  ylim(-7000, 7000) + 
  xlim(-7000, 7000)
ggsave("Brain1_bin20_Gfap_old.pdf", plot = Gfap_old, device = "pdf", path = OUTPUT_PATH, width = 12, height=10, dpi = 300)

Mbp_old <- FeaturePlot(brain1_E4, "Mbp", reduction = "spatial") + ylim(-7000, 7000) + xlim(-7000, 7000) +
  scale_color_gradientn(colors = c("#f7fbff", "#7fcdbb", "#2c7fb8", "#053061"), limits = c(0, 6)) + 
  labs(x="Spatial Dim 1", y="Spatial Dim 2") +
  ylim(-7000, 7000) + 
  xlim(-7000, 7000)
ggsave("Brain1_bin20_Mbp_old.pdf", plot = Mbp_old, device = "pdf", path = OUTPUT_PATH, width = 12, height=10, dpi = 300)


## BRAIN2

# Young
brain2_C3_start <- readRDS(paste0("/local/"))
brain2_C3 = CreateSeuratObject(brain2_C3_start@assays$Spatial@counts)
brain2_C3@reductions$spatial = brain2_C3_start@reductions$spatial
brain2_C3 <- transform_coordinates(brain2_C3, 190, mirror_x = TRUE)
brain2_C3 <- NormalizeData(brain2_C3, normalization.method = "LogNormalize", assay = "RNA")


C4b_young_brain2 <- FeaturePlot(brain2_C3, "C4b", reduction = "spatial") + ylim(-7000, 7000) + xlim(-7000, 7000) +
  scale_color_gradientn(colors = c("#f7fbff", "#7fcdbb", "#2c7fb8", "#053061"), limits = c(0, 6)) + 
  labs(x="Spatial Dim 1", y="Spatial Dim 2") +
  ylim(-7000, 7000) + 
  xlim(-7000, 7000)
ggsave("Brain2_bin20_C4b_young.pdf", plot = C4b_young_brain2, device = "pdf", path = OUTPUT_PATH, width = 12, height=10, dpi = 300)

Apoe_young_brain2 <- FeaturePlot(brain2_C3, "Apoe", reduction = "spatial") + ylim(-7000, 7000) + xlim(-7000, 7000) +
  scale_color_gradientn(colors = c("#f7fbff", "#7fcdbb", "#2c7fb8", "#053061"), limits = c(0, 6)) + 
  labs(x="Spatial Dim 1", y="Spatial Dim 2") +
  ylim(-7000, 7000) + 
  xlim(-7000, 7000)
ggsave("Brain2_bin20_Apoe_young.pdf", plot = Apoe_young_brain2, device = "pdf", path = OUTPUT_PATH, width = 12, height=10, dpi = 300)

Gfap_young_brain2 <- FeaturePlot(brain2_C3, "Gfap", reduction = "spatial") + ylim(-7000, 7000) + xlim(-7000, 7000) +
  scale_color_gradientn(colors = c("#f7fbff", "#7fcdbb", "#2c7fb8", "#053061"), limits = c(0, 6)) + 
  labs(x="Spatial Dim 1", y="Spatial Dim 2") +
  ylim(-7000, 7000) + 
  xlim(-7000, 7000)
ggsave("Brain2_bin20_Gfap_young.pdf", plot = Gfap_young_brain2, device = "pdf", path = OUTPUT_PATH, width = 12, height=10, dpi = 300)

Mbp_young_brain2 <- FeaturePlot(brain2_C3, "Mbp", reduction = "spatial") + ylim(-7000, 7000) + xlim(-7000, 7000) +
  scale_color_gradientn(colors = c("#f7fbff", "#7fcdbb", "#2c7fb8", "#053061"), limits = c(0, 6)) + 
  labs(x="Spatial Dim 1", y="Spatial Dim 2") +
  ylim(-7000, 7000) + 
  xlim(-7000, 7000)
ggsave("Brain2_bin20_Mbp_young.pdf", plot = Mbp_young_brain2, device = "pdf", path = OUTPUT_PATH, width = 12, height=10, dpi = 300)



# Old
brain2_E6_start <- readRDS(paste0("/local/"))
brain2_E6 = CreateSeuratObject(brain2_E6_start@assays$Spatial@counts)
brain2_E6@reductions$spatial = brain2_E6_start@reductions$spatial
brain2_E6 <- transform_coordinates(brain2_E6, 65, mirror_x = TRUE)
brain2_E6 <- NormalizeData(brain2_E6, normalization.method = "LogNormalize", assay = "RNA")


C4b_old_brain2 <- FeaturePlot(brain2_E6, "C4b", reduction = "spatial") + ylim(-7000, 7000) + xlim(-7000, 7000) +
  scale_color_gradientn(colors = c("#f7fbff", "#7fcdbb", "#2c7fb8", "#053061"), limits = c(0, 6)) + 
  labs(x="Spatial Dim 1", y="Spatial Dim 2") +
  ylim(-7000, 7000) + 
  xlim(-7000, 7000)
ggsave("Brain2_bin20_C4b_old.pdf", plot = C4b_old_brain2, device = "pdf", path = OUTPUT_PATH, width = 12, height=10, dpi = 300)

Apoe_old_brain2 <- FeaturePlot(brain2_E6, "Apoe", reduction = "spatial") + ylim(-7000, 7000) + xlim(-7000, 7000) +
  scale_color_gradientn(colors = c("#f7fbff", "#7fcdbb", "#2c7fb8", "#053061"), limits = c(0, 6)) + 
  labs(x="Spatial Dim 1", y="Spatial Dim 2") +
  ylim(-7000, 7000) + 
  xlim(-7000, 7000)
ggsave("Brain2_bin20_Apoe_old.pdf", plot = Apoe_old_brain2, device = "pdf", path = OUTPUT_PATH, width = 12, height=10, dpi = 300)

Gfap_old_brain2 <- FeaturePlot(brain2_E6, "Gfap", reduction = "spatial") + ylim(-7000, 7000) + xlim(-7000, 7000) +
  scale_color_gradientn(colors = c("#f7fbff", "#7fcdbb", "#2c7fb8", "#053061"), limits = c(0, 6)) + 
  labs(x="Spatial Dim 1", y="Spatial Dim 2") +
  ylim(-7000, 7000) + 
  xlim(-7000, 7000)
ggsave("Brain2_bin20_Gfap_old.pdf", plot = Gfap_old_brain2, device = "pdf", path = OUTPUT_PATH, width = 12, height=10, dpi = 300)

Mbp_old_brain2 <- FeaturePlot(brain2_E6, "Mbp", reduction = "spatial") + ylim(-7000, 7000) + xlim(-7000, 7000) +
  scale_color_gradientn(colors = c("#f7fbff", "#7fcdbb", "#2c7fb8", "#053061"), limits = c(0, 6)) + 
  labs(x="Spatial Dim 1", y="Spatial Dim 2") +
  ylim(-7000, 7000) + 
  xlim(-7000, 7000)
ggsave("Brain2_bin20_Mbp_old.pdf", plot = Mbp_old_brain2, device = "pdf", path = OUTPUT_PATH, width = 12, height=10, dpi = 300)




