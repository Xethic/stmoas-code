# Note: Load env. seurat_v4_stmoas before running this script
library(reticulate)
Sys.unsetenv("RETICULATE_PYTHON")
use_condaenv("seurat_v4_stmoas", required=T)

BASE_PATH <- "Scripts"
source(file.path(BASE_PATH, "helpers/dependencies.R"))
source(file.path(BASE_PATH, "helpers/paths.R"))
source(file.path(BASE_PATH, "helpers/constants.R"))
source(file.path(BASE_PATH, "helpers/colors.R"))
source(file.path(BASE_PATH, "helpers/helpers.R"))
source(file.path(BASE_PATH, "helpers/plot_spatial.R"))

# Load script-specific libraries
library(data.table)
OUTPUT_PATH <- file.path("Figures", "Figure_3")

# Load all integrated objects from the aging cohort
integrated_files <- list.files(path=file.path(PIPELINE_OUTPUTS_INF$integrated, "filtered"), pattern = "*_cleaned_annotated_rev2.rds", full.names = T)
names(integrated_files) <- unlist(tstrsplit(basename(integrated_files), "_", keep=c(1)))
integrated_objects <- pblapply(integrated_files, readRDS, cl=2)

# Fix seed
set.seed(42)

##
# Plot number of spots per tissue and group
sample_stats <- rbindlist(lapply(integrated_objects, function(obj) {return(as.data.table(table(obj$Group, obj$Sample)))}), idcol="Tissue")
setnames(sample_stats, 2:4, c("Group", "Sample", "Number of spots"))
sample_stats <- sample_stats[sample_stats$`Number of spots` > 0,]
sample_stats$Group <- recode(sample_stats$Group, `ctrl` = "Controls", `day6` = "Infection Day6")
sample_stats$Group <- factor(sample_stats$Group, levels=c("Controls", "Infection Day6"))
sample_stats$Plotgroup <- interaction(sample_stats$Tissue, sample_stats$Group, sep=".")
setorder(sample_stats, Plotgroup)

sample_stats_spots <- ggplot(sample_stats, aes(Group, `Number of spots`, fill=Plotgroup)) +
  facet_grid(. ~ Tissue) +
  geom_boxplot() +
  geom_point(shape=21, color="black", position="dodge") +
  scale_fill_manual(values=unlist(palettes$Groups)) +
  theme_classic() +
  theme(legend.position = "None", axis.text.x = element_text(hjust=1, angle = 45))

ggsave("Tissue_group_spot_counts_all_samples.pdf", plot = sample_stats_spots, device = "pdf", path = OUTPUT_PATH, width = 6, height=5, dpi = 300)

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

composition_piechart_grouped <- function(tissue.obj, ccolors){
  group_ctrl <- subset(tissue.obj, Group == "ctrl")
  comp_ctrl <- data.frame(table(group_ctrl$cluster_annotation))

  p1 <- ggplot(comp_ctrl, aes(x="", y=Freq, fill=Var1)) +
    geom_bar(stat="identity", width=1, color="white") +
    scale_fill_manual("Expression cluster", values=ccolors) +
    coord_polar("y", start=0, direction=-1) +
    ggtitle("Controls") +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5))

  group_day6 <- subset(tissue.obj, Group == "day6")
  comp_day6 <- data.frame(table(group_day6$cluster_annotation))

  p2 <- ggplot(comp_day6, aes(x="", y=Freq, fill=Var1)) +
    geom_bar(stat="identity", width=1, color="white") +
    scale_fill_manual("Expression cluster", values=ccolors) +
    coord_polar("y", start=0, direction=-1) +
    ggtitle("Day6 post-infection") +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5))

  return(p1 / p2 + plot_layout(guides = 'collect'))
}

##
brain_cluster_colors <- palettes$Brain_clusters
bulb_cluster_colors <- palettes$Bulb_clusters
kidney_cluster_colors <- get_cluster_colors(levels(integrated_objects$Kidney))
liver_cluster_colors <- get_cluster_colors(levels(integrated_objects$Liver))
lung_cluster_colors <- get_cluster_colors(levels(integrated_objects$Lung))

# Plot UMAP for each tissue
umap_brain <- DimPlot(integrated_objects$Brain, group.by = "seurat_clusters", cols=palettes$Clusters_alt) + labs(x="UMAP 1", y="UMAP 2", color="Expression cluster", title="Brain") + theme(aspect.ratio=1, legend.title = element_text(size=10), legend.text = element_text(size=8), legend.key.size = unit(0.1, 'cm')) + guides(color = guide_legend(override.aes = list(size = 0.5)))
ggsave("Brain_integrated_UMAP_colored_by_Seurat_cluster_recolored.pdf", plot = umap_brain, device = "pdf", path = OUTPUT_PATH, width = 4, height=4, dpi = 300)

umap_bulb <- DimPlot(integrated_objects$Bulb, group.by = "seurat_clusters", cols=palettes$Clusters_alt) + labs(x="UMAP 1", y="UMAP 2", color="Expression cluster", title="Olfactory Bulb") + theme(aspect.ratio=1, legend.title = element_text(size=10), legend.text = element_text(size=8), legend.key.size = unit(0.1, 'cm')) + guides(color = guide_legend(override.aes = list(size = 0.5)))
ggsave("Bulb_integrated_UMAP_colored_by_Seurat_cluster_recolored.pdf", plot = umap_bulb, device = "pdf", path = OUTPUT_PATH, width = 4, height=4, dpi = 300)

umap_kidney <- DimPlot(integrated_objects$Kidney, group.by = "seurat_clusters", cols=palettes$Clusters_alt) + labs(x="UMAP 1", y="UMAP 2", color="Expression cluster", title="Kidney") + theme(aspect.ratio=1, legend.title = element_text(size=10), legend.text = element_text(size=8), legend.key.size = unit(0.1, 'cm')) + guides(color = guide_legend(override.aes = list(size = 0.5)))
ggsave("Kidney_integrated_UMAP_colored_by_Seurat_cluster_recolored.pdf", plot = umap_kidney, device = "pdf", path = OUTPUT_PATH, width = 4, height=4, dpi = 300)

umap_liver <- DimPlot(integrated_objects$Liver, group.by = "seurat_clusters", cols=palettes$Clusters_alt) + labs(x="UMAP 1", y="UMAP 2", color="Expression cluster", title="Liver") + theme(aspect.ratio=1, legend.title = element_text(size=10), legend.text = element_text(size=8), legend.key.size = unit(0.1, 'cm')) + guides(color = guide_legend(override.aes = list(size = 0.5)))
ggsave("Liver_integrated_UMAP_colored_by_Seurat_cluster_recolored.pdf", plot = umap_liver, device = "pdf", path = OUTPUT_PATH, width = 4, height=4, dpi = 300)

umap_lung <- DimPlot(integrated_objects$Lung, group.by = "seurat_clusters", cols=palettes$Clusters_alt) + labs(x="UMAP 1", y="UMAP 2", color="Expression cluster", title="Lung") + theme(aspect.ratio=1, legend.title = element_text(size=10), legend.text = element_text(size=8), legend.key.size = unit(0.1, 'cm')) + guides(color = guide_legend(override.aes = list(size = 0.5)))
ggsave("Lung_integrated_UMAP_colored_by_Seurat_cluster_recolored.pdf", plot = umap_lung, device = "pdf", path = OUTPUT_PATH, width = 4, height=4, dpi = 300)

##
# Plot pie chart with cluster annotation for each tissue
comp_brain <- composition_piechart(integrated_objects$Brain, brain_cluster_colors) + ggtitle("Brain")
ggsave("Spot_cluster_piechart_Brain.pdf", plot=comp_brain, device = "pdf", path=OUTPUT_PATH, width = 5, height=2, dpi=300)
comp_group_brain <- composition_piechart_grouped(integrated_objects$Brain, brain_cluster_colors) + plot_annotation('Brain',theme=theme(plot.title=element_text(hjust=0.5)))
ggsave("Spot_cluster_piechart_by_group_Brain.pdf", plot=comp_group_brain, device = "pdf", path=OUTPUT_PATH, width = 6, height=6, dpi=300)

comp_bulb <- composition_piechart(integrated_objects$Bulb, bulb_cluster_colors) + ggtitle("Olfactory Bulb")
ggsave("Spot_cluster_piechart_Bulb.pdf", plot=comp_bulb, device = "pdf", path=OUTPUT_PATH, width = 5, height=2, dpi=300)
comp_group_bulb <- composition_piechart_grouped(integrated_objects$Bulb, bulb_cluster_colors) + plot_annotation('Olfactory Bulb',theme=theme(plot.title=element_text(hjust=0.5)))
ggsave("Spot_cluster_piechart_by_group_Bulb.pdf", plot=comp_group_bulb, device = "pdf", path=OUTPUT_PATH, width = 6, height=6, dpi=300)

comp_kidney <- composition_piechart(integrated_objects$Kidney, kidney_cluster_colors) + ggtitle("Kidney")
ggsave("Spot_cluster_piechart_Kidney.pdf", plot=comp_kidney, device = "pdf", path=OUTPUT_PATH, width = 5, height=2, dpi=300)
comp_group_kidney <- composition_piechart_grouped(integrated_objects$Kidney, kidney_cluster_colors) + plot_annotation('Kidney',theme=theme(plot.title=element_text(hjust=0.5)))
ggsave("Spot_cluster_piechart_by_group_Kidney.pdf", plot=comp_group_kidney, device = "pdf", path=OUTPUT_PATH, width = 6, height=6, dpi=300)

comp_liver <- composition_piechart(integrated_objects$Liver, liver_cluster_colors) + ggtitle("Liver")
ggsave("Spot_cluster_piechart_Liver.pdf", plot=comp_liver, device = "pdf", path=OUTPUT_PATH, width = 5, height=2, dpi=300)
comp_group_liver <- composition_piechart_grouped(integrated_objects$Liver, liver_cluster_colors) + plot_annotation('Liver',theme=theme(plot.title=element_text(hjust=0.5)))
ggsave("Spot_cluster_piechart_by_group_Liver.pdf", plot=comp_group_liver, device = "pdf", path=OUTPUT_PATH, width = 6, height=6, dpi=300)

comp_lung <- composition_piechart(integrated_objects$Lung, lung_cluster_colors) + ggtitle("Lung")
ggsave("Spot_cluster_piechart_Lung.pdf", plot=comp_lung, device = "pdf", path=OUTPUT_PATH, width = 5, height=2, dpi=300)
comp_group_lung <- composition_piechart_grouped(integrated_objects$Lung, lung_cluster_colors) + plot_annotation('Lung',theme=theme(plot.title=element_text(hjust=0.5)))
ggsave("Spot_cluster_piechart_by_group_Lung.pdf", plot=comp_group_lung, device = "pdf", path=OUTPUT_PATH, width = 6, height=6, dpi=300)

##
# Plot one representative sample for each tissue
spatial_brain <- plot_SpatialDimPlot_clean(integrated_objects$Brain, group.by = "cluster_annotation", cols=brain_cluster_colors, ncol = 1, crop = F, images=c("INF_H303_M_Ctrl_Brain_GEX53_A1"), title="Spatial expression cluster", plot_titles=list("Mouse brain representative", ""))
ggsave("INF_spatial_cluster_annotation_representative_example_Brain.pdf", plot=spatial_brain, device = "pdf", path=OUTPUT_PATH, width = 12, height=5, dpi=300)

spatial_bulb <- plot_SpatialDimPlot_clean(integrated_objects$Bulb, group.by = "cluster_annotation", cols=bulb_cluster_colors, ncol = 1, crop = F, images=c("INF_H304_M_Ctrl_Bulb_GEX52_C1"), title="Spatial expression cluster", plot_titles=list("Mouse olfactory bulb representative", ""))
ggsave("INF_spatial_cluster_annotation_representative_example_Bulb.pdf", plot=spatial_bulb, device = "pdf", path=OUTPUT_PATH, width = 12, height=5, dpi=300)

spatial_kidney <- plot_SpatialDimPlot_clean(integrated_objects$Kidney, group.by = "cluster_annotation", cols=kidney_cluster_colors, ncol = 1, crop = F, images=c("INF_H308_F_Ctrl_Kidney_GEX48_C1"), title="Spatial expression cluster", plot_titles=list("Mouse kidney representative", ""))
ggsave("INF_spatial_cluster_annotation_representative_example_Kidney.pdf", plot=spatial_kidney, device = "pdf", path=OUTPUT_PATH, width = 12, height=5, dpi=300)

spatial_liver <- plot_SpatialDimPlot_clean(integrated_objects$Liver, group.by = "cluster_annotation", cols=liver_cluster_colors, ncol = 1, crop = F, images=c("INF_H309_F_Day6_Liver_GEX46_A1"), title="Spatial expression cluster", plot_titles=list("Mouse liver representative", ""))
ggsave("INF_spatial_cluster_annotation_representative_example_Liver.pdf", plot=spatial_liver, device = "pdf", path=OUTPUT_PATH, width = 12, height=5, dpi=300)

spatial_lung <- plot_SpatialDimPlot_clean(integrated_objects$Lung, group.by = "cluster_annotation", cols=lung_cluster_colors, ncol = 1, crop = F, images=c("INF_H299_M_Day6_Lung_GEX50_B1"), title="Spatial expression cluster", plot_titles=list("Mouse lung representative", ""))
ggsave("INF_spatial_cluster_annotation_representative_example_Lung.pdf", plot=spatial_lung, device = "pdf", path=OUTPUT_PATH, width = 12, height=5, dpi=300)

##
# Plot all annotated spatial samples for each tissue
spatial_annotation_plot_brain <- plot_SpatialDimPlot_clean(integrated_objects$Brain, title="Clusters", group.by = "cluster_annotation", cols=palettes$Brain_clusters, ncol=4, images=levels(integrated_objects$Brain$Sample), plot_titles=tstrsplit(levels(integrated_objects$Brain$Sample), "_", keep=c(4, 3)), stroke=0.1) + plot_annotation('Infected Brain', theme=theme(plot.title=element_text(hjust=0.5, size=24)))
ggsave("INF_Brain_clustering_annotation_over_integrated_sample_images_by_group.pdf", spatial_annotation_plot_brain, device = "pdf", path = OUTPUT_PATH, width = 15, height=5, dpi = 300)

spatial_annotation_plot_bulb <- plot_SpatialDimPlot_clean(integrated_objects$Bulb, title="Clusters", group.by = "cluster_annotation", cols=palettes$Bulb_clusters, ncol=4, images=levels(integrated_objects$Bulb$Sample), plot_titles=tstrsplit(levels(integrated_objects$Bulb$Sample), "_", keep=c(4, 3)), stroke=0.1) + plot_annotation('Infected Olfactory Bulb', theme=theme(plot.title=element_text(hjust=0.5, size=24)))
ggsave("INF_Bulb_clustering_annotation_over_integrated_sample_images_by_group.pdf", spatial_annotation_plot_bulb, device = "pdf", path = OUTPUT_PATH, width = 15, height=5, dpi = 300)

spatial_annotation_plot_kidney <- plot_SpatialDimPlot_clean(integrated_objects$Kidney, title="Clusters", group.by = "cluster_annotation", cols=kidney_cluster_colors, ncol=5, images=levels(integrated_objects$Kidney$Sample), plot_titles=tstrsplit(levels(integrated_objects$Kidney$Sample), "_", keep=c(4, 3)), stroke=0.1) + plot_annotation('Infected Kidney', theme=theme(plot.title=element_text(hjust=0.5, size=24)))
ggsave("INF_Kidney_clustering_annotation_over_integrated_sample_images_by_group.pdf", spatial_annotation_plot_kidney, device = "pdf", path = OUTPUT_PATH, width = 15, height=5, dpi = 300)

spatial_annotation_plot_liver <- plot_SpatialDimPlot_clean(integrated_objects$Liver, title="Clusters", group.by = "cluster_annotation", cols=liver_cluster_colors, ncol=5, images=levels(integrated_objects$Liver$Sample), plot_titles=tstrsplit(levels(integrated_objects$Liver$Sample), "_", keep=c(4, 3)), stroke=0.1) + plot_annotation('Infected Liver', theme=theme(plot.title=element_text(hjust=0.5, size=24)))
ggsave("INF_Liver_clustering_annotation_over_integrated_sample_images_by_group.pdf", spatial_annotation_plot_liver, device = "pdf", path = OUTPUT_PATH, width = 15, height=5, dpi = 300)

spatial_annotation_plot_lung <- plot_SpatialDimPlot_clean(integrated_objects$Lung, title="Clusters", group.by = "cluster_annotation", cols=lung_cluster_colors, ncol=4, images=levels(integrated_objects$Lung$Sample), plot_titles=tstrsplit(levels(integrated_objects$Lung$Sample), "_", keep=c(4, 3)), stroke=0.1) + plot_annotation('Infected Lung', theme=theme(plot.title=element_text(hjust=0.5, size=24)))
ggsave("INF_Lung_clustering_annotation_over_integrated_sample_images_by_group.pdf", spatial_annotation_plot_lung, device = "pdf", path = OUTPUT_PATH, width = 15, height=5, dpi = 300)

## Plot specific genes
VlnPlot(integrated_objects$Lung, features = c("mm39-C1qa", "mm39-C2", "mm39-C3", "mm39-C4a", "mm39-C4b", "mm39-Hc"), assay = "Spatial", group.by = "Sample", split.by = "Group")

VlnPlot(integrated_objects$Brain, features = c("mm39-C4b"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Bulb, features = c("mm39-C4b"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Kidney, features = c("mm39-C4b"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Liver, features = c("mm39-C4b"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Lung, features = c("mm39-C4b"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")

VlnPlot(integrated_objects$Brain, features = c("mm39-Serpina3n", "mm39-Serpina1d", "mm39-Serpina1e"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Bulb, features = c("mm39-Serpina3n", "mm39-Serpina1d", "mm39-Serpina1e"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Kidney, features = c("mm39-Serpina3n", "mm39-Serpina1d", "mm39-Serpina1e"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Liver, features = c("mm39-Serpina3n", "mm39-Serpina1d", "mm39-Serpina1e"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Lung, features = c("mm39-Serpina3n", "mm39-Serpina1d", "mm39-Serpina1e"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")

VlnPlot(integrated_objects$Liver, features = c("mm39-Tsku", "mm39-Sgk1", "mm39-Ttr"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
