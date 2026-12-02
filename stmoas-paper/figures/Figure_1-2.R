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
OUTPUT_PATH <- file.path("Figures", "Figure_1")

# Load all integrated objects from the aging cohort
integrated_files <- list.files(path=file.path(PIPELINE_OUTPUTS$integrated, "filtered"), pattern = "*_cleaned_annotated_rev2.rds", full.names = T)
names(integrated_files) <- unlist(tstrsplit(basename(integrated_files), "_", keep=c(1)))
integrated_objects <- pblapply(integrated_files, readRDS, cl=2)

# Fix seed
set.seed(42)

##
# Plot number of spots per tissue and age
sample_stats <- rbindlist(lapply(integrated_objects, function(obj) {return(as.data.table(table(obj$Age, obj$Sample)))}), idcol="Tissue")
setnames(sample_stats, 2:4, c("Age", "Sample", "Number of spots"))
sample_stats <- sample_stats[sample_stats$`Number of spots` > 0,]
sample_stats$Age <- recode(sample_stats$Age, `17` = "Young", `73` = "Middle", `112` = "Old")
sample_stats$Age <- factor(sample_stats$Age, levels=c("Young", "Middle", "Old"))
sample_stats$Group <- interaction(sample_stats$Tissue, sample_stats$Age, sep=".")
setorder(sample_stats, Group)

sample_stats_spots <- ggplot(sample_stats, aes(Age, `Number of spots`, fill=Group)) +
  facet_grid(. ~ Tissue) +
  geom_boxplot() +
  geom_point(shape=21, color="black", position="dodge") +
  scale_fill_manual(values=unlist(palettes$Ages)) +
  theme_classic() +
  theme(legend.position = "None", axis.text.x = element_text(hjust=1, angle = 45))

ggsave("Tissue_age_spot_counts_all_samples.pdf", plot = sample_stats_spots, device = "pdf", path = OUTPUT_PATH, width = 6, height=5, dpi = 300)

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
  age_17 <- subset(tissue.obj, Age == 17)
  comp_17 <- data.frame(table(age_17$cluster_annotation))

  p1 <- ggplot(comp_17, aes(x="", y=Freq, fill=Var1)) +
    geom_bar(stat="identity", width=1, color="white") +
    scale_fill_manual("Expression cluster", values=ccolors) +
    coord_polar("y", start=0, direction=-1) +
    ggtitle("Age 17 weeks") +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5))

  age_73 <- subset(tissue.obj, Age == 73)
  comp_73 <- data.frame(table(age_73$cluster_annotation))

  p2 <- ggplot(comp_73, aes(x="", y=Freq, fill=Var1)) +
    geom_bar(stat="identity", width=1, color="white") +
    scale_fill_manual("Expression cluster", values=ccolors) +
    coord_polar("y", start=0, direction=-1) +
    ggtitle("Age 73 weeks") +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5))

  age_112 <- subset(tissue.obj, Age == 112)
  comp_112 <- data.frame(table(age_112$cluster_annotation))

  p3 <- ggplot(comp_112, aes(x="", y=Freq, fill=Var1)) +
    geom_bar(stat="identity", width=1, color="white") +
    scale_fill_manual("Expression cluster", values=ccolors) +
    coord_polar("y", start=0, direction=-1) +
    ggtitle("Age 112 weeks") +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5))

  return(p1 / p2 / p3 + plot_layout(guides = 'collect'))
}

##
# Generate color scale for all brain slices
#brain_cluster_colors <- get_cluster_colors(unique(c(levels(integrated_objects$Brain1), levels(integrated_objects$Brain2), levels(integrated_objects$Brain3), levels(integrated_objects$Brain4), levels(integrated_objects$Brain5))))
brain_cluster_colors <- palettes$Brain_clusters
heart_cluster_colors <- get_cluster_colors(levels(integrated_objects$Heart))
kidney_cluster_colors <- get_cluster_colors(levels(integrated_objects$Kidney))
liver_cluster_colors <- get_cluster_colors(levels(integrated_objects$Liver))
lung_cluster_colors <- get_cluster_colors(levels(integrated_objects$Lung))
spleen_cluster_colors <- get_cluster_colors(levels(integrated_objects$Spleen))

# Plot UMAP for each tissue
umap_brain1 <- DimPlot(integrated_objects$Brain1, group.by = "seurat_clusters", cols=palettes$Clusters_alt) + labs(x="UMAP 1", y="UMAP 2", color="Expression cluster", title="Brain1") + theme(aspect.ratio=1, legend.title = element_text(size=10), legend.text = element_text(size=8), legend.key.size = unit(0.1, 'cm')) + guides(color = guide_legend(override.aes = list(size = 0.5)))
ggsave("Brain1_integrated_UMAP_colored_by_Seurat_cluster_recolored.pdf", plot = umap_brain1, device = "pdf", path = OUTPUT_PATH, width = 4, height=4, dpi = 300)

umap_brain2 <- DimPlot(integrated_objects$Brain2, group.by = "seurat_clusters", cols=palettes$Clusters_alt) + labs(x="UMAP 1", y="UMAP 2", color="Expression cluster", title="Brain2") + theme(aspect.ratio=1, legend.title = element_text(size=10), legend.text = element_text(size=8), legend.key.size = unit(0.1, 'cm')) + guides(color = guide_legend(override.aes = list(size = 0.5)))
ggsave("Brain2_integrated_UMAP_colored_by_Seurat_cluster_recolored.pdf", plot = umap_brain2, device = "pdf", path = OUTPUT_PATH, width = 4, height=4, dpi = 300)

umap_brain3 <- DimPlot(integrated_objects$Brain3, group.by = "seurat_clusters", cols=palettes$Clusters_alt) + labs(x="UMAP 1", y="UMAP 2", color="Expression cluster", title="Brain3") + theme(aspect.ratio=1, legend.title = element_text(size=10), legend.text = element_text(size=8), legend.key.size = unit(0.1, 'cm')) + guides(color = guide_legend(override.aes = list(size = 0.5)))
ggsave("Brain3_integrated_UMAP_colored_by_Seurat_cluster_recolored.pdf", plot = umap_brain3, device = "pdf", path = OUTPUT_PATH, width = 4, height=4, dpi = 300)

umap_brain4 <- DimPlot(integrated_objects$Brain4, group.by = "seurat_clusters", cols=palettes$Clusters_alt) + labs(x="UMAP 1", y="UMAP 2", color="Expression cluster", title="Brain4") + theme(aspect.ratio=1, legend.title = element_text(size=10), legend.text = element_text(size=8), legend.key.size = unit(0.1, 'cm')) + guides(color = guide_legend(override.aes = list(size = 0.5)))
ggsave("Brain4_integrated_UMAP_colored_by_Seurat_cluster_recolored.pdf", plot = umap_brain4, device = "pdf", path = OUTPUT_PATH, width = 4, height=4, dpi = 300)

umap_brain5 <- DimPlot(integrated_objects$Brain5, group.by = "seurat_clusters", cols=palettes$Clusters_alt) + labs(x="UMAP 1", y="UMAP 2", color="Expression cluster", title="Brain5") + theme(aspect.ratio=1, legend.title = element_text(size=10), legend.text = element_text(size=8), legend.key.size = unit(0.1, 'cm')) + guides(color = guide_legend(override.aes = list(size = 0.5)))
ggsave("Brain5_integrated_UMAP_colored_by_Seurat_cluster_recolored.pdf", plot = umap_brain5, device = "pdf", path = OUTPUT_PATH, width = 4, height=4, dpi = 300)

umap_heart <- DimPlot(integrated_objects$Heart, group.by = "seurat_clusters", cols=palettes$Clusters_alt) + labs(x="UMAP 1", y="UMAP 2", color="Expression cluster", title="Heart") + theme(aspect.ratio=1, legend.title = element_text(size=10), legend.text = element_text(size=8), legend.key.size = unit(0.1, 'cm')) + guides(color = guide_legend(override.aes = list(size = 0.5)))
ggsave("Heart_integrated_UMAP_colored_by_Seurat_cluster_recolored.pdf", plot = umap_heart, device = "pdf", path = OUTPUT_PATH, width = 4, height=4, dpi = 300)

umap_kidney <- DimPlot(integrated_objects$Kidney, group.by = "seurat_clusters", cols=palettes$Clusters_alt) + labs(x="UMAP 1", y="UMAP 2", color="Expression cluster", title="Kidney") + theme(aspect.ratio=1, legend.title = element_text(size=10), legend.text = element_text(size=8), legend.key.size = unit(0.1, 'cm')) + guides(color = guide_legend(override.aes = list(size = 0.5)))
ggsave("Kidney_integrated_UMAP_colored_by_Seurat_cluster_recolored.pdf", plot = umap_kidney, device = "pdf", path = OUTPUT_PATH, width = 4, height=4, dpi = 300)

umap_liver <- DimPlot(integrated_objects$Liver, group.by = "seurat_clusters", cols=palettes$Clusters_alt) + labs(x="UMAP 1", y="UMAP 2", color="Expression cluster", title="Liver") + theme(aspect.ratio=1, legend.title = element_text(size=10), legend.text = element_text(size=8), legend.key.size = unit(0.1, 'cm')) + guides(color = guide_legend(override.aes = list(size = 0.5)))
ggsave("Liver_integrated_UMAP_colored_by_Seurat_cluster_recolored.pdf", plot = umap_liver, device = "pdf", path = OUTPUT_PATH, width = 4, height=4, dpi = 300)

umap_lung <- DimPlot(integrated_objects$Lung, group.by = "seurat_clusters", cols=palettes$Clusters_alt) + labs(x="UMAP 1", y="UMAP 2", color="Expression cluster", title="Lung") + theme(aspect.ratio=1, legend.title = element_text(size=10), legend.text = element_text(size=8), legend.key.size = unit(0.1, 'cm')) + guides(color = guide_legend(override.aes = list(size = 0.5)))
ggsave("Lung_integrated_UMAP_colored_by_Seurat_cluster_recolored.pdf", plot = umap_lung, device = "pdf", path = OUTPUT_PATH, width = 4, height=4, dpi = 300)

umap_spleen <- DimPlot(integrated_objects$Spleen, group.by = "seurat_clusters", cols=palettes$Clusters_alt) + labs(x="UMAP 1", y="UMAP 2", color="Expression cluster", title="Spleen") + theme(aspect.ratio=1, legend.title = element_text(size=10), legend.text = element_text(size=8), legend.key.size = unit(0.1, 'cm')) + guides(color = guide_legend(override.aes = list(size = 0.5)))
ggsave("Spleen_integrated_UMAP_colored_by_Seurat_cluster_recolored.pdf", plot = umap_spleen, device = "pdf", path = OUTPUT_PATH, width = 4, height=4, dpi = 300)

##
# Plot pie chart with cluster annotation for each tissue
comp_brain1 <- composition_piechart(integrated_objects$Brain1, brain_cluster_colors) + ggtitle("Brain1")
ggsave("Spot_cluster_piechart_Brain1.pdf", plot=comp_brain1, device = "pdf", path=OUTPUT_PATH, width = 5, height=2, dpi=300)
comp_age_brain1 <- composition_piechart_grouped(integrated_objects$Brain1, brain_cluster_colors) + plot_annotation('Brain1',theme=theme(plot.title=element_text(hjust=0.5)))
ggsave("Spot_cluster_piechart_by_age_Brain1.pdf", plot=comp_age_brain1, device = "pdf", path=OUTPUT_PATH, width = 6, height=6, dpi=300)

comp_brain2 <- composition_piechart(integrated_objects$Brain2, brain_cluster_colors) + ggtitle("Brain2")
ggsave("Spot_cluster_piechart_Brain2.pdf", plot=comp_brain2, device = "pdf", path=OUTPUT_PATH, width = 5, height=2, dpi=300)
comp_age_brain2 <- composition_piechart_grouped(integrated_objects$Brain2, brain_cluster_colors) + plot_annotation('Brain2',theme=theme(plot.title=element_text(hjust=0.5)))
ggsave("Spot_cluster_piechart_by_age_Brain2.pdf", plot=comp_age_brain2, device = "pdf", path=OUTPUT_PATH, width = 6, height=6, dpi=300)

comp_brain3 <- composition_piechart(integrated_objects$Brain3, brain_cluster_colors) + ggtitle("Brain3")
ggsave("Spot_cluster_piechart_Brain3.pdf", plot=comp_brain3, device = "pdf", path=OUTPUT_PATH, width = 5, height=2, dpi=300)
comp_age_brain3 <- composition_piechart_grouped(integrated_objects$Brain3, brain_cluster_colors) + plot_annotation('Brain3',theme=theme(plot.title=element_text(hjust=0.5)))
ggsave("Spot_cluster_piechart_by_age_Brain3.pdf", plot=comp_age_brain3, device = "pdf", path=OUTPUT_PATH, width = 6, height=6, dpi=300)

comp_brain4 <- composition_piechart(integrated_objects$Brain4, brain_cluster_colors) + ggtitle("Brain4")
ggsave("Spot_cluster_piechart_Brain4.pdf", plot=comp_brain4, device = "pdf", path=OUTPUT_PATH, width = 5, height=2, dpi=300)
comp_age_brain4 <- composition_piechart_grouped(integrated_objects$Brain4, brain_cluster_colors) + plot_annotation('Brain4',theme=theme(plot.title=element_text(hjust=0.5)))
ggsave("Spot_cluster_piechart_by_age_Brain4.pdf", plot=comp_age_brain4, device = "pdf", path=OUTPUT_PATH, width = 6, height=6, dpi=300)

comp_brain5 <- composition_piechart(integrated_objects$Brain5, brain_cluster_colors) + ggtitle("Brain5")
ggsave("Spot_cluster_piechart_Brain5.pdf", plot=comp_brain5, device = "pdf", path=OUTPUT_PATH, width = 5, height=2, dpi=300)
comp_age_brain5 <- composition_piechart_grouped(integrated_objects$Brain5, brain_cluster_colors) + plot_annotation('Brain5',theme=theme(plot.title=element_text(hjust=0.5)))
ggsave("Spot_cluster_piechart_by_age_Brain5.pdf", plot=comp_age_brain5, device = "pdf", path=OUTPUT_PATH, width = 6, height=6, dpi=300)

comp_heart <- composition_piechart(integrated_objects$Heart, heart_cluster_colors) + ggtitle("Heart")
ggsave("Spot_cluster_piechart_Heart.pdf", plot=comp_heart, device = "pdf", path=OUTPUT_PATH, width = 5, height=2, dpi=300)
comp_age_heart <- composition_piechart_grouped(integrated_objects$Heart, heart_cluster_colors) + plot_annotation('Heart',theme=theme(plot.title=element_text(hjust=0.5)))
ggsave("Spot_cluster_piechart_by_age_Heart.pdf", plot=comp_age_heart, device = "pdf", path=OUTPUT_PATH, width = 6, height=6, dpi=300)

comp_kidney <- composition_piechart(integrated_objects$Kidney, kidney_cluster_colors) + ggtitle("Kidney")
ggsave("Spot_cluster_piechart_Kidney.pdf", plot=comp_kidney, device = "pdf", path=OUTPUT_PATH, width = 5, height=2, dpi=300)
comp_age_kidney <- composition_piechart_grouped(integrated_objects$Kidney, kidney_cluster_colors) + plot_annotation('Kidney',theme=theme(plot.title=element_text(hjust=0.5)))
ggsave("Spot_cluster_piechart_by_age_Kidney.pdf", plot=comp_age_kidney, device = "pdf", path=OUTPUT_PATH, width = 6, height=6, dpi=300)

comp_liver <- composition_piechart(integrated_objects$Liver, liver_cluster_colors) + ggtitle("Liver")
ggsave("Spot_cluster_piechart_Liver.pdf", plot=comp_liver, device = "pdf", path=OUTPUT_PATH, width = 5, height=2, dpi=300)
comp_age_liver <- composition_piechart_grouped(integrated_objects$Liver, liver_cluster_colors) + plot_annotation('Liver',theme=theme(plot.title=element_text(hjust=0.5)))
ggsave("Spot_cluster_piechart_by_age_Liver.pdf", plot=comp_age_liver, device = "pdf", path=OUTPUT_PATH, width = 6, height=6, dpi=300)

comp_lung <- composition_piechart(integrated_objects$Lung, lung_cluster_colors) + ggtitle("Lung")
ggsave("Spot_cluster_piechart_Lung.pdf", plot=comp_lung, device = "pdf", path=OUTPUT_PATH, width = 5, height=2, dpi=300)
comp_age_lung <- composition_piechart_grouped(integrated_objects$Lung, lung_cluster_colors) + plot_annotation('Lung',theme=theme(plot.title=element_text(hjust=0.5)))
ggsave("Spot_cluster_piechart_by_age_Lung.pdf", plot=comp_age_lung, device = "pdf", path=OUTPUT_PATH, width = 6, height=6, dpi=300)

comp_spleen <- composition_piechart(integrated_objects$Spleen, spleen_cluster_colors) + ggtitle("Spleen")
ggsave("Spot_cluster_piechart_Spleen.pdf", plot=comp_spleen, device = "pdf", path=OUTPUT_PATH, width = 5, height=2, dpi=300)
comp_age_spleen <- composition_piechart_grouped(integrated_objects$Spleen, spleen_cluster_colors) + plot_annotation('Spleen',theme=theme(plot.title=element_text(hjust=0.5)))
ggsave("Spot_cluster_piechart_by_age_Spleen.pdf", plot=comp_age_spleen, device = "pdf", path=OUTPUT_PATH, width = 6, height=6, dpi=300)

##
# Plot one representative sample for each tissue
spatial_brain1 <- plot_SpatialDimPlot_clean(integrated_objects$Brain1, group.by = "cluster_annotation", cols=brain_cluster_colors, ncol = 1, crop = F, images=c("AGE_1_17_Brain1_GEX18_A1"), title="Spatial expression cluster", plot_titles=list("Mouse brain1 representative", ""))
ggsave("Spatial_cluster_annotation_representative_example_Brain1.pdf", plot=spatial_brain1, device = "pdf", path=OUTPUT_PATH, width = 12, height=5, dpi=300)

spatial_brain2 <- plot_SpatialDimPlot_clean(integrated_objects$Brain2, group.by = "cluster_annotation", cols=brain_cluster_colors, ncol = 1, crop = F, images=c("AGE_8_73_Brain2_GEX27_B1"), title="Spatial expression cluster", plot_titles=list("Mouse brain2 representative", ""))
ggsave("Spatial_cluster_annotation_representative_example_Brain2.pdf", plot=spatial_brain2, device = "pdf", path=OUTPUT_PATH, width = 12, height=5, dpi=300)

spatial_brain3 <- plot_SpatialDimPlot_clean(integrated_objects$Brain3, group.by = "cluster_annotation", cols=brain_cluster_colors, ncol = 1, crop = F, images=c("AGE_13_17_Brain3_GEX29_C1"), title="Spatial expression cluster", plot_titles=list("Mouse brain3 representative", ""))
ggsave("Spatial_cluster_annotation_representative_example_Brain3.pdf", plot=spatial_brain3, device = "pdf", path=OUTPUT_PATH, width = 12, height=5, dpi=300)

spatial_brain4 <- plot_SpatialDimPlot_clean(integrated_objects$Brain4, group.by = "cluster_annotation", cols=brain_cluster_colors, ncol = 1, crop = F, images=c("AGE_15_112_Brain4_GEX32_D1"), title="Spatial expression cluster", plot_titles=list("Mouse brain4 representative", ""))
ggsave("Spatial_cluster_annotation_representative_example_Brain4.pdf", plot=spatial_brain4, device = "pdf", path=OUTPUT_PATH, width = 12, height=5, dpi=300)

spatial_brain5 <- plot_SpatialDimPlot_clean(integrated_objects$Brain5, group.by = "cluster_annotation", cols=brain_cluster_colors, ncol = 1, crop = F, images=c("AGE_2_73_Brain5_GEX21_C1"), title="Spatial expression cluster", plot_titles=list("Mouse brain5 representative", ""))
ggsave("Spatial_cluster_annotation_representative_example_Brain5.pdf", plot=spatial_brain5, device = "pdf", path=OUTPUT_PATH, width = 12, height=5, dpi=300)

spatial_heart <- plot_SpatialDimPlot_clean(integrated_objects$Heart, group.by = "cluster_annotation", cols=heart_cluster_colors, ncol = 1, crop = F, images=c("AGE_8_73_Heart_GEX42_C1"), title="Spatial expression cluster", plot_titles=list("Mouse heart representative", ""))
ggsave("Spatial_cluster_annotation_representative_example_Heart.pdf", plot=spatial_heart, device = "pdf", path=OUTPUT_PATH, width = 12, height=5, dpi=300)

spatial_kidney <- plot_SpatialDimPlot_clean(integrated_objects$Kidney, group.by = "cluster_annotation", cols=kidney_cluster_colors, ncol = 1, crop = F, images=c("AGE_10_17_Kidney_GEX8_C1"), title="Spatial expression cluster", plot_titles=list("Mouse kidney representative", ""))
ggsave("Spatial_cluster_annotation_representative_example_Kidney.pdf", plot=spatial_kidney, device = "pdf", path=OUTPUT_PATH, width = 12, height=5, dpi=300)

spatial_liver <- plot_SpatialDimPlot_clean(integrated_objects$Liver, group.by = "cluster_annotation", cols=liver_cluster_colors, ncol = 1, crop = F, images=c("AGE_13_17_Liver_GEX39_A1"), title="Spatial expression cluster", plot_titles=list("Mouse liver representative", ""))
ggsave("Spatial_cluster_annotation_representative_example_Liver.pdf", plot=spatial_liver, device = "pdf", path=OUTPUT_PATH, width = 12, height=5, dpi=300)

spatial_lung <- plot_SpatialDimPlot_clean(integrated_objects$Lung, group.by = "cluster_annotation", cols=lung_cluster_colors, ncol = 1, crop = F, images=c("AGE_7_17_Lung_GEX4_A1"), title="Spatial expression cluster", plot_titles=list("Mouse lung representative", ""))
ggsave("Spatial_cluster_annotation_representative_example_Lung.pdf", plot=spatial_lung, device = "pdf", path=OUTPUT_PATH, width = 12, height=5, dpi=300)

spatial_spleen <- plot_SpatialDimPlot_clean(integrated_objects$Spleen, group.by = "cluster_annotation", cols=spleen_cluster_colors, ncol = 1, crop = T, images=c("AGE_3_112_Spleen_GEX44_D1"), title="Spatial expression cluster", plot_titles=list("Mouse spleen representative", ""))
ggsave("Spatial_cluster_annotation_representative_example_Spleen.pdf", plot=spatial_spleen, device = "pdf", path=OUTPUT_PATH, width = 12, height=5, dpi=300)

##
# Plot all annotated spatial samples for each tissue
spatial_annotation_plot_brain1 <- plot_SpatialDimPlot_clean(integrated_objects$Brain1, title="Clusters", group.by = "cluster_annotation", cols=brain_cluster_colors, ncol=4, images=levels(integrated_objects$Brain1$Sample), plot_titles=tstrsplit(levels(integrated_objects$Brain1$Sample), "_", keep=c(1, 3)), stroke=0.1) + plot_annotation('Aging Brain1', theme=theme(plot.title=element_text(hjust=0.5, size=24)))
ggsave("AGE_Brain1_clustering_annotation_over_integrated_sample_images_by_age.pdf", spatial_annotation_plot_brain1, device = "pdf", path = OUTPUT_PATH, width = 15, height=7, dpi = 300)

spatial_annotation_plot_brain2 <- plot_SpatialDimPlot_clean(integrated_objects$Brain2, title="Clusters", group.by = "cluster_annotation", cols=brain_cluster_colors, ncol=4, images=levels(integrated_objects$Brain2$Sample), plot_titles=tstrsplit(levels(integrated_objects$Brain2$Sample), "_", keep=c(1, 3)), stroke=0.1) + plot_annotation('Aging Brain2', theme=theme(plot.title=element_text(hjust=0.5, size=24)))
ggsave("AGE_Brain2_clustering_annotation_over_integrated_sample_images_by_age.pdf", spatial_annotation_plot_brain2, device = "pdf", path = OUTPUT_PATH, width = 15, height=7, dpi = 300)

spatial_annotation_plot_brain3 <- plot_SpatialDimPlot_clean(integrated_objects$Brain3, title="Clusters", group.by = "cluster_annotation", cols=brain_cluster_colors, ncol=4, images=levels(integrated_objects$Brain3$Sample), plot_titles=tstrsplit(levels(integrated_objects$Brain3$Sample), "_", keep=c(1, 3)), stroke=0.1) + plot_annotation('Aging Brain3', theme=theme(plot.title=element_text(hjust=0.5, size=24)))
ggsave("AGE_Brain3_clustering_annotation_over_integrated_sample_images_by_age.pdf", spatial_annotation_plot_brain3, device = "pdf", path = OUTPUT_PATH, width = 15, height=7, dpi = 300)

spatial_annotation_plot_brain4 <- plot_SpatialDimPlot_clean(integrated_objects$Brain4, title="Clusters", group.by = "cluster_annotation", cols=brain_cluster_colors, ncol=4, images=levels(integrated_objects$Brain4$Sample), plot_titles=tstrsplit(levels(integrated_objects$Brain4$Sample), "_", keep=c(1, 3)), stroke=0.1) + plot_annotation('Aging Brain4', theme=theme(plot.title=element_text(hjust=0.5, size=24)))
ggsave("AGE_Brain4_clustering_annotation_over_integrated_sample_images_by_age.pdf", spatial_annotation_plot_brain4, device = "pdf", path = OUTPUT_PATH, width = 15, height=7, dpi = 300)

spatial_annotation_plot_brain5 <- plot_SpatialDimPlot_clean(integrated_objects$Brain5, title="Clusters", group.by = "cluster_annotation", cols=brain_cluster_colors, ncol=4, images=levels(integrated_objects$Brain5$Sample), plot_titles=tstrsplit(levels(integrated_objects$Brain5$Sample), "_", keep=c(1, 3)), stroke=0.1) + plot_annotation('Aging Brain5', theme=theme(plot.title=element_text(hjust=0.5, size=24)))
ggsave("AGE_Brain5_clustering_annotation_over_integrated_sample_images_by_age.pdf", spatial_annotation_plot_brain5, device = "pdf", path = OUTPUT_PATH, width = 15, height=7, dpi = 300)

spatial_annotation_plot_heart <- plot_SpatialDimPlot_clean(integrated_objects$Heart, title="Clusters", group.by = "cluster_annotation", cols=heart_cluster_colors, ncol=4, images=levels(integrated_objects$Heart$Sample), plot_titles=tstrsplit(levels(integrated_objects$Heart$Sample), "_", keep=c(1, 3)), stroke=0.1) + plot_annotation('Aging Heart', theme=theme(plot.title=element_text(hjust=0.5, size=24)))
ggsave("AGE_Heart_clustering_annotation_over_integrated_sample_images_by_age.pdf", spatial_annotation_plot_heart, device = "pdf", path = OUTPUT_PATH, width = 15, height=7, dpi = 300)

spatial_annotation_plot_kidney <- plot_SpatialDimPlot_clean(integrated_objects$Kidney, title="Clusters", group.by = "cluster_annotation", cols=kidney_cluster_colors, ncol=4, images=levels(integrated_objects$Kidney$Sample), plot_titles=tstrsplit(levels(integrated_objects$Kidney$Sample), "_", keep=c(1, 3)), stroke=0.1) + plot_annotation('Aging Kidney', theme=theme(plot.title=element_text(hjust=0.5, size=24)))
ggsave("AGE_Kidney_clustering_annotation_over_integrated_sample_images_by_age.pdf", spatial_annotation_plot_kidney, device = "pdf", path = OUTPUT_PATH, width = 15, height=7, dpi = 300)

spatial_annotation_plot_liver <- plot_SpatialDimPlot_clean(integrated_objects$Liver, title="Clusters", group.by = "cluster_annotation", cols=liver_cluster_colors, ncol=4, images=levels(integrated_objects$Liver$Sample), plot_titles=tstrsplit(levels(integrated_objects$Liver$Sample), "_", keep=c(1, 3)), stroke=0.1) + plot_annotation('Aging Liver', theme=theme(plot.title=element_text(hjust=0.5, size=24)))
ggsave("AGE_Liver_clustering_annotation_over_integrated_sample_images_by_age.pdf", spatial_annotation_plot_liver, device = "pdf", path = OUTPUT_PATH, width = 15, height=7, dpi = 300)

spatial_annotation_plot_lung <- plot_SpatialDimPlot_clean(integrated_objects$Lung, title="Clusters", group.by = "cluster_annotation", cols=lung_cluster_colors, ncol=4, images=levels(integrated_objects$Lung$Sample), plot_titles=tstrsplit(levels(integrated_objects$Lung$Sample), "_", keep=c(1, 3)), stroke=0.1) + plot_annotation('Aging Lung', theme=theme(plot.title=element_text(hjust=0.5, size=24)))
ggsave("AGE_Lung_clustering_annotation_over_integrated_sample_images_by_age.pdf", spatial_annotation_plot_lung, device = "pdf", path = OUTPUT_PATH, width = 15, height=7, dpi = 300)

spatial_annotation_plot_spleen <- plot_SpatialDimPlot_clean(integrated_objects$Spleen, title="Clusters", group.by = "cluster_annotation", cols=spleen_cluster_colors, ncol=5, images=levels(integrated_objects$Spleen$Sample), plot_titles=tstrsplit(levels(integrated_objects$Spleen$Sample), "_", keep=c(1, 3)), crop=F, stroke=0.1) + plot_annotation('Aging Spleen', theme=theme(plot.title=element_text(hjust=0.5, size=24)))
ggsave("AGE_Spleen_clustering_annotation_over_integrated_sample_images_by_age.pdf", spatial_annotation_plot_spleen, device = "pdf", path = OUTPUT_PATH, width = 15, height=7, dpi = 300)
