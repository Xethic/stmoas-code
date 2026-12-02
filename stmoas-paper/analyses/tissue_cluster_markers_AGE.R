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
OUTPUT_PATH <- file.path(DATA_PATH, "markers")
OUTPUT_PATH2 <- file.path(DATA_PATH, "clustering")
OUTPUT_PATH3 <- file.path(DATA_PATH, "differential_expression")

# Load all cleaned samples for each tissue (excluding outliers)
integrated_files <- list.files(path=file.path(PIPELINE_OUTPUTS$integrated, "filtered"), pattern = "*_cleaned.rds", full.names = T)
names(integrated_files) <- unlist(tstrsplit(basename(integrated_files), "_", keep=c(1)))
integrated_objects <- pblapply(integrated_files, function(integrated_file){
  obj <- readRDS(integrated_file)
  obj$Age <- as.factor(obj$Age)
  obj$Mouse_id <- as.factor(obj$Mouse_id)
  obj$Group <- factor(obj$Group, levels=c("Young", "Middle", "Old"))
  obj$Sample <- factor(obj$Sample, levels=unique(obj@meta.data %>% arrange(Age, Mouse_id) %>% pull(Sample)))
  return(obj)
}, cl=2)

# Fix seed
set.seed(42)

# Set primary clustering resolution for each tissue
integrated_objects$Brain1 <- FindClusters(integrated_objects$Brain1, resolution = 0.8, random.seed=0)
print(table(integrated_objects$Brain1$Sample, integrated_objects$Brain1$seurat_clusters))

integrated_objects$Brain2 <- FindClusters(integrated_objects$Brain2, resolution = 0.7)
print(table(integrated_objects$Brain2$Sample, integrated_objects$Brain2$seurat_clusters))

integrated_objects$Brain3 <- FindClusters(integrated_objects$Brain3, resolution = 0.6)
print(table(integrated_objects$Brain3$Sample, integrated_objects$Brain3$seurat_clusters))

integrated_objects$Brain4 <- FindClusters(integrated_objects$Brain4, resolution = 0.5)
print(table(integrated_objects$Brain4$Sample, integrated_objects$Brain4$seurat_clusters))

integrated_objects$Brain5 <- FindClusters(integrated_objects$Brain5, resolution = 0.5)
print(table(integrated_objects$Brain5$Sample, integrated_objects$Brain5$seurat_clusters))

integrated_objects$Heart <- FindClusters(integrated_objects$Heart, resolution = 0.5)
print(table(integrated_objects$Heart$Sample, integrated_objects$Heart$seurat_clusters))

integrated_objects$Kidney <- FindClusters(integrated_objects$Kidney, resolution = 0.5)
print(table(integrated_objects$Kidney$Sample, integrated_objects$Kidney$seurat_clusters))

integrated_objects$Liver <- FindClusters(integrated_objects$Liver, resolution = 0.2)
print(table(integrated_objects$Liver$Sample, integrated_objects$Liver$seurat_clusters))

integrated_objects$Lung <- FindClusters(integrated_objects$Lung, resolution = 0.5)
print(table(integrated_objects$Lung$Sample, integrated_objects$Lung$seurat_clusters))

integrated_objects$Spleen <- FindClusters(integrated_objects$Spleen, resolution = 0.6)
print(table(integrated_objects$Spleen$Sample, integrated_objects$Spleen$seurat_clusters))

DimPlot(integrated_objects$Brain1, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Brain1$seurat_clusters)))
DimPlot(integrated_objects$Brain2, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Brain2$seurat_clusters)))
DimPlot(integrated_objects$Brain3, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Brain3$seurat_clusters)))
DimPlot(integrated_objects$Brain4, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Brain4$seurat_clusters)))
DimPlot(integrated_objects$Brain5, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Brain5$seurat_clusters)))

DimPlot(integrated_objects$Heart, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Heart$seurat_clusters)))
DimPlot(integrated_objects$Heart, group.by = "seurat_clusters", cols="alphabet", split.by = "seurat_clusters", ncol=3)
DimPlot(integrated_objects$Kidney, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Kidney$seurat_clusters)))
DimPlot(integrated_objects$Kidney, group.by = "seurat_clusters", cols="alphabet", split.by = "seurat_clusters", ncol=3)
DimPlot(integrated_objects$Liver, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Liver$seurat_clusters)))
DimPlot(integrated_objects$Liver, group.by = "seurat_clusters", cols="alphabet", split.by = "seurat_clusters", ncol=3)
DimPlot(integrated_objects$Lung, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Lung$seurat_clusters)))
DimPlot(integrated_objects$Lung, group.by = "seurat_clusters", cols="alphabet", split.by = "seurat_clusters", ncol=3)
DimPlot(integrated_objects$Spleen, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Spleen$seurat_clusters)))
DimPlot(integrated_objects$Spleen, group.by = "seurat_clusters", cols="alphabet", split.by = "seurat_clusters", ncol=3)

composition_piechart <- function(tissue.obj){
  age_17 <- subset(tissue.obj, Age == 17)
  comp_17 <- data.frame(table(age_17$seurat_clusters))

  p1 <- ggplot(comp_17, aes(x="", y=Freq, fill=Var1)) +
    geom_bar(stat="identity", width=1, color="white") +
    scale_fill_manual("Expression cluster", values=get_cluster_colors(levels(age_17$seurat_clusters))) +
    coord_polar("y", start=0, direction=-1) +
    ggtitle("Age 17 weeks") +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5))
  
  age_73 <- subset(tissue.obj, Age == 73)
  comp_73 <- data.frame(table(age_73$seurat_clusters))
  
  p2 <- ggplot(comp_73, aes(x="", y=Freq, fill=Var1)) +
    geom_bar(stat="identity", width=1, color="white") +
    scale_fill_manual("Expression cluster", values=get_cluster_colors(levels(age_73$seurat_clusters))) +
    coord_polar("y", start=0, direction=-1) +
    ggtitle("Age 73 weeks") +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5))
  
  age_112 <- subset(tissue.obj, Age == 112)
  comp_112 <- data.frame(table(age_112$seurat_clusters))
  
  p3 <- ggplot(comp_112, aes(x="", y=Freq, fill=Var1)) +
    geom_bar(stat="identity", width=1, color="white") +
    scale_fill_manual("Expression cluster", values=get_cluster_colors(levels(age_112$seurat_clusters))) +
    coord_polar("y", start=0, direction=-1) +
    ggtitle("Age 112 weeks") +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5))
  
  return(p1 / p2 / p3 + plot_layout(guides = 'collect'))
}

bp1 <- plot_SpatialDimPlot_clean(integrated_objects$Brain1, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Brain1$seurat_clusters)), ncol = 4, crop = F, images=levels(integrated_objects$Brain1$Sample), title="Expression cluster", plot_titles=tstrsplit(levels(integrated_objects$Brain1$Sample), "_", keep=c(1, 3)))
ggsave("UMAP_clusters_Brain1_by_Age.png", plot=bp1, device = "png", path=OUTPUT_PATH2, width = 10, height=7, dpi=300)
bcomp1 <- composition_piechart(integrated_objects$Brain1)
ggsave("Spot_cluster_composition_Brain1_by_Age.png", plot=bcomp1, device = "png", path=OUTPUT_PATH2, width = 4, height=8, dpi=300)

bp2 <- plot_SpatialDimPlot_clean(integrated_objects$Brain2, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Brain2$seurat_clusters)), ncol = 4, crop = F, images=levels(integrated_objects$Brain2$Sample), title="Expression cluster", plot_titles=tstrsplit(levels(integrated_objects$Brain2$Sample), "_", keep=c(1, 3)))
ggsave("UMAP_clusters_Brain2_by_Age.png", plot=bp2, device = "png", path=OUTPUT_PATH2, width = 10, height=7, dpi=300)
bcomp2 <- composition_piechart(integrated_objects$Brain2)
ggsave("Spot_cluster_composition_Brain2_by_Age.png", plot=bcomp2, device = "png", path=OUTPUT_PATH2, width = 4, height=8, dpi=300)

bp3 <- plot_SpatialDimPlot_clean(integrated_objects$Brain3, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Brain3$seurat_clusters)), ncol = 4, crop = F, images=levels(integrated_objects$Brain3$Sample), title="Expression cluster", plot_titles=tstrsplit(levels(integrated_objects$Brain3$Sample), "_", keep=c(1, 3)))
ggsave("UMAP_clusters_Brain3_by_Age.png", plot=bp3, device = "png", path=OUTPUT_PATH2, width = 10, height=7, dpi=300)
bcomp3 <- composition_piechart(integrated_objects$Brain3)
ggsave("Spot_cluster_composition_Brain3_by_Age.png", plot=bcomp3, device = "png", path=OUTPUT_PATH2, width = 4, height=8, dpi=300)

bp4 <- plot_SpatialDimPlot_clean(integrated_objects$Brain4, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Brain4$seurat_clusters)), ncol = 4, crop = F, images=levels(integrated_objects$Brain4$Sample), title="Expression cluster", plot_titles=tstrsplit(levels(integrated_objects$Brain4$Sample), "_", keep=c(1, 3)))
ggsave("UMAP_clusters_Brain4_by_Age.png", plot=bp4, device = "png", path=OUTPUT_PATH2, width = 10, height=7, dpi=300)
bcomp4 <- composition_piechart(integrated_objects$Brain4)
ggsave("Spot_cluster_composition_Brain4_by_Age.png", plot=bcomp4, device = "png", path=OUTPUT_PATH2, width = 4, height=8, dpi=300)

bp5 <- plot_SpatialDimPlot_clean(integrated_objects$Brain5, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Brain5$seurat_clusters)), ncol = 4, crop = F, images=levels(integrated_objects$Brain5$Sample), title="Expression cluster", plot_titles=tstrsplit(levels(integrated_objects$Brain5$Sample), "_", keep=c(1, 3)))
ggsave("UMAP_clusters_Brain5_by_Age.png", plot=bp5, device = "png", path=OUTPUT_PATH2, width = 10, height=7, dpi=300)
bcomp5 <- composition_piechart(integrated_objects$Brain5)
ggsave("Spot_cluster_composition_Brain5_by_Age.png", plot=bcomp5, device = "png", path=OUTPUT_PATH2, width = 4, height=8, dpi=300)

hp1 <- plot_SpatialDimPlot_clean(integrated_objects$Heart, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Heart$seurat_clusters)), ncol = 4, crop = F, images=levels(integrated_objects$Heart$Sample), title="Expression cluster", plot_titles=tstrsplit(levels(integrated_objects$Heart$Sample), "_", keep=c(1, 3)))
ggsave("UMAP_clusters_Heart_by_Age.png", plot=hp1, device = "png", path=OUTPUT_PATH2, width = 10, height=7, dpi=300)
hcomp1 <- composition_piechart(integrated_objects$Heart)
ggsave("Spot_cluster_composition_Heart_by_Age.png", plot=hcomp1, device = "png", path=OUTPUT_PATH2, width = 4, height=8, dpi=300)

kp1 <- plot_SpatialDimPlot_clean(integrated_objects$Kidney, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Kidney$seurat_clusters)), ncol = 3, crop = F, images=levels(integrated_objects$Kidney$Sample), title="Expression cluster", plot_titles=tstrsplit(levels(integrated_objects$Kidney$Sample), "_", keep=c(1, 3)))
ggsave("UMAP_clusters_Kidney_by_Age.png", plot=kp1, device = "png", path=OUTPUT_PATH2, width = 10, height=7, dpi=300)
kcomp1 <- composition_piechart(integrated_objects$Kidney)
ggsave("Spot_cluster_composition_Kidney_by_Age.png", plot=kcomp1, device = "png", path=OUTPUT_PATH2, width = 4, height=8, dpi=300)

lip1 <- plot_SpatialDimPlot_clean(integrated_objects$Liver, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Liver$seurat_clusters)), ncol = 4, crop = F, images=levels(integrated_objects$Liver$Sample), title="Expression cluster", plot_titles=tstrsplit(levels(integrated_objects$Liver$Sample), "_", keep=c(1, 3)))
ggsave("UMAP_clusters_Liver_by_Age.png", plot=lip1, device = "png", path=OUTPUT_PATH2, width = 10, height=7, dpi=300)
licomp1 <- composition_piechart(integrated_objects$Liver)
ggsave("Spot_cluster_composition_Liver_by_Age.png", plot=licomp1, device = "png", path=OUTPUT_PATH2, width = 4, height=8, dpi=300)

lup1 <- plot_SpatialDimPlot_clean(integrated_objects$Lung, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Lung$seurat_clusters)), ncol = 3, crop = F, images=levels(integrated_objects$Lung$Sample), title="Expression cluster", plot_titles=tstrsplit(levels(integrated_objects$Lung$Sample), "_", keep=c(1, 3)))
ggsave("UMAP_clusters_Lung_by_Age.png", plot=lup1, device = "png", path=OUTPUT_PATH2, width = 10, height=7, dpi=300)
lucomp1 <- composition_piechart(integrated_objects$Lung)
ggsave("Spot_cluster_composition_Lung_by_Age.png", plot=lucomp1, device = "png", path=OUTPUT_PATH2, width = 4, height=8, dpi=300)

sp1 <- plot_SpatialDimPlot_clean(integrated_objects$Spleen, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Spleen$seurat_clusters)), ncol = 5, crop = F, images=levels(integrated_objects$Spleen$Sample), title="Expression cluster", plot_titles=tstrsplit(levels(integrated_objects$Spleen$Sample), "_", keep=c(1, 3)))
ggsave("UMAP_clusters_Spleen_by_Age.png", plot=sp1, device = "png", path=OUTPUT_PATH2, width = 10, height=7, dpi=300)
scomp1 <- composition_piechart(integrated_objects$Spleen)
ggsave("Spot_cluster_composition_Spleen_by_Age.png", plot=scomp1, device = "png", path=OUTPUT_PATH2, width = 4, height=8, dpi=300)

# Analyze cluster markers
comb.clmarkers.list <- pblapply(integrated_objects, function(tissue.obj, return.thresh=0.01) {
  DefaultAssay(tissue.obj) <- "Spatial"
  Idents(tissue.obj) <- "seurat_clusters"
  tissue <- tissue.obj$Tissue[[1]]
  logfc.threshold <- ifelse(tissue %in% c("Heart", "Kidney", "Liver", "Lung", "Spleen"), 0.1, 0.25)
  print(sprintf("Using a logfc threshold of %g for tissue %s", logfc.threshold, tissue))
  clmarkers <- FindAllMarkers(tissue.obj, assay="Spatial", slot="data", logfc.threshold=logfc.threshold, test.use="MAST", min.pct=0.1, verbose=T, only.pos=T, random.seed=42, latent.vars=c("Sample"), return.thresh = return.thresh, densify=F)
  clmarkers$gene <- rownames(clmarkers)
  clmarkers$diff_pct <- clmarkers$pct.1 - clmarkers$pct.2
  clmarkers$cluster <- as.integer(clmarkers$cluster) -1
  clmarkers <- clmarkers[clmarkers$p_val_adj < return.thresh,]
  return(clmarkers)
}, cl = 1)

sapply(comb.clmarkers.list, dim)
gc(full=T)

table(comb.clmarkers.list$Brain1$cluster)
table(comb.clmarkers.list$Brain2$cluster)
table(comb.clmarkers.list$Brain3$cluster)
table(comb.clmarkers.list$Brain4$cluster)
table(comb.clmarkers.list$Brain5$cluster)
table(comb.clmarkers.list$Heart$cluster)
table(comb.clmarkers.list$Kidney$cluster)
table(comb.clmarkers.list$Liver$cluster)
table(comb.clmarkers.list$Lung$cluster)
table(comb.clmarkers.list$Spleen$cluster)

save.xlsx(comb.clmarkers.list, filename = file.path(OUTPUT_PATH, "Aging_spatial_transcriptomics_organs_integrated_samples_cleaned_rev_2_seurat_MAST_LV_Sample_cluster_markers.xlsx"), order_by = "avg_log2FC", decreasing=T, asTable=T)
saveRDS(comb.clmarkers.list, file = file.path(OUTPUT_PATH, "Aging_spatial_transcriptomics_organs_integrated_samples_cleaned_rev_2_seurat_MAST_LV_Sample_cluster_markers.rds"))
#comb.clmarkers.list <- readRDS(file.path(OUTPUT_PATH, "Aging_spatial_transcriptomics_organs_integrated_samples_cleaned_rev_2_seurat_MAST_LV_Sample_cluster_markers.rds"))


### WORKSPACE
get_single_cluster_colormap <- function(cluster, all.cluster, bg_color="grey", highlight.color = "red") {
  cls <- rep(bg_color, length(all.cluster))
  names(cls) <- all.cluster
  cls[cluster] <- highlight.color
  return(cls)
}

plot_all_clusters <- function(obj, path, ncol) {
  Idents(obj) <- "seurat_clusters"
  for(cluster in levels(obj)) {
    tissue <- obj$Tissue[[1]]
    p1 <- SpatialDimPlot(obj, alpha=0.4, group.by = "seurat_clusters", cols=get_single_cluster_colormap(cluster, levels(obj)), ncol=ncol, images=levels(obj$Sample))+ plot_layout(guides="collect")
    ggsave(sprintf("%s_cluster_%s_spatial_dimension.png", tissue, cluster), plot=p1, device = "png", path=path, width = ifelse(ncol < 5, 10, 12), height=6, dpi=300)
  }
  return(NULL)
}

# Example: View a single cluster from one tissue
SpatialDimPlot(integrated_objects$Spleen, alpha=0.4, group.by = "seurat_clusters", cols=get_single_cluster_colormap("0", levels(integrated_objects$Spleen)), ncol=4, images=levels(integrated_objects$Spleen$Sample))+ plot_layout(guides="collect")
# Example: Highlight each cluster from one tissue in one plot
plot_all_clusters(integrated_objects$Lung, OUTPUT_PATH2, 4)

# Annotate Brain 1
## Sources:
# 1) https://doi.org/10.1016/j.cell.2023.07.027
# Brain 1 corresponds to: https://atlas.brain-map.org/atlas?atlas=1&plate=100960236
brain1_cluster_map <- c("0" = "Thalamus 2 & 3", "1" = "Hypothalamus", "2" = "White matter", "3" = "Cortex layer V",
                       "4" = "Globus pallidus", "5"="Thalamus 1", "6" = "Cortex layer IV", "7" = "Cortex layer III",
                       "8" = "Cortex layer II", "9" = "Cortical subplate", "10" = "Dentate gyrus", "11" = "Striatum",
                       "12" = "Amygdala 1", "13" = "Cortex layer I", "14" = "Thalamus 2 & 3", "15" = "Cortex layer VI",
                       "16" = "CA1-3", "17" = "Cortex layer VI", "18" = "Basolateral amygdalar nucleus", "19" = "Cortical subplate",
                       "20" = "Tissue border", "21" = "Amygdala 2", "22" = "CA1-3", "23" = "Thalamic reticular nucleus",
                       "24" = "Entorhinal area", "25" = "Ventricle", "26" = "Endopiriform nucleus", "27" = "Retrospinal area 2",
                       "28" = "Choroid plexus", "29" = "Ventricle", "30" = "Thalamus 2 & 3")
integrated_objects$Brain1$cluster_annotation <- plyr::mapvalues(integrated_objects$Brain1$seurat_clusters, names(brain1_cluster_map), brain1_cluster_map)
integrated_objects$Brain1$cluster_annotation <- factor(integrated_objects$Brain1$cluster_annotation, levels=sort(names(palettes$Brain_clusters)[sort(match(levels(integrated_objects$Brain1$cluster_annotation), names(palettes$Brain_clusters)))]))
spatial_annotation_plot_brain1 <- plot_SpatialDimPlot_clean(integrated_objects$Brain1, title="Clusters", group.by = "cluster_annotation", cols=palettes$Brain_clusters, ncol=4, images=levels(integrated_objects$Brain1$Sample), plot_titles=tstrsplit(levels(integrated_objects$Brain1$Sample), "_", keep=c(1, 3)), stroke=0.1)
ggsave("AGE_Brain1_clustering_annotation_over_integrated_sample_images_by_age.pdf", spatial_annotation_plot_brain1, device = "pdf", path = OUTPUT_PATH2, width = 15, height=7, dpi = 300)
white_brain1 <- plot_SpatialDimPlot_clean(integrated_objects$Brain1, title="Tissue", group.by = "Tissue", cols="#F0F0F0", ncol=4, images=levels(integrated_objects$Brain1$Sample), plot_titles=tstrsplit(levels(integrated_objects$Brain1$Sample), "_", keep=c(1, 3)), alpha=0.15, stroke=0.1) & NoLegend()
ggsave("AGE_Brain1_plain_spots_over_integrated_sample_images.pdf", white_brain1, device = "pdf", path = OUTPUT_PATH2, width = 10, height=6, dpi = 300)

# Annotate Brain 2
# Brain 2 corresponds to: https://atlas.brain-map.org/atlas?atlas=1&plate=100960224
brain2_cluster_map <- c("0" = "Cortex layer II", "1" = "Hypothalamus", "2" = "Cortex layer V", "3" = "White matter",
                        "4" = "Amygdala 1", "5"="Cortical subplate", "6" = "Thalamus 1", "7" = "Cortex layer III",
                        "8" = "Thalamus 2 & 3", "9" = "White matter", "10" = "Molecular layer", "11" = "Hypothalamus",
                        "12" = "Globus pallidus", "13" = "Basolateral amygdalar nucleus", "14" = "CA1-3", "15" = "CA1-3",
                        "16" = "White matter", "17" = "Striatum", "18" = "Ventricle", "19" = "Thalamus 1",
                        "20" = "Thalamus 2 & 3", "21" = "Tissue border", "22" = "Piriform area", "23" = "Endopiriform nucleus",
                        "24" = "Cortex layer III", "25" = "Retrospinal area 1", "26" = "Retrospinal area 2", "27" = "Dentate gyrus",
                        "28" = "Globus pallidus", "29" = "Choroid plexus", "30" = "Ventricle")
integrated_objects$Brain2$cluster_annotation <- plyr::mapvalues(integrated_objects$Brain2$seurat_clusters, names(brain2_cluster_map), brain2_cluster_map)
integrated_objects$Brain2$cluster_annotation <- factor(integrated_objects$Brain2$cluster_annotation, levels=sort(names(palettes$Brain_clusters)[sort(match(levels(integrated_objects$Brain2$cluster_annotation), names(palettes$Brain_clusters)))]))
spatial_annotation_plot_brain2 <- plot_SpatialDimPlot_clean(integrated_objects$Brain2, title="Clusters", group.by = "cluster_annotation", cols=palettes$Brain_clusters, ncol=4, images=levels(integrated_objects$Brain2$Sample), plot_titles=tstrsplit(levels(integrated_objects$Brain2$Sample), "_", keep=c(1, 3)), stroke=0.1)
ggsave("AGE_Brain2_clustering_annotation_over_integrated_sample_images_by_age.pdf", spatial_annotation_plot_brain2, device = "pdf", path = OUTPUT_PATH2, width = 15, height=7, dpi = 300)
white_brain2 <- plot_SpatialDimPlot_clean(integrated_objects$Brain2, title="Tissue", group.by = "Tissue", cols="#F0F0F0", ncol=4, images=levels(integrated_objects$Brain2$Sample), plot_titles=tstrsplit(levels(integrated_objects$Brain2$Sample), "_", keep=c(1, 3)), alpha=0.15, stroke=0.1) & NoLegend()
ggsave("AGE_Brain2_plain_spots_over_integrated_sample_images.pdf", white_brain2, device = "pdf", path = OUTPUT_PATH2, width = 10, height=6, dpi = 300)

# Annotate Brain 3
# Brain 3 corresponds to: https://atlas.brain-map.org/atlas?atlas=1&plate=100960081
brain3_cluster_map <- c("0" = "Midbrain", "1" = "CA1-3", "2" = "White matter", "3" = "Cortical subplate",
                        "4" = "Piriform area", "5"="Hypothalamus", "6" = "White matter", "7" = "Stratum oriens",
                        "8" = "Cortex layer V", "9" = "Thalamus 1", "10" = "Molecular layer", "11" = "Thalamus 2 & 3",
                        "12" = "Cortex layer II", "13" = "Stratum oriens", "14" = "Cortex layer III", "15" = "Hypothalamus",
                        "16" = "Cortex layer IV", "17" = "Retrospinal area 1", "18" = "Cortex layer I", "19" = "White matter",
                        "20" = "Amygdala 1", "21" = "Retrospinal area 2", "22" = "White matter", "23" = "Ventricle",
                        "24" = "Hypothalamus", "25" = "Amygdala 2", "26" = "Basolateral amygdalar nucleus", "27" = "Cortex layer VI",
                        "28" = "Midbrain", "29" = "Entorhinal area", "30" = "Dentate gyrus")
integrated_objects$Brain3$cluster_annotation <- plyr::mapvalues(integrated_objects$Brain3$seurat_clusters, names(brain3_cluster_map), brain3_cluster_map)
integrated_objects$Brain3$cluster_annotation <- factor(integrated_objects$Brain3$cluster_annotation, levels=sort(names(palettes$Brain_clusters)[sort(match(levels(integrated_objects$Brain3$cluster_annotation), names(palettes$Brain_clusters)))]))
spatial_annotation_plot_brain3 <- plot_SpatialDimPlot_clean(integrated_objects$Brain3, title="Clusters", group.by = "cluster_annotation", cols=palettes$Brain_clusters, ncol=4, images=levels(integrated_objects$Brain3$Sample), plot_titles=tstrsplit(levels(integrated_objects$Brain3$Sample), "_", keep=c(1, 3)), stroke=0.1)
ggsave("AGE_Brain3_clustering_annotation_over_integrated_sample_images_by_age.pdf", spatial_annotation_plot_brain3, device = "pdf", path = OUTPUT_PATH2, width = 15, height=7, dpi = 300)
white_brain3 <- plot_SpatialDimPlot_clean(integrated_objects$Brain3, title="Tissue", group.by = "Tissue", cols="#F0F0F0", ncol=4, images=levels(integrated_objects$Brain3$Sample), plot_titles=tstrsplit(levels(integrated_objects$Brain3$Sample), "_", keep=c(1, 3)), alpha=0.15, stroke=0.1) & NoLegend()
ggsave("AGE_Brain3_plain_spots_over_integrated_sample_images.pdf", white_brain3, device = "pdf", path = OUTPUT_PATH2, width = 10, height=6, dpi = 300)

# Annotate Brain 4
# Brain 4 corresponds to: https://atlas.brain-map.org/atlas?atlas=1&plate=100960065
brain4_cluster_map <- c("0" = "Midbrain", "1" = "CA1 & CA3", "2" = "Midbrain", "3" = "Cortical subplate",
                        "4" = "CA1 & CA3", "5"="Midbrain", "6" = "White matter", "7" = "Cortex layer V",
                        "8" = "White matter", "9" = "Cortex layer IV", "10" = "Cortex layer I", "11" = "White matter",
                        "12" = "Midbrain", "13" = "Retrospinal area 1", "14" = "Cortex layer II", "15" = "Substantia nigra",
                        "16" = "Retrospinal area 2", "17" = "Dentate gyrus", "18" = "Entorhinal area", "19" = "Stratum oriens",
                        "20" = "Cortex layer III", "21" = "Hypothalamus", "22" = "Midbrain", "23" = "Cortex layer II",
                        "24" = "Thalamus 1", "25" = "Midbrain")
integrated_objects$Brain4$cluster_annotation <- plyr::mapvalues(integrated_objects$Brain4$seurat_clusters, names(brain4_cluster_map), brain4_cluster_map)
integrated_objects$Brain4$cluster_annotation <- factor(integrated_objects$Brain4$cluster_annotation, levels=sort(names(palettes$Brain_clusters)[sort(match(levels(integrated_objects$Brain4$cluster_annotation), names(palettes$Brain_clusters)))]))
spatial_annotation_plot_brain4 <- plot_SpatialDimPlot_clean(integrated_objects$Brain4, title="Clusters", group.by = "cluster_annotation", cols=palettes$Brain_clusters, ncol=4, images=levels(integrated_objects$Brain4$Sample), plot_titles=tstrsplit(levels(integrated_objects$Brain4$Sample), "_", keep=c(1, 3)), stroke=0.1)
ggsave("AGE_Brain4_clustering_annotation_over_integrated_sample_images_by_age.pdf", spatial_annotation_plot_brain4, device = "pdf", path = OUTPUT_PATH2, width = 15, height=7, dpi = 300)
white_brain4 <- plot_SpatialDimPlot_clean(integrated_objects$Brain4, title="Tissue", group.by = "Tissue", cols="#F0F0F0", ncol=4, images=levels(integrated_objects$Brain4$Sample), plot_titles=tstrsplit(levels(integrated_objects$Brain4$Sample), "_", keep=c(1, 3)), alpha=0.15, stroke=0.1) & NoLegend()
ggsave("AGE_Brain4_plain_spots_over_integrated_sample_images.pdf", white_brain4, device = "pdf", path = OUTPUT_PATH2, width = 10, height=6, dpi = 300)

# Annotate Brain 5
# Brain 5 corresponds to: https://atlas.brain-map.org/atlas?atlas=1&plate=100966101
brain5_cluster_map <- c("0" = "White matter", "1" = "Midbrain", "2" = "White matter", "3" = "Pons",
                        "4" = "Midbrain", "5"="Outer cortical plate", "6" = "Entorhinal area", "7" = "Inner cortical plate",
                        "8" = "Retrohippocampal region", "9" = "Tissue border", "10" = "White matter", "11" = "Midbrain",
                        "12" = "Outer cortical plate", "13" = "Cerebellum", "14" = "Pons", "15" = "Pons",
                        "16" = "Midbrain", "17" = "Pons", "18" = "Midbrain", "19" = "Immune cells",
                        "20" = "Ventricle", "21" = "Cerebrovasculature", "22" = "Pons")
integrated_objects$Brain5$cluster_annotation <- plyr::mapvalues(integrated_objects$Brain5$seurat_clusters, names(brain5_cluster_map), brain5_cluster_map)
integrated_objects$Brain5$cluster_annotation <- factor(integrated_objects$Brain5$cluster_annotation, levels=sort(names(palettes$Brain_clusters)[sort(match(levels(integrated_objects$Brain5$cluster_annotation), names(palettes$Brain_clusters)))]))
spatial_annotation_plot_brain5 <- plot_SpatialDimPlot_clean(integrated_objects$Brain5, title="Clusters", group.by = "cluster_annotation", cols=palettes$Brain_clusters, ncol=4, images=levels(integrated_objects$Brain5$Sample), plot_titles=tstrsplit(levels(integrated_objects$Brain5$Sample), "_", keep=c(1, 3)), stroke=0.1)
ggsave("AGE_Brain5_clustering_annotation_over_integrated_sample_images_by_age.pdf", spatial_annotation_plot_brain5, device = "pdf", path = OUTPUT_PATH2, width = 15, height=7, dpi = 300)
white_brain5 <- plot_SpatialDimPlot_clean(integrated_objects$Brain5, title="Tissue", group.by = "Tissue", cols="#F0F0F0", ncol=4, images=levels(integrated_objects$Brain5$Sample), plot_titles=tstrsplit(levels(integrated_objects$Brain5$Sample), "_", keep=c(1, 3)), alpha=0.15, stroke=0.1) & NoLegend()
ggsave("AGE_Brain5_plain_spots_over_integrated_sample_images.pdf", white_brain5, device = "pdf", path = OUTPUT_PATH2, width = 10, height=6, dpi = 300)

# Annotate Heart
## Sources:
# 1) https://www.nature.com/articles/s41597-023-02333-6
# 2) https://www.nature.com/articles/s41467-022-35691-7
# 3) https://www.nature.com/articles/s41569-018-0087-8
# 4) https://www.nature.com/articles/s41598-022-26035-y
# 5) https://doi.org/10.1093/stmcls/sxad057
# 6) https://www.nature.com/articles/s41586-020-2797-4
# 7) https://doi.org/10.1161%2FATVBAHA.111.236927
VlnPlot(integrated_objects$Heart, features = c("Kit", "Lars2", "Vim", "Dpt"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Heart, features = c("Nppa", "Actc1", "Myh6", "Cenpe", "Kif23", "Mki67", "Sln", "Myl2"), ncol=3, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Heart, features = c("Ifit1"), ncol=3, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Heart, features = c("Nppa", "Myl2", "Myl3", "Myh7", "Mb"), ncol=3, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Heart, features = c("Vwf", "Pecam1", "Cdh5"), ncol=3, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") # Endothelial
VlnPlot(integrated_objects$Heart, features = c("Msln", "Wt1", "Bnc1"), ncol=3, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") # Mesothelial
VlnPlot(integrated_objects$Heart, features = c("Dcn", "Gsn", "Pdgfra"), ncol=3, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") # Fibroblasts
VlnPlot(integrated_objects$Heart, features = c("Rgs5", "Abcc9", "Kcnj8"), ncol=3, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") # Pericytes
VlnPlot(integrated_objects$Heart, features = c("Myh11", "Tagln", "Acta2"), ncol=3, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") # Smooth muscle cells
VlnPlot(integrated_objects$Heart, features = c("Nppa", "Myl7", "Myl4"), ncol=3, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") # Atrial cardiomyocytes
VlnPlot(integrated_objects$Heart, features = c("Myh7", "Myl2", "Fhl2"), ncol=3, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") # Ventricular cardiomyocytes
VlnPlot(integrated_objects$Heart, features = c("Cd8a", "Il7r", "Cd40lg"), ncol=3, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") # Lymphoid
VlnPlot(integrated_objects$Heart, features = c("Cd14", "C1qa", "Cd68"), ncol=3, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") # Myeloid
VlnPlot(integrated_objects$Heart, features = c("Gpam", "Fasn", "Lep"), ncol=3, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") # Adipocytes
VlnPlot(integrated_objects$Heart, features = c("Plp1", "Nrxn1", "Nrxn3"), ncol=3, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") # Neuronal
VlnPlot(integrated_objects$Heart, features = c("Lars2", "Malat1"), ncol=3, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") # Low quality markers
VlnPlot(integrated_objects$Heart, features = c("Vegfa", "Neat1"), ncol=3, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") # Low quality markers
heart_cluster_map <- c("0" = "Myocardium", "1" = "Blood cells", "2" = "Myocardium", "3" = "Ventricular cardiomyocytes",
                       "4" = "Vascular endothelium", "5"="Atria", "6" = "Tissue border", "7" = "Fibroblasts (Connective tissue)",
                       "8" = "Immune cells", "9" = "Myocardium", "10" = "Endocardium", "11" = "Smooth muscle cells",
                       "12" = "Lymphatic endothelium", "13" = "S100A8/A9+ Cardiomyocytes", "14" = "Connective tissue", "15" = "Responding immune cells",
                       "16" = "Tissue border")
integrated_objects$Heart$cluster_annotation <- plyr::mapvalues(integrated_objects$Heart$seurat_clusters, names(heart_cluster_map), heart_cluster_map)
#integrated_objects$Heart$cluster_annotation <- factor(integrated_objects$Heart$cluster_annotation, levels=names(palettes$Heart_clusters)[sort(match(levels(integrated_objects$Heart$cluster_annotation), names(palettes$Heart_clusters)))])
integrated_objects$Heart$cluster_annotation <- factor(integrated_objects$Heart$cluster_annotation, levels=sort(levels(integrated_objects$Heart$cluster_annotation)))
spatial_annotation_plot_heart <- plot_SpatialDimPlot_clean(integrated_objects$Heart, title="Clusters", group.by = "cluster_annotation", cols=get_cluster_colors(levels(integrated_objects$Heart$cluster_annotation)), ncol=4, images=levels(integrated_objects$Heart$Sample), plot_titles=tstrsplit(levels(integrated_objects$Heart$Sample), "_", keep=c(1, 3)), stroke=0.1)
ggsave("AGE_Heart_clustering_annotation_over_integrated_sample_images_by_age.pdf", spatial_annotation_plot_heart, device = "pdf", path = OUTPUT_PATH2, width = 15, height=7, dpi = 300)
white_heart <- plot_SpatialDimPlot_clean(integrated_objects$Heart, title="Tissue", group.by = "Tissue", cols="#F0F0F0", ncol=4, images=levels(integrated_objects$Heart$Sample), plot_titles=tstrsplit(levels(integrated_objects$Heart$Sample), "_", keep=c(1, 3)), alpha=0.15, stroke=0.1) & NoLegend()
ggsave("AGE_Heart_plain_spots_over_integrated_sample_images.pdf", white_heart, device = "pdf", path = OUTPUT_PATH2, width = 10, height=6, dpi = 300)

# Annotate Kidney
## Sources:
# 1) https://www.nature.com/articles/s41467-021-22266-1
# 2) https://www.nature.com/articles/s41586-023-05769-3
# 3) https://www.nature.com/articles/s41467-021-22672-5
# 4) https://doi.org/10.1073/pnas.2026684118
VlnPlot(integrated_objects$Kidney, features = c("Uncx", "Nphs2", "Akr1c21", "Slc12a1", "Slc12a3", "Trpv5", "Aqp2", "Atp6v1g3", "Egfl7", "C1qb", "Col3a1"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Kidney, features = c("Syt1", "Tnc"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Kidney, features = c("Slc12a1", "Slc12a3", "Hnf4a", "Aqp1", "Scnn1b", "Atp6v1g3", "Calb1"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Kidney, features = c("Slc4a1", "Atp6v1g3", "Aqp2", "Egr1", "Hspa1a"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Kidney, features = c("Hnf4a", "Slc5a12", "Slc7a13", "Havcr1", "Mki67"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
#VlnPlot(integrated_objects$Kidney, features = c("Slc5a2", "Slc7a7", "Slc5a12", "Slc13a1", "Slc13a3", "Slc13a2", "Gramd1b", "Slc6a18", "Slc7a13"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
kidney_cluster_map <- c("0" = "Inner medulla", "1" = "Cortex", "2" = "Inner stripe of outer medulla", "3" = "Papilla",
                        "4" = "Proximal tubuli S2/S3 (Cortex)", "5"="Medullary rays (Cortex)", "6" = "Outer stripe of outer medulla", "7" = "Proximal tubuli S2 (Cortex)",
                        "8" = "Proximal tubuli S1 (Cortex)", "9" = "Blood / immune cells", "10" = "Inner medulla", "11" = "Blood vessels",
                        "12" = "Inner medulla", "13" = "Podocyte in renal corpuscle (Cortex)", "14" = "SMCs and FIBs (Interstitium and vasculature)", "15" = "Distal tubular cells (Cortex)",
                        "16" = "Blood / immune cells", "17"="Border adipose tissue")
integrated_objects$Kidney$cluster_annotation <- plyr::mapvalues(integrated_objects$Kidney$seurat_clusters, names(kidney_cluster_map), kidney_cluster_map)
#integrated_objects$Kidney$cluster_annotation <- factor(integrated_objects$Kidney$cluster_annotation, levels=names(palettes$Kidney_clusters)[sort(match(levels(integrated_objects$Kidney$cluster_annotation), names(palettes$Kidney_clusters)))])
integrated_objects$Kidney$cluster_annotation <- factor(integrated_objects$Kidney$cluster_annotation, levels=sort(levels(integrated_objects$Kidney$cluster_annotation)))
spatial_annotation_plot_kidney <- plot_SpatialDimPlot_clean(integrated_objects$Kidney, title="Clusters", group.by = "cluster_annotation", cols=get_cluster_colors(levels(integrated_objects$Kidney$cluster_annotation)), ncol=4, images=levels(integrated_objects$Kidney$Sample), plot_titles=tstrsplit(levels(integrated_objects$Kidney$Sample), "_", keep=c(1, 3)), stroke=0.1)
ggsave("AGE_Kidney_clustering_annotation_over_integrated_sample_images_by_age.pdf", spatial_annotation_plot_kidney, device = "pdf", path = OUTPUT_PATH2, width = 15, height=7, dpi = 300)
white_kidney <- plot_SpatialDimPlot_clean(integrated_objects$Kidney, title="Tissue", group.by = "Tissue", cols="#F0F0F0", ncol=4, images=levels(integrated_objects$Kidney$Sample), plot_titles=tstrsplit(levels(integrated_objects$Kidney$Sample), "_", keep=c(1, 3)), alpha=0.15, stroke=0.1) & NoLegend()
ggsave("AGE_Kidney_plain_spots_over_integrated_sample_images.pdf", white_kidney, device = "pdf", path = OUTPUT_PATH2, width = 10, height=6, dpi = 300)

VlnPlot(integrated_objects$Kidney, features = c("Slc12a1", "Hnf4a", "Aqp1", "Scnn1b", "Atp6v1g3", "Slc12a3", "Calb1"), ncol=4, sort = F, assay = "Spatial", group.by = "cluster_annotation", slot = "data")
VlnPlot(integrated_objects$Kidney, features = c("Hnf4a", "Slc5a12", "Slc7a13", "Havcr1", "Mki67", "Atp11a"), ncol=4, sort = F, assay = "Spatial", group.by = "cluster_annotation", slot = "data")
VlnPlot(integrated_objects$Kidney, features = c("Nphs2"), ncol=4, sort = F, assay = "Spatial", group.by = "cluster_annotation", slot = "data")
VlnPlot(integrated_objects$Kidney, features = c("Aqp1", "Aqp2"), ncol=4, sort = F, assay = "Spatial", group.by = "cluster_annotation", slot = "data")

# Annotate Liver
## Sources:
# 1) https://www.sciencedirect.com/science/article/pii/S2001037023002337
# 2) https://doi.org/10.1016/j.isci.2021.103233
VlnPlot(integrated_objects$Liver, features = c("Alb", "Serpina3k", "Epcam", "Tspan8", "Hpd", "Fabp4"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Liver, features = c("Glul", "Hamp2", "Hal", "Oat", "Sds", "Gulo", "Lyz2", "Cd74", "Saa1", "Saa2", "Rsad2"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Liver, features = c("Spp1", "Cyp2f2", "Hsd17b13", "Lars2", "Rgn", "Lhpp", "Igkc", "Ighm"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Liver, features = c("Itgam", "Cd68", "Fcgr2b", "Clec4f", "Adgre1", "Ptprc", "Cd74", "Esam", "Mrc1", "Vsig4"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") # Kupffer cells and myeloid cells: Itgam = Cd11b, Cd32=Fcgr2b, F4/80=Adgre1, CD45=Ptprc, CD206=Mrc1, Cd74=MHC-II
VlnPlot(integrated_objects$Liver, features = c("Adgre1", "Ly6c1", "Cx3cr1", "Cd74", "Itgax"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") # Hepatic dendritic cells: Ly6C=Ly6c1, Cd11c=Itgax
VlnPlot(integrated_objects$Liver, features = c("Lyz1", "Ccr2"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") # Macrophages
VlnPlot(integrated_objects$Liver, features = c("Igfbp5", "Igfbp6", "S100a6", "Krt19"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") # Myofibroblasts
VlnPlot(integrated_objects$Liver, features = c("Alb", "Serpina3k"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") # Hepatocytes
VlnPlot(integrated_objects$Liver, features = c("Alb", "Epcam", "Tspan8"), split.by = "Age", ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") # Cholangiocyte/hepatic progenitor cells
VlnPlot(integrated_objects$Liver, features = c("Clec4g", "Fabp4"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") # Endothelial cells
VlnPlot(integrated_objects$Liver, features = c("Cyp2f2", "Hsd17b13", "Gsn", "Cd74"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") # Periportal hepatocytes 1+2
VlnPlot(integrated_objects$Liver, features = c("Cyp2c29", "Cyp2a5", "Oat", "Gulo", "Cyp2f2", "Hsd17b13", "Igfbp2", "Cd74", "Cyp2a4"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") # Midlobular hepatocytes 1+2+3
VlnPlot(integrated_objects$Liver, features = c("Cyp2c29", "Cyp2a5", "Glul", "Oat", "Gulo"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") # Pericentral hepatocytes
VlnPlot(integrated_objects$Liver, features = c("Jchain"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") #
VlnPlot(integrated_objects$Liver, features = c("Rsad2", "Cmpk2"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") #
VlnPlot(integrated_objects$Liver, features = c("Spp1"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") #
VlnPlot(integrated_objects$Liver, features = c("Reln", "Rgs5"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data") #

#VlnPlot(integrated_objects$Liver, features = c("Rgn"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data", split.by = "Age")
liver_cluster_map <- c("0" = "Periportal hepatocytes", "1" = "Periportal hepatocytes", "2" = "Midlobular hepatocytes", "3" = "Pericentral hepatocytes (Glul+)",
                       "4" = "Blood vessels / Connective tissue", "5"="Kupffer cells", "6" = "Immune cells", "7" = "Rsad2+ Cmpk2+ cells (Sinusoide)")
integrated_objects$Liver$cluster_annotation <- plyr::mapvalues(integrated_objects$Liver$seurat_clusters, names(liver_cluster_map), liver_cluster_map)
#integrated_objects$Liver$cluster_annotation <- factor(integrated_objects$Liver$cluster_annotation, levels=names(palettes$Liver_clusters)[sort(match(levels(integrated_objects$Liver$cluster_annotation), names(palettes$Liver_clusters)))])
integrated_objects$Liver$cluster_annotation <- factor(integrated_objects$Liver$cluster_annotation, levels=sort(levels(integrated_objects$Liver$cluster_annotation)))
spatial_annotation_plot_liver <- plot_SpatialDimPlot_clean(integrated_objects$Liver, title="Clusters", group.by = "cluster_annotation", cols=get_cluster_colors(levels(integrated_objects$Liver$cluster_annotation)), ncol=4, images=levels(integrated_objects$Liver$Sample), plot_titles=tstrsplit(levels(integrated_objects$Liver$Sample), "_", keep=c(1, 3)), stroke=0.1)
ggsave("AGE_Liver_clustering_annotation_over_integrated_sample_images_by_age.pdf", spatial_annotation_plot_liver, device = "pdf", path = OUTPUT_PATH2, width = 15, height=7, dpi = 300)
white_liver <- plot_SpatialDimPlot_clean(integrated_objects$Liver, title="Tissue", group.by = "Tissue", cols="#F0F0F0", ncol=4, images=levels(integrated_objects$Liver$Sample), plot_titles=tstrsplit(levels(integrated_objects$Liver$Sample), "_", keep=c(1, 3)), alpha=0.15, stroke=0.1) & NoLegend()
ggsave("AGE_Liver_plain_spots_over_integrated_sample_images.pdf", white_liver, device = "pdf", path = OUTPUT_PATH2, width = 10, height=6, dpi = 300)

# Annotate Lung
## Sources:
# 1) https://www.nature.com/articles/s41467-023-40173-5
VlnPlot(integrated_objects$Lung, features = c("Atp2a3", "Scgb3a2", "Hp", "Cbr2", "Wfdc2"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Lung, features = c("Slc34a2", "Sftpc", "Lamp3"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Lung, features = c("Tspan7", "Ccl21a", "Slc6a2", "Mmrn1", "Vwf"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Lung, features = c("Acta2", "Cnn1", "Myl9", "Myh11", "Tagln", "Tpm2", "Des"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Lung, features = c("Ccdc153", "Cyp2s1", "Foxj1"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Lung, features = c("Gprc5a", "Hopx"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Lung, features = c("Msln", "Igfbp5", "Upk3b", "C4b", "Rarres2", "C3"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Lung, features = c("Myl7", "Myl4", "Myh6", "Mb"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Lung, features = c("Itga2b", "Nrgn", "Gp5"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Lung, features = c("Ifi27l2a", "Cfd", "Fabp4", "Cd68", "Cd14", "Vcan"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Lung, features = c("Ager", "C1qa"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Lung, features = c("Ccl5", "Gzma"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Lung, features = c("Ifi27l2a"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data", split.by = "Age")
lung_cluster_map <- c("0" = "Alveolar region", "1" = "Alveolar region", "2" = "Secretory cells (Epithelial layer)", "3" = "AT1 / AT2 cells (Epithelial layer)",
                      "4" = "Pulmonary vascular endothelium", "5"="Pulmonary lymphatic vessels", "6" = "Blood / immune cells", "7" = "Plasma cells",
                      "8" = "Smooth muscle cells", "9" = "Deuterosomal and ciliated cells (Respiratory epithelium)", "10" = "AT1 cells (Epithelial layer)", "11" = "Mesothelial cells (Mesothelium)",
                      "12" = "Smooth muscle cells", "13" = "Platelets", "14" = "Tissue border")
integrated_objects$Lung$cluster_annotation <- plyr::mapvalues(integrated_objects$Lung$seurat_clusters, names(lung_cluster_map), lung_cluster_map)
#integrated_objects$Lung$cluster_annotation <- factor(integrated_objects$Lung$cluster_annotation, levels=names(palettes$Lung_clusters)[sort(match(levels(integrated_objects$Lung$cluster_annotation), names(palettes$Lung_clusters)))])
integrated_objects$Lung$cluster_annotation <- factor(integrated_objects$Lung$cluster_annotation, levels=sort(levels(integrated_objects$Lung$cluster_annotation)))
spatial_annotation_plot_lung <- plot_SpatialDimPlot_clean(integrated_objects$Lung, title="Clusters", group.by = "cluster_annotation", cols=get_cluster_colors(levels(integrated_objects$Lung$cluster_annotation)), ncol=4, images=levels(integrated_objects$Lung$Sample), plot_titles=tstrsplit(levels(integrated_objects$Lung$Sample), "_", keep=c(1, 3)), stroke=0.1)
ggsave("AGE_Lung_clustering_annotation_over_integrated_sample_images_by_age.pdf", spatial_annotation_plot_lung, device = "pdf", path = OUTPUT_PATH2, width = 15, height=7, dpi = 300)
white_lung <- plot_SpatialDimPlot_clean(integrated_objects$Lung, title="Tissue", group.by = "Tissue", cols="#F0F0F0", ncol=4, images=levels(integrated_objects$Lung$Sample), plot_titles=tstrsplit(levels(integrated_objects$Lung$Sample), "_", keep=c(1, 3)), alpha=0.15, stroke=0.1) & NoLegend()
ggsave("AGE_Lung_plain_spots_over_integrated_sample_images.pdf", white_lung, device = "pdf", path = OUTPUT_PATH2, width = 10, height=6, dpi = 300)

# Annotate Spleen
## Sources:
# 1) https://www.nature.com/articles/s41586-020-2496-1
# 2) https://dx.doi.org/10.1101/gr.253880.119
VlnPlot(integrated_objects$Spleen, features = c("Marco", "Cd22", "Cd19", "Cd74", "Cr2", "Ccl5", "Ccl21a", "Trac"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Spleen, features = c("Ly6d", "Jchain", "Ppbp", "Pf4", "Mpl", "C1qa", "C1qb"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
#VlnPlot(integrated_objects$Spleen, features = c(""), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data", split.by = "Age")
spleen_cluster_map <- c("0" = "Red pulp zone", "1" = "Red pulp zone", "2" = "B cell zone", "3" = "Erythrocytes",
                        "4" = "B cell zone", "5"="T cell zone", "6" = "Plasma cells", "7" = "Megakaryocytes")
integrated_objects$Spleen$cluster_annotation <- plyr::mapvalues(integrated_objects$Spleen$seurat_clusters, names(spleen_cluster_map), spleen_cluster_map)
#integrated_objects$Spleen$cluster_annotation <- factor(integrated_objects$Spleen$cluster_annotation, levels=names(palettes$Spleen_clusters)[sort(match(levels(integrated_objects$Spleen$cluster_annotation), names(palettes$Spleen_clusters)))])
integrated_objects$Spleen$cluster_annotation <- factor(integrated_objects$Spleen$cluster_annotation, levels=sort(levels(integrated_objects$Spleen$cluster_annotation)))
spatial_annotation_plot_spleen <- plot_SpatialDimPlot_clean(integrated_objects$Spleen, title="Clusters", group.by = "cluster_annotation", cols=get_cluster_colors(levels(integrated_objects$Spleen$cluster_annotation)), ncol=5, images=levels(integrated_objects$Spleen$Sample), plot_titles=tstrsplit(levels(integrated_objects$Spleen$Sample), "_", keep=c(1, 3)), crop=F, stroke=0.1)
ggsave("AGE_Spleen_clustering_annotation_over_integrated_sample_images_by_age.pdf", spatial_annotation_plot_spleen, device = "pdf", path = OUTPUT_PATH2, width = 15, height=7, dpi = 300)
white_spleen <- plot_SpatialDimPlot_clean(integrated_objects$Spleen, title="Tissue", group.by = "Tissue", cols="#F0F0F0", ncol=5, images=levels(integrated_objects$Spleen$Sample), plot_titles=tstrsplit(levels(integrated_objects$Spleen$Sample), "_", keep=c(1, 3)), alpha=0.15, stroke=0.1) & NoLegend()
ggsave("AGE_Spleen_plain_spots_over_integrated_sample_images.pdf", white_spleen, device = "pdf", path = OUTPUT_PATH2, width = 10, height=6, dpi = 300)

###
# Store updated Seurat objects on disk
pblapply(integrated_objects, function(tissue.obj) {
  DefaultAssay(tissue.obj) = "integrated"
  Idents(tissue.obj) = "cluster_annotation"
  tissue = unique(tissue.obj$Tissue)
  saveRDS(tissue.obj, file.path(PIPELINE_OUTPUTS$integrated, "filtered", sprintf("%s_cleaned_annotated_rev2.rds", tissue)))
}, cl=3)

# Store updated markers file on disk
cluster_annotation_maps <- list(brain1_cluster_map, brain2_cluster_map, brain3_cluster_map, brain4_cluster_map, brain5_cluster_map, heart_cluster_map, kidney_cluster_map, liver_cluster_map, lung_cluster_map, spleen_cluster_map)
names(cluster_annotation_maps) <- names(comb.clmarkers.list)
comb.clmarkers.list.annot <- lapply(names(comb.clmarkers.list), function(tissue){
  comb.clmarkers <- comb.clmarkers.list[[tissue]]
  comb.clmarkers$cluster_annotation <- plyr::mapvalues(comb.clmarkers$cluster, names(cluster_annotation_maps[[tissue]]), cluster_annotation_maps[[tissue]])
  setcolorder(comb.clmarkers, "gene")
  setorder(comb.clmarkers, cluster, -p_val_adj)
  return(comb.clmarkers)
})
names(comb.clmarkers.list.annot) <- names(comb.clmarkers.list)
save.xlsx(comb.clmarkers.list.annot, filename = file.path(OUTPUT_PATH, "Aging_spatial_transcriptomics_organs_integrated_samples_cleaned_rev_2_seurat_MAST_LV_Sample_cluster_markers_with_annotations.xlsx"), asTable=T)
saveRDS(comb.clmarkers.list.annot, file = file.path(OUTPUT_PATH, "Aging_spatial_transcriptomics_organs_integrated_samples_cleaned_rev_2_seurat_MAST_LV_Sample_cluster_markers_with_annotations.rds"))

###
# Analyze aging DEGs per cluster
comb.cldegs.list <- pblapply(integrated_objects, function(tissue.obj) {
  DefaultAssay(tissue.obj) <- "Spatial"
  Idents(tissue.obj) <- "cluster_annotation"
  cldegs <- FindMarkersAll(tissue.obj, ident.1="112", ident.2="17", group.by="Age", assay="Spatial", slot="data", logfc.threshold=0.25, test.use="MAST", min.pct=0.1, verbose=T, only.pos=F, random.seed=42, latent.vars=c("Sample"), return.thresh = 0.01, densify=F)
  return(cldegs)
}, cl = 2)

gc(full=T)

# Organize DEG lists
comb.cldegs.list.red <- lapply(comb.cldegs.list, rbindlist, use.names=T, fill=T, idcol="cluster")

# Store DEGs
save.xlsx(comb.cldegs.list.red, filename = file.path(OUTPUT_PATH3, "Aging_spatial_transcriptomics_organs_integrated_samples_cleaned_rev_2_seurat_MAST_LV_Sample_Age_112_vs_17_DEGs_by_cluster_annotation.xlsx"), asTable=T)
saveRDS(comb.cldegs.list.red, file = file.path(OUTPUT_PATH3, "Aging_spatial_transcriptomics_organs_integrated_samples_cleaned_rev_2_seurat_MAST_LV_Sample_Age_112_vs_17_DEGs_by_cluster_annotation.rds"))
#comb.cldegs.list.red <- readRDS(file.path(OUTPUT_PATH3, "Aging_spatial_transcriptomics_organs_integrated_samples_cleaned_rev_2_seurat_MAST_LV_Sample_Age_112_vs_17_DEGs_by_cluster_annotation.rds"))

# Filter DEGs
comb.cldegs.list.red.ft <- lapply(names(comb.cldegs.list.red), function(tissue) {
  deglist <- comb.cldegs.list.red[[tissue]]
  return(deglist[!(deglist$gene %in% comb.clmarkers.list[[tissue]]$gene),])
})
names(comb.cldegs.list.red.ft) <- names(comb.cldegs.list.red)

######
plot_single_gene_spatial <- function(tissue.objs, feature, path, ncol, ...) {
  for(tissue in names(tissue.objs)) {
    obj <- tissue.objs[[tissue]]
    DefaultAssay(obj) <- "Spatial"
    p1 <- plot_SpatialFeaturePlot_clean(obj, features = feature, slot = "data", ncol = ncol[tissue], crop = F, images=levels(obj$Sample), title=sprintf("%s expression", feature), keep.scale="feature", plot_titles=tstrsplit(levels(obj$Sample), "_", keep=c(1, 3)), ...)
    ggsave(sprintf("%s_%s_normalized_expression.png", tissue, feature), plot=p1, device = "png", path=path, width = 10, height=7, dpi=300)
  }
  return(NULL)
}
col_layouts <- c(rep(4, 6), 3, 4, 4, 5)
names(col_layouts) <- c("Brain1", "Brain2", "Brain3", "Brain4", "Brain5", "Heart", "Kidney", "Liver", "Lung", "Spleen")
plot_single_gene_spatial(integrated_objects, "C4b", path=OUTPUT_PATH3, ncol=col_layouts)
plot_single_gene_spatial(integrated_objects, "Irf7", path=OUTPUT_PATH3, ncol=col_layouts)
plot_single_gene_spatial(integrated_objects, "Lcn2", path=OUTPUT_PATH3, ncol=col_layouts)
plot_single_gene_spatial(integrated_objects, "C3", path=OUTPUT_PATH3, ncol=col_layouts)
plot_single_gene_spatial(integrated_objects, "Lyz2", path=OUTPUT_PATH3, ncol=col_layouts)
plot_single_gene_spatial(integrated_objects, "Igha", path=OUTPUT_PATH3, ncol=col_layouts)
plot_single_gene_spatial(integrated_objects, "Rgn", path=OUTPUT_PATH3, ncol=col_layouts)Ms4a7

plot_single_gene_violin <- function(tissue.objs, feature, path, ...) {
  for(tissue in names(tissue.objs)) {
    obj <- tissue.objs[[tissue]]
    DefaultAssay(obj) <- "Spatial"
    p1 <- VlnPlot(obj, features = feature, sort = F, assay = "Spatial", group.by = "cluster_annotation", slot = "data", split.by = "Age") + labs(x="", y="Normalized expression", fill="Age (weeks)") + theme(axis.text.x = element_text(size=6))
    ggsave(sprintf("%s_%s_normalized_expression_violin_by_cluster_annotation_and_AGE.png", tissue, feature), plot=p1, device = "png", path=path, width = 10, height=7, dpi=300)
  }
  return(NULL)
}
lung_ct_ref_markers <- read_csv(file.path(dirname(DATA_PATH), "reference", "lung_celltype_markers_latta.csv"), comment="#", col_names=c("Gene"))
lung_ct_ref_markers$Gene <- stringr::str_to_title(lung_ct_ref_markers$Gene)
for(gene in lung_ct_ref_markers$Gene) {
  plot_single_gene_violin(integrated_objects["Lung"], gene, path=file.path(OUTPUT_PATH, "for_lorenz_latta"))
}

# Analyze subcluster
find_subcluster_markers = function(obj) {
  print(dim(obj))
  print(levels(obj))
  obj.sclmarkers <- FindAllMarkers(obj, assay="RNA", slot="data", logfc.threshold=0.25, test.use="MAST", min.pct=0.1, verbose=T, only.pos=T, random.seed=42, latent.vars=NULL, return.thresh = 0.01, densify=F)
  obj.sclmarkers$diff_pct <- obj.sclmarkers$pct.1 - obj.sclmarkers$pct.2
  obj.sclmarkers$cluster <- as.integer(obj.sclmarkers$cluster)
  return(obj.sclmarkers)
}

# Split into subcluster
comb.list <- SplitObject(comb, split.by = "celltype_revised")
comb.list <- lapply(comb.list, function(obj) {
  obj$louvain_subcluster <- as.factor(obj$louvain_subcluster)
  Idents(obj) <- "louvain_subcluster"
  return(obj)
})
comb.sclmarkers.list <- pblapply(comb.list, find_subcluster_markers, cl=1)
comb.sclmarkers.list <- lapply(comb.sclmarkers.list, function(tbl) {
  tbl$cluster <- as.integer(tbl$cluster) -1
  return(tbl)
})
#saveRDS(comb.sclmarkers.list, file.path(BASE_PATH, "analysis", "cluster_markers", "_subcluster_markers.rds"))
#save.xlsx(comb.sclmarkers.list, filename = file.path(BASE_PATH, "analysis", "cluster_markers", "_subcluster_markers.xlsx"), order_by = "avg_log2FC", decreasing=T)

