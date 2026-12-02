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
OUTPUT_PATH <- file.path(DATA_PATH_INF, "markers")
OUTPUT_PATH2 <- file.path(DATA_PATH_INF, "clustering")
OUTPUT_PATH3 <- file.path(DATA_PATH_INF, "differential_expression")

# Load all cleaned samples for each tissue (excluding outliers)
integrated_files <- list.files(path=file.path(PIPELINE_OUTPUTS_INF$integrated, "filtered"), pattern = "*_cleaned.rds", full.names = T)
names(integrated_files) <- unlist(tstrsplit(basename(integrated_files), "_", keep=c(1)))
integrated_files <- integrated_files[!grepl("All", names(integrated_files))]
integrated_objects <- pblapply(integrated_files, function(integrated_file){
  obj <- readRDS(integrated_file)
  obj$ID <- as.factor(obj$ID)
  obj$Sex <- as.factor(obj$Sex)
  obj$Group <- factor(obj$Group, levels=c("ctrl", "day6"))
  obj$Sample <- factor(obj$Sample, levels=unique(obj@meta.data %>% arrange(Group, ID) %>% pull(Sample)))
  DefaultAssay(obj) <- "Spatial"
  obj$percent_ANKA <- PercentageFeatureSet(obj, pattern = "^ANKA-")
  DefaultAssay(obj) <- "integrated"
  return(obj)
}, cl=2)

# Fix seed
set.seed(42)

# Set primary clustering resolution for each tissue
integrated_objects$Brain <- FindClusters(integrated_objects$Brain, resolution = 1)
print(table(integrated_objects$Brain$Sample, integrated_objects$Brain$seurat_clusters))

integrated_objects$Bulb <- FindClusters(integrated_objects$Bulb, resolution = 0.6)
print(table(integrated_objects$Bulb$Sample, integrated_objects$Bulb$seurat_clusters))

integrated_objects$Kidney <- FindClusters(integrated_objects$Kidney, resolution = 0.5)
print(table(integrated_objects$Kidney$Sample, integrated_objects$Kidney$seurat_clusters))

integrated_objects$Liver <- FindClusters(integrated_objects$Liver, resolution = 0.2)
print(table(integrated_objects$Liver$Sample, integrated_objects$Liver$seurat_clusters))

integrated_objects$Lung <- FindClusters(integrated_objects$Lung, resolution = 0.5)
print(table(integrated_objects$Lung$Sample, integrated_objects$Lung$seurat_clusters))

DimPlot(integrated_objects$Brain, group.by = "seurat_clusters", cols="alphabet")
DimPlot(integrated_objects$Bulb, group.by = "seurat_clusters", cols="alphabet")

DimPlot(integrated_objects$Kidney, group.by = "seurat_clusters", cols="alphabet")
DimPlot(integrated_objects$Liver, group.by = "seurat_clusters", cols="alphabet")
DimPlot(integrated_objects$Lung, group.by = "seurat_clusters", cols="alphabet")

composition_piechart <- function(tissue.obj){
  group_ctrl <- subset(tissue.obj, Group == "ctrl")
  comp_ctrl <- data.frame(table(group_ctrl$seurat_clusters))

  p1 <- ggplot(comp_ctrl, aes(x="", y=Freq, fill=Var1)) +
    geom_bar(stat="identity", width=1, color="white") +
    scale_fill_manual("Expression cluster", values=get_cluster_colors(levels(group_ctrl$seurat_clusters))) +
    coord_polar("y", start=0, direction=-1) +
    ggtitle("Controls") +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5))

  group_inf <- subset(tissue.obj, Group == "day6")
  comp_inf <- data.frame(table(group_inf$seurat_clusters))

  p2 <- ggplot(comp_inf, aes(x="", y=Freq, fill=Var1)) +
    geom_bar(stat="identity", width=1, color="white") +
    scale_fill_manual("Expression cluster", values=get_cluster_colors(levels(group_inf$seurat_clusters))) +
    coord_polar("y", start=0, direction=-1) +
    ggtitle("Infection (Day 6)") +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5))

  return(p1 / p2 + plot_layout(guides = 'collect'))
}

bp1 <- plot_SpatialDimPlot_clean(integrated_objects$Brain, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Brain$seurat_clusters)), ncol = 4, crop = F, images=levels(integrated_objects$Brain$Sample), title="Expression cluster", plot_titles=tstrsplit(levels(integrated_objects$Brain$Sample), "_", keep=c(1, 4)))
ggsave("UMAP_clusters_Brain_by_Group.png", plot=bp1, device = "png", path=OUTPUT_PATH2, width = 10, height=6, dpi=300)
bcomp1 <- composition_piechart(integrated_objects$Brain)
ggsave("Spot_cluster_composition_Brain_by_Group.png", plot=bcomp1, device = "png", path=OUTPUT_PATH2, width = 4, height=8, dpi=300)

bup1 <- plot_SpatialDimPlot_clean(integrated_objects$Bulb, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Bulb$seurat_clusters)), ncol = 4, crop = F, images=levels(integrated_objects$Bulb$Sample), title="Expression cluster", plot_titles=tstrsplit(levels(integrated_objects$Bulb$Sample), "_", keep=c(1, 4)))
ggsave("UMAP_clusters_Bulb_by_Group.png", plot=bup1, device = "png", path=OUTPUT_PATH2, width = 10, height=6, dpi=300)
bucomp1 <- composition_piechart(integrated_objects$Bulb)
ggsave("Spot_cluster_composition_Bulb_by_Group.png", plot=bucomp1, device = "png", path=OUTPUT_PATH2, width = 4, height=8, dpi=300)

kp1 <- plot_SpatialDimPlot_clean(integrated_objects$Kidney, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Kidney$seurat_clusters)), ncol = 5, crop = F, images=levels(integrated_objects$Kidney$Sample), title="Expression cluster", plot_titles=tstrsplit(levels(integrated_objects$Kidney$Sample), "_", keep=c(1, 4)))
ggsave("UMAP_clusters_Kidney_by_Group.png", plot=kp1, device = "png", path=OUTPUT_PATH2, width = 12, height=6, dpi=300)
kcomp1 <- composition_piechart(integrated_objects$Kidney)
ggsave("Spot_cluster_composition_Kidney_by_Group.png", plot=kcomp1, device = "png", path=OUTPUT_PATH2, width = 4, height=8, dpi=300)

lip1 <- plot_SpatialDimPlot_clean(integrated_objects$Liver, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Liver$seurat_clusters)), ncol = 5, crop = F, images=levels(integrated_objects$Liver$Sample), title="Expression cluster", plot_titles=tstrsplit(levels(integrated_objects$Liver$Sample), "_", keep=c(1, 4)))
ggsave("UMAP_clusters_Liver_by_Group.png", plot=lip1, device = "png", path=OUTPUT_PATH2, width = 12, height=6, dpi=300)
licomp1 <- composition_piechart(integrated_objects$Liver)
ggsave("Spot_cluster_composition_Liver_by_Group.png", plot=licomp1, device = "png", path=OUTPUT_PATH2, width = 4, height=8, dpi=300)

lup1 <- plot_SpatialDimPlot_clean(integrated_objects$Lung, group.by = "seurat_clusters", cols=get_cluster_colors(levels(integrated_objects$Lung$seurat_clusters)), ncol = 4, crop = F, images=levels(integrated_objects$Lung$Sample), title="Expression cluster", plot_titles=tstrsplit(levels(integrated_objects$Lung$Sample), "_", keep=c(1, 4)))
ggsave("UMAP_clusters_Lung_by_Group.png", plot=lup1, device = "png", path=OUTPUT_PATH2, width = 10, height=6, dpi=300)
lucomp1 <- composition_piechart(integrated_objects$Lung)
ggsave("Spot_cluster_composition_Lung_by_Group.png", plot=lucomp1, device = "png", path=OUTPUT_PATH2, width = 4, height=8, dpi=300)

# Analyze cluster markers
comb.clmarkers.list <- pblapply(integrated_objects, function(tissue.obj, return.thresh=0.01) {
  DefaultAssay(tissue.obj) <- "Spatial"
  Idents(tissue.obj) <- "seurat_clusters"
  tissue <- tissue.obj$Tissue[[1]]
  logfc.threshold <- ifelse(tissue %in% c("Kidney", "Liver", "Lung"), 0.1, 0.25)
  print(sprintf("Using a logfc threshold of %g for tissue %s", logfc.threshold, tissue))
  mouse_features <- rownames(tissue.obj)[grepl("mm39-", rownames(tissue.obj))]
  clmarkers <- FindAllMarkers(tissue.obj, assay="Spatial", features=mouse_features, slot="data", logfc.threshold=logfc.threshold, test.use="MAST", min.pct=0.1, verbose=T, only.pos=T, random.seed=42, latent.vars=c("Sample"), return.thresh = return.thresh, densify=F)
  clmarkers$gene <- rownames(clmarkers)
  clmarkers$diff_pct <- clmarkers$pct.1 - clmarkers$pct.2
  clmarkers$cluster <- as.integer(clmarkers$cluster) -1
  clmarkers <- clmarkers[clmarkers$p_val_adj < return.thresh,]
  return(clmarkers)
}, cl = 1)

sapply(comb.clmarkers.list, dim)
gc(full=T)

table(comb.clmarkers.list$Brain$cluster)
table(comb.clmarkers.list$Bulb$cluster)
table(comb.clmarkers.list$Kidney$cluster)
table(comb.clmarkers.list$Liver$cluster)
table(comb.clmarkers.list$Lung$cluster)

save.xlsx(comb.clmarkers.list, filename = file.path(OUTPUT_PATH, "Infection_spatial_transcriptomics_organs_integrated_samples_cleaned_rev_2_seurat_MAST_LV_Sample_cluster_markers.xlsx"), order_by = "avg_log2FC", decreasing=T, asTable=T)
saveRDS(comb.clmarkers.list, file = file.path(OUTPUT_PATH, "Infection_spatial_transcriptomics_organs_integrated_samples_cleaned_rev_2_seurat_MAST_LV_Sample_cluster_markers.rds"))
#comb.clmarkers.list <- readRDS(file.path(OUTPUT_PATH, "Infection_spatial_transcriptomics_organs_integrated_samples_cleaned_rev_2_seurat_MAST_LV_Sample_cluster_markers.rds"))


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
SpatialDimPlot(integrated_objects$Lung, alpha=0.4, group.by = "seurat_clusters", cols=get_single_cluster_colormap("0", levels(integrated_objects$Lung)), ncol=4, images=levels(integrated_objects$Lung$Sample))+ plot_layout(guides="collect")
# Example: Highlight each cluster from one tissue in one plot
plot_all_clusters(integrated_objects$Lung, OUTPUT_PATH2, 4)

# Annotate Brain
# Brain corresponds to: https://atlas.brain-map.org/atlas?atlas=1&plate=100960236
brain_cluster_map <- c("0" = "Hypothalamus", "1" = "Globus pallidus", "2" = "White matter", "3" = "Cortex layer II",
                        "4" = "Thalamus 1", "5"="Striatum", "6" = "Thalamus 1", "7" = "Stratum radiatum",
                        "8" = "Cortex layer III", "9" = "Cortex layer I", "10" = "Thalamus 1", "11" = "Tissue border",
                        "12" = "Cortex layer V", "13" = "Amygdala 1", "14" = "Retrospinal area 1", "15" = "Cortex layer IV",
                        "16" = "Cortical subplate", "17" = "Piriform area", "18" = "White matter", "19" = "Cortex layer V",
                        "20" = "Basolateral amygdalar nucleus", "21" = "Hypothalamus", "22" = "Choroid plexus", "23" = "Cortex layer VI",
                        "24" = "Thalamus 2 & 3", "25" = "Thalamic reticular nucleus", "26" = "Entorhinal area",
                        "27" = "CA1-3", "28" = "Dentate gyrus", "29" = "CA1-3", "30" = "Tissue border",
                        "31" = "CA1-3")
integrated_objects$Brain$cluster_annotation <- plyr::mapvalues(integrated_objects$Brain$seurat_clusters, names(brain_cluster_map), brain_cluster_map)
integrated_objects$Brain$cluster_annotation <- factor(integrated_objects$Brain$cluster_annotation, levels=sort(names(palettes$Brain_clusters)[sort(match(levels(integrated_objects$Brain$cluster_annotation), names(palettes$Brain_clusters)))]))
spatial_annotation_plot_brain <- plot_SpatialDimPlot_clean(integrated_objects$Brain, title="Clusters", group.by = "cluster_annotation", cols=palettes$Brain_clusters, ncol=4, images=levels(integrated_objects$Brain$Sample), plot_titles=tstrsplit(levels(integrated_objects$Brain$Sample), "_", keep=c(4, 3)), stroke=0.1)
ggsave("INF_Brain_clustering_annotation_over_integrated_sample_images_by_group.pdf", spatial_annotation_plot_brain, device = "pdf", path = OUTPUT_PATH2, width = 15, height=5, dpi = 300)
white_brain <- plot_SpatialDimPlot_clean(integrated_objects$Brain, title="Tissue", group.by = "Tissue", cols="#F0F0F0", ncol=4, images=levels(integrated_objects$Brain$Sample), plot_titles=tstrsplit(levels(integrated_objects$Brain$Sample), "_", keep=c(4, 3)), alpha=0.15, stroke=0.1) & NoLegend()
ggsave("INF_Brain_plain_spots_over_integrated_sample_images.pdf", white_brain, device = "pdf", path = OUTPUT_PATH2, width = 10, height=5, dpi = 300)

# Annotate Bulb
## Sources:
# 1) Allen Reference Atlas – Mouse Brain [brain atlas]. Available from atlas.brain-map.org.
# Bulb corresponds to: https://atlas.brain-map.org/atlas?atlas=1&plate=100960512
bulb_cluster_map <- c("0" = "Granule layer border", "1" = "Glomerular layer", "2" = "Outer plexiform layer", "3" = "Granule layer",
                      "4" = "Outer plexiform layer", "5"="Glomerular layer border", "6" = "Tissue border", "7" = "Olfactory nerve layer",
                      "8" = "Olfactory nerve layer", "9" = "Mitral layer", "10" = "Inner plexiform layer", "11" = "Anterior commissure")
integrated_objects$Bulb$cluster_annotation <- plyr::mapvalues(integrated_objects$Bulb$seurat_clusters, names(bulb_cluster_map), bulb_cluster_map)
integrated_objects$Bulb$cluster_annotation <- factor(integrated_objects$Bulb$cluster_annotation, levels=sort(names(palettes$Bulb_clusters)[sort(match(levels(integrated_objects$Bulb$cluster_annotation), names(palettes$Bulb_clusters)))]))
spatial_annotation_plot_bulb <- plot_SpatialDimPlot_clean(integrated_objects$Bulb, title="Clusters", group.by = "cluster_annotation", cols=palettes$Bulb_clusters, ncol=4, images=levels(integrated_objects$Bulb$Sample), plot_titles=tstrsplit(levels(integrated_objects$Bulb$Sample), "_", keep=c(4, 3)), stroke=0.1)
ggsave("INF_Bulb_clustering_annotation_over_integrated_sample_images_by_group.pdf", spatial_annotation_plot_bulb, device = "pdf", path = OUTPUT_PATH2, width = 15, height=5, dpi = 300)
white_bulb <- plot_SpatialDimPlot_clean(integrated_objects$Bulb, title="Tissue", group.by = "Tissue", cols="#F0F0F0", ncol=4, images=levels(integrated_objects$Bulb$Sample), plot_titles=tstrsplit(levels(integrated_objects$Bulb$Sample), "_", keep=c(4, 3)), alpha=0.15, stroke=0.1) & NoLegend()
ggsave("INF_Bulb_plain_spots_over_integrated_sample_images.pdf", white_bulb, device = "pdf", path = OUTPUT_PATH2, width = 10, height=5, dpi = 300)

# Annotate Kidney
## Sources:
# 1) https://www.nature.com/articles/s41467-021-22266-1
# 2) https://www.nature.com/articles/s41586-023-05769-3
VlnPlot(integrated_objects$Kidney, features = c("mm39-Uncx", "mm39-Nphs2", "mm39-Akr1c21", "mm39-Slc12a1", "mm39-Slc12a3", "mm39-Trpv5", "mm39-Aqp2", "mm39-Atp6v1g3", "mm39-Egfl7", "mm39-C1qb", "mm39-Col3a1"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Kidney, features = c("mm39-Syt1", "mm39-Tnc"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Kidney, features = c("mm39-Slc12a1", "mm39-Slc12a3", "mm39-Hnf4a", "mm39-Aqp1", "mm39-Scnn1b", "mm39-Atp6v1g3", "mm39-Calb1"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Kidney, features = c("mm39-Slc4a1", "mm39-Atp6v1g3", "mm39-Aqp2", "mm39-Egr1", "mm39-Hspa1a"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Kidney, features = c("mm39-Hnf4a", "mm39-Slc5a12", "mm39-Slc7a13", "mm39-Havcr1", "mm39-Mki67", "Slc22a6"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
kidney_cluster_map <- c("0" = "Inner medulla", "1" = "Proximal tubuli S1 (Cortex)", "2" = "Inner stripe of outer medulla", "3" = "Papilla",
                        "4" = "Outer stripe of outer medulla", "5"="Cortex", "6" = "Blood / immune cells", "7" = "Proximal tubuli S2/S3 (Cortex)",
                        "8" = "Proximal tubuli S2/S3 (Cortex)", "9" = "Inner medulla", "10" = "Medullary rays (Cortex)", "11" = "Inner medulla",
                        "12" = "Distal tubular cells (Cortex)", "13" = "Border adipose tissue", "14" = "Proximal tubuli S2 (Cortex)", "15" = "Blood vessels",
                        "16" = "Podocyte in renal corpuscle (Cortex)", "17"="SMCs and FIBs (Interstitium and vasculature)", "18" = "Blood / immune cells")
integrated_objects$Kidney$cluster_annotation <- plyr::mapvalues(integrated_objects$Kidney$seurat_clusters, names(kidney_cluster_map), kidney_cluster_map)
integrated_objects$Kidney$cluster_annotation <- factor(integrated_objects$Kidney$cluster_annotation, levels=sort(levels(integrated_objects$Kidney$cluster_annotation)))
spatial_annotation_plot_kidney <- plot_SpatialDimPlot_clean(integrated_objects$Kidney, title="Clusters", group.by = "cluster_annotation", cols=get_cluster_colors(levels(integrated_objects$Kidney$cluster_annotation)), ncol=5, images=levels(integrated_objects$Kidney$Sample), plot_titles=tstrsplit(levels(integrated_objects$Kidney$Sample), "_", keep=c(4, 3)), stroke=0.1)
ggsave("INF_Kidney_clustering_annotation_over_integrated_sample_images_by_group.pdf", spatial_annotation_plot_kidney, device = "pdf", path = OUTPUT_PATH2, width = 15, height=5, dpi = 300)
white_kidney <- plot_SpatialDimPlot_clean(integrated_objects$Kidney, title="Tissue", group.by = "Tissue", cols="#F0F0F0", ncol=5, images=levels(integrated_objects$Kidney$Sample), plot_titles=tstrsplit(levels(integrated_objects$Kidney$Sample), "_", keep=c(4, 3)), alpha=0.15, stroke=0.1) & NoLegend()
ggsave("INF_Kidney_plain_spots_over_integrated_sample_images.pdf", white_kidney, device = "pdf", path = OUTPUT_PATH2, width = 10, height=5, dpi = 300)

# Annotate Liver
## Sources:
# 1) https://www.sciencedirect.com/science/article/pii/S2001037023002337
VlnPlot(integrated_objects$Liver, features = c("mm39-Alb", "mm39-Serpina3k", "mm39-Epcam", "mm39-Tspan8", "mm39-Hpd", "mm39-Fabp4"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Liver, features = c("mm39-Glul", "mm39-Hamp2", "mm39-Hal", "mm39-Oat", "mm39-Sds", "mm39-Gulo", "mm39-Lyz2", "mm39-Cd74", "mm39-Saa1", "mm39-Saa2", "mm39-Rsad2"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Liver, features = c("mm39-Spp1", "mm39-Cyp2f2", "mm39-Hsd17b13", "mm39-Lars2", "mm39-Rgn", "mm39-Lhpp", "mm39-Igkc", "mm39-Ighm"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Liver, features = c("mm39-Clec4f", "mm39-Lyz2", "mm39-Csf1r", "mm39-Clec1b", "mm39-Vsig4", "mm39-Adgre1"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
#VlnPlot(integrated_objects$Liver, features = c("mm39-Rgn"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data", split.by = "Group")
liver_cluster_map <- c("0" = "Periportal hepatocytes", "1" = "Periportal hepatocytes", "2" = "Midlobular hepatocytes", "3" = "Pericentral hepatocytes (Glul+)",
                       "4" = "Blood vessels / Connective tissue", "5"="Kupffer cells", "6" = "Immune cells", "7" = "Rsad2+ Cmpk2+ cells (Sinusoide)", "8" = "Immune cells")
integrated_objects$Liver$cluster_annotation <- plyr::mapvalues(integrated_objects$Liver$seurat_clusters, names(liver_cluster_map), liver_cluster_map)
integrated_objects$Liver$cluster_annotation <- factor(integrated_objects$Liver$cluster_annotation, levels=sort(levels(integrated_objects$Liver$cluster_annotation)))
spatial_annotation_plot_liver <- plot_SpatialDimPlot_clean(integrated_objects$Liver, title="Clusters", group.by = "cluster_annotation", cols=get_cluster_colors(levels(integrated_objects$Liver$cluster_annotation)), ncol=5, images=levels(integrated_objects$Liver$Sample), plot_titles=tstrsplit(levels(integrated_objects$Liver$Sample), "_", keep=c(4, 3)), stroke=0.1)
ggsave("INF_Liver_clustering_annotation_over_integrated_sample_images_by_group.pdf", spatial_annotation_plot_liver, device = "pdf", path = OUTPUT_PATH2, width = 15, height=5, dpi = 300)
white_liver <- plot_SpatialDimPlot_clean(integrated_objects$Liver, title="Tissue", group.by = "Tissue", cols="#F0F0F0", ncol=5, images=levels(integrated_objects$Liver$Sample), plot_titles=tstrsplit(levels(integrated_objects$Liver$Sample), "_", keep=c(4, 3)), alpha=0.15, stroke=0.1) & NoLegend()
ggsave("INF_Liver_plain_spots_over_integrated_sample_images.pdf", white_liver, device = "pdf", path = OUTPUT_PATH2, width = 10, height=5, dpi = 300)

# Annotate Lung
## Sources:
# 1) https://www.nature.com/articles/s41467-023-40173-5
VlnPlot(integrated_objects$Lung, features = c("mm39-Atp2a3", "mm39-Scgb3a2", "mm39-Hp", "mm39-Cbr2", "mm39-Wfdc2"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Lung, features = c("mm39-Slc34a2", "mm39-Sftpc", "mm39-Lamp3"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Lung, features = c("mm39-Tspan7", "mm39-Ccl21a", "mm39-Slc6a2", "mm39-Mmrn1", "mm39-Vwf"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Lung, features = c("mm39-Acta2", "mm39-Cnn1", "mm39-Myl9", "mm39-Myh11", "mm39-Tagln", "mm39-Tpm2", "mm39-Des"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Lung, features = c("mm39-Ccdc153", "mm39-Cyp2s1"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Lung, features = c("mm39-Gprc5a", "mm39-Hopx"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Lung, features = c("mm39-Msln", "mm39-Igfbp5", "mm39-Upk3b", "mm39-C4b", "mm39-Rarres2", "mm39-C3"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Lung, features = c("mm39-Myl7", "mm39-Myl4", "mm39-Myh6", "mm39-Mb"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Lung, features = c("mm39-Itga2b", "mm39-Nrgn", "mm39-Gp5"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Lung, features = c("mm39-Ifi27l2a", "mm39-Cfd", "mm39-Fabp4", "mm39-Cd68", "mm39-Cd14", "mm39-Vcan"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Lung, features = c("mm39-Ager", "mm39-C1qa", "mm39-Rgcc", "mm39-Ndnf"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Lung, features = c("mm39-Ccl5", "mm39-Gzma"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data")
VlnPlot(integrated_objects$Lung, features = c("mm39-Ifi27l2a"), ncol=4, sort = F, assay = "Spatial", group.by = "seurat_clusters", slot = "data", split.by = "Group")
lung_cluster_map <- c("0" = "Pulmonary vascular endothelium", "1" = "Leukocytes", "2" = "Secretory cells (Epithelial layer)", "3" = "Alveolar region",
                      "4" = "Smooth muscle cells", "5"="Degraded tissue", "6" = "Pulmonary lymphatic vessels", "7" = "Deuterosomal and ciliated cells (Respiratory epithelium)",
                      "8" = "Blood / immune cells", "9" = "Plasma cells", "10" = "Mesenchymal cells (AF2)", "11" = "Pulmonary vascular endothelium",
                      "12" = "AT1 / AT2 cells (Epithelial layer)", "13" = "Mesothelial cells (Mesothelium)", "14" = "Smooth muscle cells")
integrated_objects$Lung$cluster_annotation <- plyr::mapvalues(integrated_objects$Lung$seurat_clusters, names(lung_cluster_map), lung_cluster_map)
integrated_objects$Lung$cluster_annotation <- factor(integrated_objects$Lung$cluster_annotation, levels=sort(levels(integrated_objects$Lung$cluster_annotation)))
spatial_annotation_plot_lung <- plot_SpatialDimPlot_clean(integrated_objects$Lung, title="Clusters", group.by = "cluster_annotation", cols=get_cluster_colors(levels(integrated_objects$Lung$cluster_annotation)), ncol=4, images=levels(integrated_objects$Lung$Sample), plot_titles=tstrsplit(levels(integrated_objects$Lung$Sample), "_", keep=c(4, 3)), stroke=0.1)
ggsave("INF_Lung_clustering_annotation_over_integrated_sample_images_by_group.pdf", spatial_annotation_plot_lung, device = "pdf", path = OUTPUT_PATH2, width = 15, height=5, dpi = 300)
white_lung <- plot_SpatialDimPlot_clean(integrated_objects$Lung, title="Tissue", group.by = "Tissue", cols="#F0F0F0", ncol=4, images=levels(integrated_objects$Lung$Sample), plot_titles=tstrsplit(levels(integrated_objects$Lung$Sample), "_", keep=c(4, 3)), alpha=0.15, stroke=0.1) & NoLegend()
ggsave("INF_Lung_plain_spots_over_integrated_sample_images.pdf", white_lung, device = "pdf", path = OUTPUT_PATH2, width = 10, height=5, dpi = 300)

###
# Store updated Seurat objects on disk
pblapply(integrated_objects, function(tissue.obj) {
  DefaultAssay(tissue.obj) = "integrated"
  Idents(tissue.obj) = "cluster_annotation"
  tissue = unique(tissue.obj$Tissue)
  saveRDS(tissue.obj, file.path(PIPELINE_OUTPUTS_INF$integrated, "filtered", sprintf("%s_cleaned_annotated_rev2.rds", tissue)))
}, cl=3)

# Store updated markers file on disk
cluster_annotation_maps <- list(brain_cluster_map, bulb_cluster_map, kidney_cluster_map, liver_cluster_map, lung_cluster_map)
names(cluster_annotation_maps) <- names(comb.clmarkers.list)
comb.clmarkers.list.annot <- lapply(names(comb.clmarkers.list), function(tissue){
  comb.clmarkers <- comb.clmarkers.list[[tissue]]
  comb.clmarkers$cluster_annotation <- plyr::mapvalues(comb.clmarkers$cluster, names(cluster_annotation_maps[[tissue]]), cluster_annotation_maps[[tissue]])
  setcolorder(comb.clmarkers, "gene")
  setorder(comb.clmarkers, cluster, -p_val_adj)
  return(comb.clmarkers)
})
names(comb.clmarkers.list.annot) <- names(comb.clmarkers.list)
save.xlsx(comb.clmarkers.list.annot, filename = file.path(OUTPUT_PATH, "Infection_spatial_transcriptomics_organs_integrated_samples_cleaned_rev_2_seurat_MAST_LV_Sample_cluster_markers_with_annotations.xlsx"), asTable=T)
saveRDS(comb.clmarkers.list.annot, file = file.path(OUTPUT_PATH, "Infection_spatial_transcriptomics_organs_integrated_samples_cleaned_rev_2_seurat_MAST_LV_Sample_cluster_markers_with_annotations.rds"))

####
# Analyze infection DEGs per cluster
comb.cldegs.list <- pblapply(integrated_objects, function(tissue.obj) {
  DefaultAssay(tissue.obj) <- "Spatial"
  Idents(tissue.obj) <- "cluster_annotation"
  cldegs <- FindMarkersAll(tissue.obj, ident.1="day6", ident.2="ctrl", group.by="Group", assay="Spatial", slot="data", logfc.threshold=0.25, test.use="MAST", min.pct=0.1, verbose=T, only.pos=F, random.seed=42, latent.vars=c("Sample"), return.thresh = 0.01, densify=F)
  return(cldegs)
}, cl = 2)

gc(full=T)

# Organize DEG lists
comb.cldegs.list.red <- lapply(comb.cldegs.list, rbindlist, use.names=T, fill=T, idcol="cluster")

# Store DEGs
save.xlsx(comb.cldegs.list.red, filename = file.path(OUTPUT_PATH3, "Infection_spatial_transcriptomics_organs_integrated_samples_cleaned_rev_2_seurat_MAST_LV_Sample_Group_day6_vs_ctrl_DEGs_by_cluster_annotation.xlsx"), asTable=T)
saveRDS(comb.cldegs.list.red, file = file.path(OUTPUT_PATH3, "Infection_spatial_transcriptomics_organs_integrated_samples_cleaned_rev_2_seurat_MAST_LV_Sample_Group_day6_vs_ctrl_DEGs_by_cluster_annotation.rds"))
#comb.cldegs.list.red <- readRDS(file.path(OUTPUT_PATH3, "Infection_spatial_transcriptomics_organs_integrated_samples_cleaned_rev_2_seurat_MAST_LV_Sample_Group_day6_vs_ctrl_DEGs_by_cluster_annotation.rds"))

# Filter DEGs
comb.cldegs.list.red.ft <- lapply(names(comb.cldegs.list.red), function(tissue) {
  deglist <- comb.cldegs.list.red[[tissue]]
  return(deglist[!(deglist$gene %in% comb.clmarkers.list[[tissue]]$gene),])
})
names(comb.cldegs.list.red.ft) <- names(comb.cldegs.list.red)

######
plot_single_gene <- function(tissue.objs, feature, path, ncol, ...) {
  for(tissue in names(tissue.objs)) {
    obj <- tissue.objs[[tissue]]
    DefaultAssay(obj) <- "Spatial"
    p1 <- plot_SpatialFeaturePlot_clean(obj, features = feature, slot = "data", ncol = ncol[tissue], crop = F, images=levels(obj$Sample), title=sprintf("%s expression", feature), keep.scale="feature", plot_titles=tstrsplit(levels(obj$Sample), "_", keep=c(1, 4)), ...)
    ggsave(sprintf("%s_%s_normalized_expression.png", tissue, feature), plot=p1, device = "png", path=path, width = ifelse(ncol[tissue] < 5, 10, 12), height=6, dpi=300)
  }
  return(NULL)
}
col_layouts <- c(4, 4, 5, 5, 4)
names(col_layouts) <- c("Brain", "Bulb", "Kidney", "Liver", "Lung")
plot_single_gene(integrated_objects, "mm39-C4b", path=OUTPUT_PATH3, ncol=col_layouts)
plot_single_gene(integrated_objects, "mm39-Irf7", path=OUTPUT_PATH3, ncol=col_layouts)
plot_single_gene(integrated_objects, "mm39-Lcn2", path=OUTPUT_PATH3, ncol=col_layouts)
plot_single_gene(integrated_objects, "mm39-C3", path=OUTPUT_PATH3, ncol=col_layouts)
plot_single_gene(integrated_objects, "mm39-Lyz2", path=OUTPUT_PATH3, ncol=col_layouts)
plot_single_gene(integrated_objects, "mm39-Igha", path=OUTPUT_PATH3, ncol=col_layouts)

plot_single_gene_violin <- function(tissue.objs, feature, path, ...) {
  for(tissue in names(tissue.objs)) {
    obj <- tissue.objs[[tissue]]
    DefaultAssay(obj) <- "Spatial"
    p1 <- VlnPlot(obj, features = feature, sort = F, assay = "Spatial", group.by = "cluster_annotation", slot = "data", split.by = "Group") + labs(x="", y="Normalized expression", fill="Group") + theme(axis.text.x = element_text(size=6))
    ggsave(sprintf("%s_%s_normalized_expression_violin_by_cluster_annotation_and_group.png", tissue, feature), plot=p1, device = "png", path=path, width = 10, height=7, dpi=300)
  }
  return(NULL)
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

