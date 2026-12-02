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
library(forcats)
library(ggrepel)
library(ComplexHeatmap)
#if (!require(devtools)) install.packages("devtools")
#devtools::install_github("gaospecial/ggVennDiagram")
#install.packages("ggdendro")
#install.packages("fmsb")
library(ggVennDiagram)
library(viridis)
library(ggdendro)
library(fmsb)
#library(cowplot)

OUTPUT_PATH <- file.path(DATA_PATH_INF, "differential_expression")
OUTPUT_PATH2 <- file.path(DATA_PATH_INF, "ANKA_analysis")
OUTPUT_PATH3 <- file.path(DATA_PATH_INF, "pseudobulk")

# Fix seed
set.seed(42)

# Load all integrated objects from the infection cohort
integrated_files <- list.files(path=file.path(PIPELINE_OUTPUTS_INF$integrated, "filtered"), pattern = "*_cleaned_annotated_rev2.rds", full.names = T)
names(integrated_files) <- unlist(tstrsplit(basename(integrated_files), "_", keep=c(1)))
integrated_objects <- pblapply(integrated_files, readRDS, cl=2)
integrated_objects <- lapply(integrated_objects, function(obj) {
  obj$Group_plot <- recode_factor(obj$Group, "ctrl" = "Controls", "day6" = "Infection Day6")
  return(obj)
})

## Generate pseudobulk expression matrices
integrated_objects.bulk <- imap(integrated_objects, function(obj, name) {
  obj.bulk <- AggregateExpression(obj, group.by = c("Group", "Sample"), return.seurat = TRUE)
  levels(obj.bulk) <- c("day6", "ctrl")
  obj.bulk$Tissue <- name
  obj.bulk$Sample <- gsub("ctrl_|day6_", "", names(obj.bulk@active.ident))
  return(obj.bulk)
})

integrated_objects.bulk.by_sample_clusters <- imap(integrated_objects, function(obj, name) {
  obj.bulk <- AggregateExpression(obj, group.by = c("Group", "Sample", "cluster_annotation"), return.seurat = TRUE)
  levels(obj.bulk) <- c("day6", "ctrl")
  obj.bulk$Tissue <- name
  obj.bulk$Sample <- apply(mapply(c, tstrsplit(names(obj.bulk@active.ident), "_", keep = c(2:8)), SIMPLIFY = T), 1, paste, collapse="_")
  obj.bulk$Cluster <- unlist(tstrsplit(names(obj.bulk@active.ident), "_", keep = c(9)))
  return(obj.bulk)
})

# Store pseudobulk objects on disk
for(obj.bulk in integrated_objects.bulk) {
  saveRDS(obj.bulk, file.path(OUTPUT_PATH3, sprintf("%s_cleaned_annotated_rev2_pseudobulk_by_sample.rds", unique(obj.bulk$Tissue))))
}

for(obj.bulk in integrated_objects.bulk.by_sample_clusters) {
  saveRDS(obj.bulk, file.path(OUTPUT_PATH3, sprintf("%s_cleaned_annotated_rev2_pseudobulk_by_sample_clusters.rds", unique(obj.bulk$Tissue))))
}

###### Analyze and plot infection DEG results
comb.cldegs.inf.list.red <- readRDS(file.path(DATA_PATH_INF, "differential_expression/Infection_spatial_transcriptomics_organs_integrated_samples_cleaned_rev_2_seurat_MAST_LV_Sample_Group_day6_vs_ctrl_DEGs_by_cluster_annotation.rds"))

# Summarize the number of infection DEGs for all organs
comb.cldegs.inf.list.all <- rbindlist(comb.cldegs.inf.list.red, use.names = T, fill = F, idcol = "Tissue")
comb.cldegs.inf.list.all$direction <- ifelse(comb.cldegs.inf.list.all$avg_log2FC > 0, "Up", "Down")
deg_summary.all <- as.data.frame(table(comb.cldegs.inf.list.all$Tissue, comb.cldegs.inf.list.all$direction))
setnames(deg_summary.all, c("Tissue", "Direction", "DEG_count"))
deg_summary.all$Direction <- factor(deg_summary.all$Direction, levels=c("Up", "Down"))

deg_summary.all.plot <- ggplot(deg_summary.all, aes(Tissue, DEG_count, fill=Direction, label=DEG_count)) +
  geom_col() +
  geom_text(position = "stack") +
  scale_fill_manual(values=c("#ef8a62", "#67a9cf")) +
  labs(x="", y="Number of DEGs", fill="Infection dysregulation\n(Day6 vs. Ctrl)") +
  theme_classic() +
  theme(axis.text.x = element_text(angle=45, hjust=1))

ggsave("INF_number_of_DEGs_all_organs.pdf", deg_summary.all.plot, device = "pdf", path = OUTPUT_PATH, width = 4, height=3, dpi = 300)

# Make Upset plot for DEGs from all organs
comb.cldegs.inf.list.all.uniq <- unique(comb.cldegs.inf.list.all[,c("Tissue", "gene", "direction")])
comb.cldegs.inf.list.all.uniq$dummy <- 1
comb_mat.all <- make_comb_mat(dcast(comb.cldegs.inf.list.all.uniq, gene ~ Tissue + direction, fill=0, value.var="dummy", sep=" "))
comb_mat.all.ft <- comb_mat.all[comb_size(comb_mat.all) >= 10]
comb_mat.all.ft <- comb_mat.all.ft[order(comb_size(comb_mat.all.ft), decreasing=T)]

pdf(file.path(OUTPUT_PATH, "INF_upset_plot_DEGs_all_organs.pdf"), width = 7, height = 4)
UpSet(comb_mat.all.ft,
      comb_order = order(comb_size(comb_mat.all.ft), decreasing=T),
      comb_col = c(palettes$Tissues$Lung, palettes$Tissues$Lung, palettes$Tissues$Kidney, palettes$Tissues$Brain, palettes$Tissues$Liver, palettes$Tissues$Kidney, palettes$Tissues$Brain, "black", palettes$Tissues$Liver, "black", palettes$Tissues$Bulb, "black", "black", "black", "black", "black", "black", "black", "black", "black", "black", "black", "black", "black", "black", "black", palettes$Tissues$Bulb, "black", "black", "black", "black", "black", "black", "black", "black"),
      top_annotation = upset_top_annotation(comb_mat.all.ft, add_numbers = TRUE, show_annotation_name = F),
      right_annotation = upset_right_annotation(comb_mat.all.ft, add_numbers = TRUE, show_annotation_name = F, gp = gpar(col=NA, fill = ifelse(grepl("Up", set_name(comb_mat.all.ft)), "#ef8a62", "#67a9cf"))))
dev.off()

# Make barplot for each top cluster of DEGs from all organs
deg_summary.all.cluster <- as.data.frame(table(comb.cldegs.inf.list.all$Tissue, comb.cldegs.inf.list.all$direction, comb.cldegs.inf.list.all$cluster))
setnames(deg_summary.all.cluster, c("Tissue", "Direction", "Cluster", "DEG_count"))
deg_summary.all.cluster$Direction <- factor(deg_summary.all.cluster$Direction, levels=c("Up", "Down"))
deg_summary.all.cluster.ft <- deg_summary.all.cluster[deg_summary.all.cluster$DEG_count > 0,]
deg_summary.all.cluster.ft$Cluster <- factor(deg_summary.all.cluster.ft$Cluster, levels=rev(unique(deg_summary.all.cluster.ft$Cluster[order(deg_summary.all.cluster.ft$DEG_count, decreasing = T)])))

deg_summary.all.cluster.plot <- ggplot(deg_summary.all.cluster.ft, aes(Cluster, DEG_count, fill=Direction, color=Tissue, label=DEG_count, group=Tissue)) +
  geom_col() +
  scale_color_manual(values=c(unlist(palettes$Tissues))) +
  scale_fill_manual(values=c("#ef8a62", "#67a9cf")) +
  coord_flip() +
  labs(x="", y="Number of DEGs", fill="Infection dysregulation\n(Day6 vs. Ctrl)") +
  theme_classic() +
  guides(color=guide_legend(override.aes=list(fill=NA), order = 1)) +
  theme(axis.text.x = element_text(angle=45, hjust=1), plot.margin = margin(0.5,0.5,0.5,1.5,"cm")) # margin: top, right, bottom and left

ggsave("INF_number_of_DEGs_all_organ_clusters.pdf", deg_summary.all.cluster.plot, device = "pdf", path = OUTPUT_PATH, width = 10, height=10, dpi = 300)

# Make volcano plots for each organ
colormaps <- list(palettes$Brain_clusters, palettes$Bulb_clusters, palettes$Clusters, palettes$Clusters, palettes$Clusters)
names(colormaps) <- names(comb.cldegs.inf.list.red)

volcano_plots <- imap(comb.cldegs.inf.list.red, function(deg.list, tissue) {
  deg.list$nLog10_p_val_adj <- -log10(deg.list$p_val_adj)
  deg.list$capped_nLog10_p_val_adj <- sapply(deg.list$nLog10_p_val_adj, min, 100)

  p_volcano <- ggplot(deg.list, aes(x=avg_log2FC, y=capped_nLog10_p_val_adj, fill=cluster)) +
    geom_point(shape=21, color="black") +
    geom_vline(xintercept=c(-log2(1.5), log2(1.5)), col="red") +
    geom_hline(yintercept=-log10(0.001), col="red") +
    geom_hline(yintercept=100, col="grey", linetype="dashed") +
    scale_fill_manual(labels=function(x){str_wrap(x,width=30)}, values=colormaps[[tissue]]) +
    ylim(c(NA, 100)) +
    labs(x="Average log2(fold change)", y="-log10(p-value)", fill="Cluster", title=sprintf("%s DEGs", tissue)) +
    guides(fill=guide_legend(ncol=2)) +
    theme_classic() +
    theme(aspect.ratio = 1, plot.title = element_text(hjust=0.5))
  return(p_volcano)
})

# Save volcano plots on disk
imap(volcano_plots, function(vplot, tissue) {
  ggsave(sprintf("INF_volcano_plot_Group_day6_vs_ctrl_%s.pdf", tissue), vplot, device = "pdf", path = OUTPUT_PATH, width = 8, height=4, dpi = 300)
})

# Plot individual genes of interest
col_layouts <- c(4, 4, 5, 5, 4)
names(col_layouts) <- c("Brain", "Bulb", "Kidney", "Liver", "Lung")
DefaultAssay(integrated_objects$Brain) <- "Spatial"
DefaultAssay(integrated_objects$Bulb) <- "Spatial"
DefaultAssay(integrated_objects$Kidney) <- "Spatial"
DefaultAssay(integrated_objects$Liver) <- "Spatial"
DefaultAssay(integrated_objects$Lung) <- "Spatial"

# Brain
VlnPlot(integrated_objects$Brain, features = c("mm39-Serpina3n"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Brain, features = c("mm39-Sgk1"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Brain, features = c("mm39-Ifi27l2a"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Brain, features = c("mm39-C4b"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")

# Bulb
VlnPlot(integrated_objects$Bulb, features = c("mm39-Serpina3n"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Bulb, features = c("mm39-Cd274"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Bulb, features = c("mm39-Gbp2"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Bulb, features = c("mm39-Ctsc"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Bulb, features = c("mm39-Igtp"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Bulb, features = c("mm39-Irgm1"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Bulb, features = c("mm39-Iigp1"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Bulb, features = c("mm39-Ifitm3"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")

# Plot gene(s) correlated to their distance from the center & border of the olfactory bulb
integrated_objects$Bulb$cluster_annotation_plot <- factor(integrated_objects$Bulb$cluster_annotation, levels=levels(integrated_objects$Bulb$cluster_annotation)[c(1,4,5,6,7,9,3,2,8,10)])

bulb_inf_svg_vln_plot <- VlnPlot(integrated_objects$Bulb, cols=palettes$Groups$Bulb, features = c("mm39-Cst3"), assay = "Spatial", group.by = "cluster_annotation_plot", split.by = "Group_plot", idents=NULL, add.noise=F) +
  geom_smooth(aes(x=as.integer(integrated_objects$Bulb$cluster_annotation_plot), color=split), position=position_dodge(width = 0.8), method=loess, formula=y ~ log(x), show.legend = F, span=0.75, fullrange=T) +
  scale_x_discrete(labels=function(x){str_wrap(x,width=20)}) +
  scale_color_manual(values=palettes$Groups$Bulb) +
  ggtitle("Cystatin C (Cst3)") +
  labs(x="", y="Normalized expression\n(Olfactory bulb)", fill="Group") +
  theme(axis.text.x=element_text(angle=45, hjust=1))
bulb_inf_svg_vln_plot

bulb_inf_svg_spatial_plot <- plot_SpatialFeaturePlot_clean(integrated_objects$Bulb, features = c("mm39-Cst3"), slot = "data", ncol = 1, crop = F, images=levels(integrated_objects$Bulb$Sample)[c(3,7)], title=sprintf("Normalized\nexpression"), keep.scale="feature", plot_titles=tstrsplit(levels(integrated_objects$Bulb$Sample)[c(3,7)], "_", keep=c(1, 4)), keep_legend=c(2)) & theme(plot.tag.position = "top", plot.tag.location="margin")
bulb_inf_svg_spatial_plot

bulb_inf_svg_plot <- wrap_plots(bulb_inf_svg_vln_plot, bulb_inf_svg_spatial_plot, widths=c(2,1))
ggsave("INF_bulb_DEG_SVG_expression_example_violin_spatial_combined.pdf", bulb_inf_svg_plot, device="pdf", path = OUTPUT_PATH, width = 12, height=6, dpi = 300)

# Kidney
VlnPlot(integrated_objects$Kidney, features = c("mm39-Igkc"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Kidney, features = c("mm39-Slc22a7"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Kidney, features = c("mm39-Prlr"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Kidney, features = c("mm39-Ifi27l2a"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Kidney, features = c("mm39-Serpina3n"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")

# Liver
VlnPlot(integrated_objects$Liver, features = c("mm39-Prlr"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Liver, features = c("mm39-Ifi27l2a"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Liver, features = c("mm39-Serpina3n"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")

# Lung
VlnPlot(integrated_objects$Lung, features = c("mm39-Serpinh1"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Lung, features = c("mm39-Cd74"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Lung, features = c("mm39-Ifi27l2a"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Lung, features = c("mm39-Serpina3n"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")

# Plot clusters for specific areas to compare between control and infected lung
#lung_area.ctrl <- subset(integrated_objects$Lung, Sample == "INF_H303_M_Ctrl_Lung_GEX50_D1")
#lung_area.ctrl <- subset(lung_area.ctrl, infh303mctrllunggex50d1_imagerow > 250 & infh303mctrllunggex50d1_imagecol > 100, invert = F)
#lung_area.ctrl <- subset(lung_area.ctrl, infh303mctrllunggex50d1_imagerow < 450 & infh303mctrllunggex50d1_imagecol < 300, invert = F)
lung_area.ctrl <- subset(integrated_objects$Lung, Sample == "INF_H307_F_Ctrl_Lung_GEX51_B1")
lung_area.ctrl <- subset(lung_area.ctrl, infh307fctrllunggex51b1_imagerow > 150 & infh307fctrllunggex51b1_imagecol > 350, invert = F)
lung_area.ctrl <- subset(lung_area.ctrl, infh307fctrllunggex51b1_imagerow < 300 & infh307fctrllunggex51b1_imagecol < 600, invert = F)

lung_area.inf <- subset(integrated_objects$Lung, Sample == "INF_H299_M_Day6_Lung_GEX50_B1")
lung_area.inf <- subset(lung_area.inf, infh299mday6lunggex50b1_imagerow > 350, invert = F)
lung_area.inf <- subset(lung_area.inf, infh299mday6lunggex50b1_imagerow < 550 & infh299mday6lunggex50b1_imagecol < 200, invert = F)

plot_lung_area.ctrl <- SpatialDimPlot(lung_area.ctrl, images=c("INF_H307_F_Ctrl_Lung_GEX51_B1"), group.by=c("cluster_annotation"), cols=get_cluster_colors(levels(integrated_objects$Lung$cluster_annotation)), crop = T, label = F, alpha=0.6, stroke=0.1) & NoLegend() & ggtitle("Control pulmonary vein") & theme(plot.title = element_text(hjust=0.5))
plot_lung_area.ctrl
plot_lung_area.inf <- SpatialDimPlot(lung_area.inf, images=c("INF_H299_M_Day6_Lung_GEX50_B1"), group.by=c("cluster_annotation"), cols=get_cluster_colors(levels(integrated_objects$Lung$cluster_annotation)), crop = T, label = F, alpha=0.6, stroke=0.1) & NoLegend() & ggtitle("Infected pulmonary vein") & theme(plot.title = element_text(hjust=0.5))
plot_lung_area.inf

plot_lung_area.comb <- wrap_plots(plot_lung_area.ctrl, plot_lung_area.inf, ncol=1)
ggsave("INF_lung_ctrl_vs_day6_pulmonary_vein_spatial_clustering.pdf", plot_lung_area.comb, device = "pdf", path = OUTPUT_PATH, width = 4, height=6, dpi = 300)

# Plot the total spatial distribution of parasite (ANKA) genes for each tissue
brain_ANKA_spatial_plot <- plot_SpatialFeaturePlot_clean(integrated_objects$Brain, features = c("percent_ANKA"), slot = "data", ncol = col_layouts["Brain"], crop = F, images=levels(integrated_objects$Brain$Sample), title=sprintf("Percentage of\nANKA read counts"), keep.scale="feature", plot_titles=tstrsplit(levels(integrated_objects$Brain$Sample), "_", keep=c(1, 4)), keep_legend=NULL, stroke=0.1) + plot_annotation('Infected Brain', theme=theme(plot.title=element_text(hjust=0.5, size=24)))
ggsave("INF_Brain_percent_ANKA_reads_over_integrated_sample_images_by_group.pdf", brain_ANKA_spatial_plot, device = "pdf", path = OUTPUT_PATH2, width = 15, height=5, dpi = 300)

bulb_ANKA_spatial_plot <- plot_SpatialFeaturePlot_clean(integrated_objects$Bulb, features = c("percent_ANKA"), slot = "data", ncol = col_layouts["Bulb"], crop = F, images=levels(integrated_objects$Bulb$Sample), title=sprintf("Percentage of\nANKA read counts"), keep.scale="feature", plot_titles=tstrsplit(levels(integrated_objects$Bulb$Sample), "_", keep=c(1, 4)), keep_legend=NULL, stroke=0.1) + plot_annotation('Infected Olfactory Bulb', theme=theme(plot.title=element_text(hjust=0.5, size=24)))
ggsave("INF_Bulb_percent_ANKA_reads_over_integrated_sample_images_by_group.pdf", bulb_ANKA_spatial_plot, device = "pdf", path = OUTPUT_PATH2, width = 15, height=5, dpi = 300)

kidney_ANKA_spatial_plot <- plot_SpatialFeaturePlot_clean(integrated_objects$Kidney, features = c("percent_ANKA"), slot = "data", ncol = col_layouts["Kidney"], crop = F, images=levels(integrated_objects$Kidney$Sample), title=sprintf("Percentage of\nANKA read counts"), keep.scale="feature", plot_titles=tstrsplit(levels(integrated_objects$Kidney$Sample), "_", keep=c(1, 4)), keep_legend=NULL, stroke=0.1) + plot_annotation('Infected Kidney', theme=theme(plot.title=element_text(hjust=0.5, size=24)))
ggsave("INF_Kidney_percent_ANKA_reads_over_integrated_sample_images_by_group.pdf", kidney_ANKA_spatial_plot, device = "pdf", path = OUTPUT_PATH2, width = 15, height=5, dpi = 300)

liver_ANKA_spatial_plot <- plot_SpatialFeaturePlot_clean(integrated_objects$Liver, features = c("percent_ANKA"), slot = "data", ncol = col_layouts["Liver"], crop = F, images=levels(integrated_objects$Liver$Sample), title=sprintf("Percentage of\nANKA read counts"), keep.scale="feature", plot_titles=tstrsplit(levels(integrated_objects$Liver$Sample), "_", keep=c(1, 4)), keep_legend=NULL, stroke=0.1) + plot_annotation('Infected Liver', theme=theme(plot.title=element_text(hjust=0.5, size=24)))
ggsave("INF_Liver_percent_ANKA_reads_over_integrated_sample_images_by_group.pdf", liver_ANKA_spatial_plot, device = "pdf", path = OUTPUT_PATH2, width = 15, height=5, dpi = 300)

lung_ANKA_spatial_plot <- plot_SpatialFeaturePlot_clean(integrated_objects$Lung, features = c("percent_ANKA"), slot = "data", ncol = col_layouts["Lung"], crop = F, images=levels(integrated_objects$Lung$Sample), title=sprintf("Percentage of\nANKA read counts"), keep.scale="feature", plot_titles=tstrsplit(levels(integrated_objects$Lung$Sample), "_", keep=c(1, 4)), keep_legend=NULL, stroke=0.1) + plot_annotation('Infected Lung', theme=theme(plot.title=element_text(hjust=0.5, size=24)))
ggsave("INF_Lung_percent_ANKA_reads_over_integrated_sample_images_by_group.pdf", lung_ANKA_spatial_plot, device = "pdf", path = OUTPUT_PATH2, width = 15, height=5, dpi = 300)

# Plot the top variable parasite (ANKA) genes for each tissue
pbplots_ANKA_vgs <- imap(integrated_objects, function(obj, tissue) {
  obj <- FindVariableFeatures(obj, assay="Spatial", nfeatures=2000, verbose=T)
  obj <- ScaleData(obj, assay="Spatial", verbose=T)
  #VariableFeaturePlot(obj, selection.method = NULL, assay="Spatial", raster=T)
  var.features <- obj@assays$Spatial@meta.features
  setorder(var.features, -vst.mean)
  var.features.ANKA <- var.features[var.features$vst.variable & grepl("^ANKA-", rownames(var.features)),]
  ANKA_variable_genes <- gsub("^ANKA-", "", rownames(var.features.ANKA)[1:50])
  obj.bulk <- integrated_objects.bulk[[tissue]]
  obj.bulk$Group_plot <- recode_factor(obj.bulk$orig.ident, "ctrl" = "Controls", "day6" = "Infection Day6")
  rownames(obj.bulk@assays$Spatial@scale.data) <- gsub("^ANKA-", "", rownames(obj.bulk@assays$Spatial@scale.data))
  pb_ANKA_vgs_plot <- DoHeatmap(obj.bulk, features = ANKA_variable_genes, group.by = "Group_plot", group.colors=unlist(palettes$Groups[[tissue]]), assay="Spatial", slot="scale.data", size=4.5, hjust=0.5, angle=0, raster=T) +
    scale_fill_gradientn("Scaled pseudobulk\nexpression", colors = rev(brewer.pal(9, "RdBu")), na.value = "white") & #, limits=ggpmisc::symmetric_limits
    guides(colour = "none") & theme(axis.text = element_text(size = 8))
  ggsave(sprintf("INF_ANKA_svgs_%s_heatmap_scaled_pseudobulk_expression_by_group.png", tissue), plot = pb_ANKA_vgs_plot, device = "png", path=OUTPUT_PATH2, width = 6, height = 8)
  return(pb_ANKA_vgs_plot)
})
names(pbplots_ANKA_vgs) <- names(integrated_objects)

# Plot distribution of parasite (ANKA) reads
vplot_widths <- list(Brain=12, Bulb=8, Kidney=12, Liver=8, Lung=12)
vplots_ANKA <- imap(integrated_objects, function(obj, tissue) {
  vplot_ANKA <- VlnPlot(integrated_objects[[tissue]], features = "percent_ANKA", group.by = "cluster_annotation", split.by="Group_plot", add.noise = F, sort=T) +
    scale_x_discrete(labels=function(x){str_wrap(x,width=25)}) +
    scale_fill_manual("Group", values=palettes$Groups[[tissue]]) +
    ggtitle(sprintf("%s - Plasmodium berghei (ANKA) reads", tissue)) +
    labs(x="", y="Percentage of read counts per spot") +
    theme(axis.text.x = element_text(size=10))
  ggsave(sprintf("INF_%s_percent_ANKA_reads_ctrl_vs_day6_per_cluster.pdf", tissue), vplot_ANKA, device = "pdf", path = OUTPUT_PATH2, width = vplot_widths[[tissue]], height=6, dpi = 300)
  return(vplot_ANKA)
})
names(vplots_ANKA) <- names(integrated_objects)

# Summarize detection of parasite (ANKA) reads
ANKA_percentage <- rbindlist(lapply(integrated_objects, FetchData, vars=c("Group", "percent_ANKA")), idcol="Tissue")
ANKA_percentage_mean <- setDT(ANKA_percentage)[ , .(mean_percent_ANKA = round(mean(percent_ANKA)*100, digits=1)), by = c("Tissue", "Group")]
ANKA_percentage_mean.df <- as.data.frame(dcast(ANKA_percentage_mean, Group ~ Tissue, value.var = "mean_percent_ANKA"))
rownames(ANKA_percentage_mean.df) <- ANKA_percentage_mean.df$Group
ANKA_percentage_mean.df$Group <- NULL
# Add 2 lines to the dataframe: the max and min of each variable to show on the plot
ANKA_percentage_mean.df <- rbind(rep(10,5), rep(0,5), ANKA_percentage_mean.df)

# Color vectors
colors_border=c( rgb(0.2,0.5,0.5,0.9), rgb(0.8,0.2,0.5,0.9))
colors_in=c( rgb(0.2,0.5,0.5,0.4), rgb(0.8,0.2,0.5,0.4))

pdf(file.path(OUTPUT_PATH2, "INF_radar_percentage_ANKA_reads_all_tissues.pdf"), width=8, height=5, bg="white")
# Make radarchart
radarchart(ANKA_percentage_mean.df, seg=4, axistype=1,
            maxmin=T, title="Percentage of ANKA reads",
            #custom polygon
            pcol=colors_border, pfcol=colors_in, plwd=4, plty=1,
            #custom the grid
            cglcol="grey", cglty=1, axislabcol="grey", cglwd=0.8, caxislabels=paste(seq(0,10,2.5), "(%)"),
            #custom labels
            vlcex=1.2)

# Add group legend
legend(x=0.7, y=1.2, legend = names(palettes$Groups$Brain), bty = "n", pch=20 , col=c("#70627F", colors_in[2]), text.col = "black", cex=1.2, pt.cex=3)
dev.off()

# Define function to generate the coordinates for the six neighboring cells of a central spot picked from a hexagonal array
calculate_neighbor_spot_coordinates <- function(row, col) {
  return(list(upper_left=c(row-1, col-1), upper_right=c(row-1, col+1), right=c(row, col+2), lower_right=c(row+1, col+1), lower_left=c(row+1, col-1), left=c(row, col-2)))
}

# Make a dataframe containing all the neighbor coordinates for a central spot picked from a hexagonal array
make_neighbor_spot_coordinate_df <- function(spot) {
  neighbors_df <- as.data.frame(do.call(rbind, calculate_neighbor_spot_coordinates(spot["row"], spot["col"])))
  colnames(neighbors_df) <- c("row", "col")
  neighbors_df$direction <- rownames(neighbors_df)
  return(neighbors_df)
}

# Generate the list of neighbor barcode dataframes for each spot of interest in each tissue
neighbor_barcodes <- lapply(integrated_objects, function(obj) {
  obj.sub <- subset(obj, percent_ANKA > 0.5 & Group == "day6")
  neighbor_barcodes_list <- lapply(obj.sub@images, function(st_image){
    neighbor_df_list <- apply(st_image@coordinates, 1, make_neighbor_spot_coordinate_df)
    if(class(neighbor_df_list) == "data.frame") {
      neighbor_df_list = list(neighbor_df_list)
    }
    return(rbindlist(neighbor_df_list, idcol = "center_barcode"))
  })
  neighbor_barcodes_list <- imap(obj@images, function(st_image, image_name) {
    if(nrow(neighbor_barcodes_list[[image_name]]) > 0) {
      cds <- st_image@coordinates
      cds$barcode <- rownames(cds)
      cds.sel <- merge(cds, neighbor_barcodes_list[[image_name]], by=c("row", "col"))
      return(cds.sel)
    }
    return(data.frame())
  })
  return(rbindlist(neighbor_barcodes_list, idcol = "image"))
})

# Annotate infection centers and neighbors based on our ANKA read guided selection
for(obj.name in names(integrated_objects)) {
  integrated_objects[[obj.name]]$Spot_phenotype <- "Normal"
  integrated_objects[[obj.name]]@meta.data[WhichCells(integrated_objects[[obj.name]], expression=percent_ANKA > 0.5 & Group == "day6"),]$Spot_phenotype <- "Infested"
  integrated_objects[[obj.name]]$Spot_class <- "Normal"
  integrated_objects[[obj.name]]@meta.data[unique(neighbor_barcodes[[obj.name]]$barcode),]$Spot_class <- "Neighbor"
}

# Analyze gene expression at infection hot spots
infection_hotspot.markers <- lapply(integrated_objects, function(obj, return.thresh=0.05) {
  degs <- try(FindMarkers(obj, ident.1="Infested", ident.2="Normal", group.by="Spot_phenotype", assay="Spatial", slot="data", logfc.threshold=0.25, test.use="MAST", min.pct=0.1, verbose=T, only.pos=T, random.seed=42, latent.vars=c("Sample"), return.thresh = return.thresh, densify=F))
  if(inherits(degs, "try-error")) {
    return(NULL)
  }
  if(!is.null(degs) && nrow(degs) > 0){
    degs$diff_pct <- degs$pct.1 - degs$pct.2
    degs$gene <- rownames(degs)
    degs <- degs[degs$p_val_adj < return.thresh,]
  }
  return(degs)
})
# Analyze gene expression around infection hot spots
infection_neighborhood.markers <- lapply(integrated_objects, function(obj, return.thresh=0.05) {
  degs <- try(FindMarkers(obj, ident.1="Neighbor", ident.2="Normal", group.by="Spot_class", assay="Spatial", slot="data", logfc.threshold=0.25, test.use="MAST", min.pct=0.1, verbose=T, only.pos=T, random.seed=42, latent.vars=c("Sample"), return.thresh = return.thresh, densify=F))
  if(inherits(degs, "try-error")) {
    return(NULL)
  }
  if(!is.null(degs) && nrow(degs) > 0){
    degs$diff_pct <- degs$pct.1 - degs$pct.2
    degs$gene <- rownames(degs)
    degs <- degs[degs$p_val_adj < return.thresh,]
  }
  return(degs)
})

# Visualize individual genes of interest from the infection hot spot analysis
SpatialFeaturePlot(integrated_objects$Brain, features = c("percent_ANKA"), ncol=4)
SpatialFeaturePlot(integrated_objects$Bulb, features = c("percent_ANKA"), ncol=4)
SpatialFeaturePlot(integrated_objects$Kidney, features = c("percent_ANKA"), ncol=5)
SpatialFeaturePlot(integrated_objects$Liver, features = c("percent_ANKA"), ncol=5)
SpatialFeaturePlot(integrated_objects$Lung, features = c("percent_ANKA"), ncol=4)

SpatialFeaturePlot(integrated_objects$Brain, features = c("mm39-Ccl5"), ncol=4)
SpatialFeaturePlot(integrated_objects$Bulb, features = c("mm39-Ccl5"), ncol=4)
SpatialFeaturePlot(integrated_objects$Kidney, features = c("mm39-Ccl5"), ncol=5)
SpatialFeaturePlot(integrated_objects$Liver, features = c("mm39-Ccl5"), ncol=5)
SpatialFeaturePlot(integrated_objects$Lung, features = c("mm39-Ccl5"), ncol=4)

VlnPlot(integrated_objects$Brain, features = c("mm39-Ccl5", "mm39-Ccr1", "mm39-Ccr3", "mm39-Ccr4", "mm39-Ccr5"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Bulb, features = c("mm39-Ccl5", "mm39-Ccr1", "mm39-Ccr3", "mm39-Ccr4", "mm39-Ccr5"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Kidney, features = c("mm39-Ccl5", "mm39-Ccr1", "mm39-Ccr3", "mm39-Ccr4", "mm39-Ccr5"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Liver, features = c("mm39-Ccl5", "mm39-Ccr1", "mm39-Ccr3", "mm39-Ccr4", "mm39-Ccr5"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
VlnPlot(integrated_objects$Lung, features = c("mm39-Ccl5", "mm39-Ccr1", "mm39-Ccr3", "mm39-Ccr4", "mm39-Ccr5"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")

SpatialFeaturePlot(integrated_objects$Brain, features = c("mm39-Ccr5"), ncol=4)
SpatialFeaturePlot(integrated_objects$Bulb, features = c("mm39-Ccr5"), ncol=4)
SpatialFeaturePlot(integrated_objects$Kidney, features = c("mm39-Ccr5"), ncol=5)
SpatialFeaturePlot(integrated_objects$Liver, features = c("mm39-Ccr5"), ncol=5)
SpatialFeaturePlot(integrated_objects$Lung, features = c("mm39-Ccr5"), ncol=4)

# Explore one infection hot spot in more detail
View(neighbor_barcodes$Bulb[neighbor_barcodes$Bulb$image == "INF_H311_F_Day6_Bulb_GEX54_A1",])
bulb_area.inf.coord <- GetTissueCoordinates(integrated_objects$Bulb, image=c("INF_H311_F_Day6_Bulb_GEX54_A1"))
View(bulb_area.inf.coord["AATCTATGCCGGAGCC-1_6",])
bulb_area.inf <- subset(integrated_objects$Bulb, Sample == "INF_H311_F_Day6_Bulb_GEX54_A1")
bulb_area.inf <- subset(bulb_area.inf, infh311fday6bulbgex54a1_imagerow > 190 & infh311fday6bulbgex54a1_imagecol > 440, invert = F)
bulb_area.inf <- subset(bulb_area.inf, infh311fday6bulbgex54a1_imagerow < 230 & infh311fday6bulbgex54a1_imagecol < 490, invert = F)

plot_bulb_area.inf.center <- SpatialDimPlot(bulb_area.inf, images=c("INF_H311_F_Day6_Bulb_GEX54_A1"), group.by=NULL, cells.highlight = c("AATCTATGCCGGAGCC-1_6"), cols=NULL, crop = T, label = F, alpha=0.6, stroke=0.1) & NoLegend() & ggtitle("") & theme(plot.title = element_text(hjust=0.5))
plot_bulb_area.inf.center

plot_bulb_area.inf.centers <- SpatialDimPlot(bulb_area.inf, images=c("INF_H311_F_Day6_Bulb_GEX54_A1"), group.by=c("Spot_phenotype"), cols=NULL, crop = T, label = F, alpha=0.6, stroke=0.1) & NoLegend() & ggtitle("") & theme(plot.title = element_text(hjust=0.5))
plot_bulb_area.inf.centers

plot_bulb_area.inf.neighbors <- SpatialDimPlot(bulb_area.inf, images=c("INF_H311_F_Day6_Bulb_GEX54_A1"), group.by=c("Spot_class"), cols=NULL, crop = T, label = F, alpha=0.6, stroke=0.1) & NoLegend() & ggtitle("") & theme(plot.title = element_text(hjust=0.5))
plot_bulb_area.inf.neighbors

plot_bulb_area.inf.exp <- SpatialFeaturePlot(bulb_area.inf, images=c("INF_H311_F_Day6_Bulb_GEX54_A1"), features = c("mm39-Ccl5"), crop = T, alpha=0.6, stroke=0.1) & NoLegend() & ggtitle("") & theme(plot.title = element_text(hjust=0.5))
plot_bulb_area.inf.exp
