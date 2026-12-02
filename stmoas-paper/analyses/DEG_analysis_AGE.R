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
library(ggVennDiagram)
library(viridis)
library(ggdendro)
#library(cowplot)

OUTPUT_PATH <- file.path(DATA_PATH, "differential_expression")

# Fix seed
set.seed(42)

# Load all integrated objects from the aging cohort
integrated_files <- list.files(path=file.path(PIPELINE_OUTPUTS$integrated, "filtered"), pattern = "*_cleaned_annotated_rev2.rds", full.names = T)
names(integrated_files) <- unlist(tstrsplit(basename(integrated_files), "_", keep=c(1)))
integrated_objects <- pblapply(integrated_files, readRDS, cl=2)

###### Analyze and plot aging DEG results
comb.cldegs.age.list.red <- readRDS(file.path(DATA_PATH, "differential_expression/Aging_spatial_transcriptomics_organs_integrated_samples_cleaned_rev_2_seurat_MAST_LV_Sample_Age_112_vs_17_DEGs_by_cluster_annotation.rds"))

# Summarize the number of aging DEGs for peripheral organs
comb.cldegs.age.list.peripheral <- rbindlist(comb.cldegs.age.list.red[6:10], use.names = T, fill = F, idcol = "Tissue")
comb.cldegs.age.list.peripheral$direction <- ifelse(comb.cldegs.age.list.peripheral$avg_log2FC > 0, "Up", "Down")
deg_summary.peripheral <- as.data.frame(table(comb.cldegs.age.list.peripheral$Tissue, comb.cldegs.age.list.peripheral$direction))
setnames(deg_summary.peripheral, c("Tissue", "Direction", "DEG_count"))
deg_summary.peripheral$Direction <- factor(deg_summary.peripheral$Direction, levels=c("Up", "Down"))

deg_summary.peripheral.plot <- ggplot(deg_summary.peripheral, aes(Tissue, DEG_count, fill=Direction, label=DEG_count)) +
  geom_col() +
  geom_text(position = "stack") +
  scale_fill_manual(values=c("#ef8a62", "#67a9cf")) +
  labs(x="", y="Number of DEGs", fill="Age dysregulation\n(Old vs. Young)") +
  theme_classic() +
  theme(axis.text.x = element_text(angle=45, hjust=1))

ggsave("AGE_number_of_DEGs_peripheral_organs.pdf", deg_summary.peripheral.plot, device = "pdf", path = OUTPUT_PATH, width = 4, height=3, dpi = 300)

# Summarize the number of aging DEGs for peripheral organs by uniqueness across the clusters
deg_summary.peripheral.nclusters <- as.data.frame(table(comb.cldegs.age.list.peripheral$Tissue, comb.cldegs.age.list.peripheral$direction, comb.cldegs.age.list.peripheral$gene))
deg_summary.peripheral.nclusters.uniq <- as.data.frame(table(deg_summary.peripheral.nclusters[deg_summary.peripheral.nclusters$Freq == 1,]$Var1,
                                               deg_summary.peripheral.nclusters[deg_summary.peripheral.nclusters$Freq == 1,]$Var2))
deg_summary.peripheral.nclusters.uniq$Type <- "Cluster unique"
deg_summary.peripheral.nclusters.shared <- as.data.frame(table(deg_summary.peripheral.nclusters[deg_summary.peripheral.nclusters$Freq > 1,]$Var1,
                                               deg_summary.peripheral.nclusters[deg_summary.peripheral.nclusters$Freq > 1,]$Var2))
deg_summary.peripheral.nclusters.shared$Type <- "Cluster shared"
deg_summary.peripheral.nclusters.comb <- rbind(deg_summary.peripheral.nclusters.uniq, deg_summary.peripheral.nclusters.shared)

setnames(deg_summary.peripheral.nclusters.comb, c("Tissue", "Direction", "DEG_count", "Type"))
deg_summary.peripheral.nclusters.comb$Direction <- factor(deg_summary.peripheral.nclusters.comb$Direction, levels=c("Up", "Down"))
deg_summary.peripheral.nclusters.comb$Type <- factor(deg_summary.peripheral.nclusters.comb$Type, levels=c("Cluster unique", "Cluster shared"))

deg_summary.peripheral.nclusters.plot <- ggplot(deg_summary.peripheral.nclusters.comb, aes(Tissue, DEG_count, fill=Direction, label=DEG_count)) +
  geom_col() +
  geom_text(position = "stack") +
  facet_wrap(~Type) +
  scale_fill_manual(values=c("#ef8a62", "#67a9cf")) +
  labs(x="", y="Number of DEGs", fill="Age dysregulation\n(Old vs. Young)") +
  theme_classic() +
  theme(axis.text.x = element_text(angle=45, hjust=1))

# Summarize the number of aging DEGs for brains
comb.cldegs.age.list.brains <- rbindlist(comb.cldegs.age.list.red[1:5], use.names = T, fill = F, idcol = "Tissue")
comb.cldegs.age.list.brains$direction <- ifelse(comb.cldegs.age.list.brains$avg_log2FC > 0, "Up", "Down")
deg_summary.brains <- as.data.frame(table(comb.cldegs.age.list.brains$Tissue, comb.cldegs.age.list.brains$direction))
setnames(deg_summary.brains, c("Tissue", "Direction", "DEG_count"))
deg_summary.brains$Direction <- factor(deg_summary.brains$Direction, levels=c("Up", "Down"))

deg_summary.brains.plot <- ggplot(deg_summary.brains, aes(Tissue, DEG_count, fill=Direction, label=DEG_count)) +
  geom_col() +
  geom_text(position = "stack") +
  scale_fill_manual(values=c("#ef8a62", "#67a9cf")) +
  labs(x="", y="Number of DEGs", fill="Age dysregulation\n(Old vs. Young)") +
  theme_classic() +
  theme(axis.text.x = element_text(angle=45, hjust=1))

ggsave("AGE_number_of_DEGs_brains.pdf", deg_summary.brains.plot, device = "pdf", path = OUTPUT_PATH, width = 4, height=3, dpi = 300)

# Make Upset plot for DEGs from peripheral organs
comb.cldegs.age.list.peripheral.uniq <- unique(comb.cldegs.age.list.peripheral[,c("Tissue", "gene", "direction")])
comb.cldegs.age.list.peripheral.uniq$dummy <- 1
comb_mat.peripheral <- make_comb_mat(dcast(comb.cldegs.age.list.peripheral.uniq, gene ~ Tissue + direction, fill=0, value.var="dummy", sep=" "))
comb_mat.peripheral.ft <- comb_mat.peripheral[comb_size(comb_mat.peripheral) >= 10]
comb_mat.peripheral.ft <- comb_mat.peripheral.ft[order(comb_size(comb_mat.peripheral.ft), decreasing=T)]

pdf(file.path(OUTPUT_PATH, "AGE_upset_plot_DEGs_peripheral_organs.pdf"), width = 5, height = 4)
UpSet(comb_mat.peripheral.ft,
      comb_order = order(comb_size(comb_mat.peripheral.ft), decreasing=T),
      comb_col = c(palettes$Ages$Kidney$Old, palettes$Ages$Spleen$Old, palettes$Ages$Lung$Old, palettes$Ages$Liver$Old, palettes$Ages$Kidney$Old, palettes$Ages$Lung$Old, "black", "black", palettes$Ages$Heart$Old, palettes$Ages$Liver$Old, palettes$Ages$Spleen$Old, "black", "black", "black", "black"),
      top_annotation = upset_top_annotation(comb_mat.peripheral.ft, add_numbers = TRUE, show_annotation_name = F),
      right_annotation = upset_right_annotation(comb_mat.peripheral.ft, add_numbers = TRUE, show_annotation_name = F, gp = gpar(col=NA, fill = ifelse(grepl("Up", set_name(comb_mat.peripheral.ft)), "#ef8a62", "#67a9cf"))))
dev.off()

# Make Upset plot for DEGs from brains
comb.cldegs.age.list.brains.uniq <- unique(comb.cldegs.age.list.brains[,c("Tissue", "gene", "direction")])
comb.cldegs.age.list.brains.uniq$dummy <- 1
comb_mat.brains <- make_comb_mat(dcast(comb.cldegs.age.list.brains.uniq, gene ~ Tissue + direction, fill=0, value.var="dummy", sep=" "))
comb_mat.brains.ft <- comb_mat.brains[comb_size(comb_mat.brains) >= 0]
comb_mat.brains.ft <- comb_mat.brains.ft[order(comb_size(comb_mat.brains.ft), decreasing=T)]

pdf(file.path(OUTPUT_PATH, "AGE_upset_plot_DEGs_brains.pdf"), width = 5, height = 4)
UpSet(comb_mat.brains.ft,
      comb_order = order(comb_size(comb_mat.brains.ft), decreasing=T),
      top_annotation = upset_top_annotation(comb_mat.brains.ft, add_numbers = TRUE, show_annotation_name = F),
      right_annotation = upset_right_annotation(comb_mat.brains.ft, add_numbers = TRUE, show_annotation_name = F, gp = gpar(col=NA, fill = ifelse(grepl("Up", set_name(comb_mat.brains.ft)), "#ef8a62", "#67a9cf"))))
dev.off()

# Make barplot for each top cluster of DEGs from the peripheral organs
deg_summary.peripheral.cluster <- as.data.frame(table(comb.cldegs.age.list.peripheral$Tissue, comb.cldegs.age.list.peripheral$direction, comb.cldegs.age.list.peripheral$cluster))
setnames(deg_summary.peripheral.cluster, c("Tissue", "Direction", "Cluster", "DEG_count"))
deg_summary.peripheral.cluster$Direction <- factor(deg_summary.peripheral.cluster$Direction, levels=c("Up", "Down"))
deg_summary.peripheral.cluster.ft <- deg_summary.peripheral.cluster[deg_summary.peripheral.cluster$DEG_count > 0,]
deg_summary.peripheral.cluster.ft$Cluster <- factor(deg_summary.peripheral.cluster.ft$Cluster, levels=unique(deg_summary.peripheral.cluster.ft$Cluster[order(deg_summary.peripheral.cluster.ft$DEG_count, decreasing = T)]))

deg_summary.peripheral.cluster.plot <- ggplot(deg_summary.peripheral.cluster.ft, aes(Cluster, DEG_count, fill=Direction, color=Tissue, label=DEG_count, group=Tissue)) +
  geom_col() +
  scale_color_manual(values=c(unlist(palettes$Tissues))) +
  scale_fill_manual(values=c("#ef8a62", "#67a9cf")) +
  #geom_text(position = "stack", color="black") +
  labs(x="", y="Number of DEGs", fill="Age dysregulation\n(Old vs. Young)") +
  theme_classic() +
  guides(color=guide_legend(override.aes=list(fill=NA), order = 1)) +
  theme(axis.text.x = element_text(angle=45, hjust=1), plot.margin = margin(0.5,0.5,0.5,1.5,"cm")) # margin: top, right, bottom and left

ggsave("AGE_number_of_DEGs_peripheral_organ_clusters.pdf", deg_summary.peripheral.cluster.plot, device = "pdf", path = OUTPUT_PATH, width = 10, height=7, dpi = 300)

# Make barplot for each top cluster of DEGs from the brains
deg_summary.brains.cluster <- as.data.frame(table(comb.cldegs.age.list.brains$Tissue, comb.cldegs.age.list.brains$direction, comb.cldegs.age.list.brains$cluster))
setnames(deg_summary.brains.cluster, c("Tissue", "Direction", "Cluster", "DEG_count"))
deg_summary.brains.cluster$Direction <- factor(deg_summary.brains.cluster$Direction, levels=c("Up", "Down"))
deg_summary.brains.cluster.ft <- deg_summary.brains.cluster[deg_summary.brains.cluster$DEG_count > 0,]
deg_summary.brains.cluster.ft$Cluster <- factor(deg_summary.brains.cluster.ft$Cluster, levels=unique(deg_summary.brains.cluster.ft$Cluster[order(deg_summary.brains.cluster.ft$DEG_count, decreasing = T)]))

deg_summary.brains.cluster.plot <- ggplot(deg_summary.brains.cluster.ft, aes(Cluster, DEG_count, fill=Direction, color=Tissue, label=DEG_count, group=Tissue)) +
  geom_col() +
  scale_color_manual(values=c(unlist(palettes$Tissues))) +
  scale_fill_manual(values=c("#ef8a62", "#67a9cf")) +
  #geom_text(position = "stack", color="black") +
  labs(x="", y="Number of DEGs", fill="Age dysregulation\n(Old vs. Young)") +
  theme_classic() +
  guides(color=guide_legend(override.aes=list(fill=NA), order = 1)) +
  theme(axis.text.x = element_text(angle=45, hjust=1), plot.margin = margin(0.5,0.5,0.5,1.5,"cm")) # margin: top, right, bottom and left

ggsave("AGE_number_of_DEGs_brain_clusters.pdf", deg_summary.brains.cluster.plot, device = "pdf", path = OUTPUT_PATH, width = 10, height=7, dpi = 300)

# Make volcano plots for each organ
colormaps <- list(palettes$Brain_clusters, palettes$Brain_clusters, palettes$Brain_clusters, palettes$Brain_clusters, palettes$Brain_clusters, palettes$Clusters, palettes$Clusters, palettes$Clusters, palettes$Clusters, palettes$Clusters)
names(colormaps) <- names(comb.cldegs.age.list.red)

volcano_plots <- imap(comb.cldegs.age.list.red, function(deg.list, tissue) {
  deg.list$nLog10_p_val_adj <- -log10(deg.list$p_val_adj)
  deg.list$capped_nLog10_p_val_adj <- sapply(deg.list$nLog10_p_val_adj, min, 100)

  p_volcano <- ggplot(deg.list, aes(x=avg_log2FC, y=capped_nLog10_p_val_adj, fill=cluster)) +
    geom_point(shape=21, color="black") +
    #geom_text_repel() +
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
  ggsave(sprintf("AGE_volcano_plot_Age_112_vs_17_%s.pdf", tissue), vplot, device = "pdf", path = OUTPUT_PATH, width = 8, height=4, dpi = 300)
})

#
# Plot individual genes of interest
col_layouts <- c(rep(4, 6), 3, 4, 4, 5)
names(col_layouts) <- c("Brain1", "Brain2", "Brain3", "Brain4", "Brain5", "Heart", "Kidney", "Liver", "Lung", "Spleen")
DefaultAssay(integrated_objects$Brain1) <- "Spatial"
DefaultAssay(integrated_objects$Brain2) <- "Spatial"
DefaultAssay(integrated_objects$Brain5) <- "Spatial"
DefaultAssay(integrated_objects$Heart) <- "Spatial"
DefaultAssay(integrated_objects$Kidney) <- "Spatial"
DefaultAssay(integrated_objects$Liver) <- "Spatial"
DefaultAssay(integrated_objects$Lung) <- "Spatial"
DefaultAssay(integrated_objects$Spleen) <- "Spatial"


VlnPlot(integrated_objects$Brain1, features = c(""), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Brain2, features = c("Serpina3n"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Brain2, features = c("Sgk1"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Brain2, features = c("Ifi27l2a"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Brain3, features = c("C4b"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Brain4, features = c("C4b"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Brain5, features = c("C4b"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")

# Heart
VlnPlot(integrated_objects$Heart, features = c("Myh6"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Heart, features = c("Myh6"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age", idents=c(""))
VlnPlot(integrated_objects$Heart, features = c("Myh6"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Sample")
VlnPlot(integrated_objects$Heart, features = c("Myh7"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Heart, features = c("Myh7"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age", idents=c("Ventricular cardiomyocytes"))
VlnPlot(integrated_objects$Heart, features = c("Myh7"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Sample")
VlnPlot(integrated_objects$Heart, features = c("Myl4"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Heart, features = c("Myl4"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age", idents=c(""))
VlnPlot(integrated_objects$Heart, features = c("Myl4"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Sample")
VlnPlot(integrated_objects$Heart, features = c("Myl7"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Heart, features = c("Myl7"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age", idents=c(""))
VlnPlot(integrated_objects$Heart, features = c("Myl7"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Sample")

VlnPlot(integrated_objects$Heart, features = c("C3"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Heart, features = c("C3"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age", idents=c("Myocardium"))
VlnPlot(integrated_objects$Heart, features = c("C4b"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Heart, features = c("C4b"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age", idents=c("Atria"))
VlnPlot(integrated_objects$Heart, features = c("C4b"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Sample")
VlnPlot(integrated_objects$Heart, features = c("Ifi27l2a"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")

# Kidney
VlnPlot(integrated_objects$Kidney, features = c("Errfi1"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Kidney, features = c("Errfi1"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age", idents=c(""))
VlnPlot(integrated_objects$Kidney, features = c("Akr1c14"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Sample")
VlnPlot(integrated_objects$Kidney, features = c("Dnase1"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Kidney, features = c("Dnase1"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age", idents=c(""))
VlnPlot(integrated_objects$Kidney, features = c("Dnase1"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Sample")
VlnPlot(integrated_objects$Kidney, features = c("Slc22a7"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Kidney, features = c("Slc22a7"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age", idents=c(""))
VlnPlot(integrated_objects$Kidney, features = c("Slc22a7"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Sample")
VlnPlot(integrated_objects$Kidney, features = c("Cyp2d12"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Kidney, features = c("Cyp2d12"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age", idents=c(""))
VlnPlot(integrated_objects$Kidney, features = c("Cyp2d12"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Sample")

VlnPlot(integrated_objects$Kidney, features = c("Cd74"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Kidney, features = c("Igkc"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Kidney, features = c("Slc22a7"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Kidney, features = c("Prlr"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Kidney, features = c("Ifi27l2a"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")

kidney_age_svg_vln_plot <- VlnPlot(integrated_objects$Kidney, cols=palettes$Ages$Kidney, features = c("Prlr"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age", idents=c("Inner stripe of outer medulla", "Outer stripe of outer medulla"), add.noise=F) + scale_x_discrete(labels=function(x){str_wrap(x,width=20)}) + ggtitle("Prolactin receptor (Prlr)") + labs(x="", y="Normalized expression (Kidney)", fill="Age") + theme(axis.text.x=element_text(angle=0, hjust=0.5))
kidney_age_svg_vln_plot

kidney_age_svg_spatial_plot <- plot_SpatialFeaturePlot_clean(integrated_objects$Kidney, features = c("Prlr"), slot = "data", ncol = 1, crop = F, images=levels(integrated_objects$Kidney$Sample)[c(1,5,8)], title=sprintf("Normalized\nexpression"), keep.scale="feature", plot_titles=tstrsplit(levels(integrated_objects$Kidney$Sample)[c(1,5,8)], "_", keep=c(1, 3))) & theme(plot.tag.position = "top", plot.tag.location="margin")
kidney_age_svg_spatial_plot

kidney_age_svg_plot <- wrap_plots(kidney_age_svg_vln_plot, kidney_age_svg_spatial_plot, widths=c(2,1))
ggsave("AGE_kidney_DEG_SVG_expression_example_violin_spatial_combined.pdf", kidney_age_svg_plot, device="pdf", path = OUTPUT_PATH, width = 8, height=6, dpi = 300)

# Liver
VlnPlot(integrated_objects$Liver, features = c("Mup7"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Liver, features = c("Mup7"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age", idents=c(""))
VlnPlot(integrated_objects$Liver, features = c("Mup7"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Sample")
VlnPlot(integrated_objects$Liver, features = c("Slc22a26"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Liver, features = c("Slco1a1"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age", idents=c(""))
VlnPlot(integrated_objects$Liver, features = c("Slco1a1"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Sample")
VlnPlot(integrated_objects$Liver, features = c("Cyp2d9"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Liver, features = c("Cyp2d9"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age", idents=c(""))
VlnPlot(integrated_objects$Liver, features = c("Cyp2d9"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Sample")

VlnPlot(integrated_objects$Liver, features = c("Serpina1e"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Liver, features = c("Cebpb"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Liver, features = c("C1qa"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Liver, features = c("Cd74"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Liver, features = c("Prlr"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Liver, features = c("Ifi27l2a"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")

# Lung
VlnPlot(integrated_objects$Lung, features = c("Sftpd"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Lung, features = c("Sftpd"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age", idents=c(""))
VlnPlot(integrated_objects$Lung, features = c("Sftpd"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Sample")
VlnPlot(integrated_objects$Lung, features = c("Retnlg"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Lung, features = c("Retnlg"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age", idents=c(""))
VlnPlot(integrated_objects$Lung, features = c("Retnlg"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Sample")
VlnPlot(integrated_objects$Lung, features = c("Clec4d"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Lung, features = c("Clec4d"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age", idents=c(""))
VlnPlot(integrated_objects$Lung, features = c("Clec4d"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Sample")

VlnPlot(integrated_objects$Lung, features = c("Igha"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Sample")
VlnPlot(integrated_objects$Lung, features = c("Serpinh1"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Lung, features = c("Cd74"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Lung, features = c("Ifi27l2a"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")

# Spleen
VlnPlot(integrated_objects$Spleen, features = c("Igkc"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Spleen, features = c("Igkc"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age", idents=c(""))
VlnPlot(integrated_objects$Spleen, features = c("Igkc"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Sample")
VlnPlot(integrated_objects$Spleen, features = c("Ccl5"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Spleen, features = c("Ccl5"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age", idents=c(""))
VlnPlot(integrated_objects$Spleen, features = c("Ccl5"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Sample")
VlnPlot(integrated_objects$Spleen, features = c("Slc25a37"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Spleen, features = c("Slc25a37"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age", idents=c(""))
VlnPlot(integrated_objects$Spleen, features = c("Slc25a37"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Sample")
VlnPlot(integrated_objects$Spleen, features = c("Atf4"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Spleen, features = c("Atf4"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age", idents=c(""))
VlnPlot(integrated_objects$Spleen, features = c("Atf4"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Sample")
VlnPlot(integrated_objects$Spleen, features = c("Stk11"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Spleen, features = c("Stk11"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age", idents=c(""))
VlnPlot(integrated_objects$Spleen, features = c("Stk11"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Sample")
VlnPlot(integrated_objects$Spleen, features = c("Tfrc"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Spleen, features = c("Tfrc"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age", idents=c(""))
VlnPlot(integrated_objects$Spleen, features = c("Tfrc"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Sample")
VlnPlot(integrated_objects$Spleen, features = c("Tmcc2"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Spleen, features = c("Ighg3"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Spleen, features = c("Ighg3"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Sample")
VlnPlot(integrated_objects$Spleen, features = c("Smap2"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Spleen, features = c("Smap2"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Sample")

VlnPlot(integrated_objects$Spleen, features = c("Slpi"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Spleen, features = c("Ifi27l2a"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")

## Plot pseudobulk expression for DEGs
integrated_objects.bulk <- imap(integrated_objects, function(obj, name) {
  obj.bulk <- AggregateExpression(obj, group.by = c("Age", "Sample"), return.seurat = TRUE)
  levels(obj.bulk) <- c("17", "73", "112")
  obj.bulk$Tissue <- name
  return(obj.bulk)
})

# Merge Seurat objects
merged_obj <- merge(x = integrated_objects.bulk[[6]], y = integrated_objects.bulk[7:10], add.cell.ids=names(integrated_objects.bulk)[6:10], merge.data=T)
levels(merged_obj) <- c("17", "73", "112")
merged_obj <- ScaleData(merged_obj)
merged_obj$Tissue_Age <- factor(paste(merged_obj$Tissue, unname(merged_obj@active.ident), sep=" "), levels=apply(expand.grid(levels(merged_obj), sort(unique(merged_obj$Tissue))), 1, function(x) {paste(rev(x), collapse=" ")}))

# Select features to plot
tissue_age_genes <- c("Myh7", "Cyp2d12", "Mup7", "Bpifa1", "Acap1")

# Make heatmap
pb_marker_plot <- DoHeatmap(object = merged_obj, features = tissue_age_genes, group.by = "Tissue_Age", group.colors=unname(unlist(palettes$Ages[8:12]))) + scale_fill_gradientn("Scaled pseudobulk\nexpression", colors = rev(brewer.pal(9, "RdBu")), na.value = "white") & guides(colour = "none") & theme(axis.text = element_text(size = 12))
pb_marker_plot

ggsave("AGE_tissue_DEGs_heatmap_scaled_pseudobulk_expression.png", pb_marker_plot, device="png", path = OUTPUT_PATH, width = 10, height=6, dpi = 300)

# Make Venn diagram for brain DEGs
brain_degs <- list(Brain1 = comb.cldegs.age.list.red$Brain1$gene,
                   Brain2 = comb.cldegs.age.list.red$Brain2$gene,
                   Brain3 = comb.cldegs.age.list.red$Brain3$gene,
                   Brain4 = comb.cldegs.age.list.red$Brain4$gene,
                   Brain5 = comb.cldegs.age.list.red$Brain5$gene)

brain_degs_venn_plot <- ggVennDiagram(brain_degs, label_alpha = 0, label_size=3) +
  scale_fill_gradientn("Number of\nDEGs", colors = viridis::viridis(9, begin=0.2, end=0.9, direction=-1))

ggsave("AGE_brain_DEGs_venn_diagram.pdf", brain_degs_venn_plot, device="pdf", path = OUTPUT_PATH, width = 6, height=5, dpi = 300)

# Plot pseudobulk expression for the brain shared DEGs
shared_brain_degs <- reduce(brain_degs, intersect)
brains.bulk <- imap(integrated_objects[1:5], function(obj, name) {
  obj.bulk <- AggregateExpression(obj, group.by = c("cluster_annotation", "Age"), return.seurat = TRUE)
  obj.bulk$Tissue <- name
  return(obj.bulk)
})
brains.bulk$Brain1$cluster_annotation <- unlist(tstrsplit(brains.bulk$Brain1$orig.ident, "_", keep=c(1)))
brains.bulk$Brain1$Cluster_Age <- factor(colnames(brains.bulk$Brain1))

shared_brain_degs_exp <- GetAssayData(brains.bulk$Brain1, assay = "Spatial", slot="scale.data")[shared_brain_degs,]
shared_brain_degs.gene_cluster <- hclust(dist(shared_brain_degs_exp, method="euclidean"))

shared_brain_degs_dendro_plot <- ggdendrogram(shared_brain_degs.gene_cluster, segments=T, labels=T, leaf_labels=F, rotate = T, theme_dendro=T, size = 2) +
  coord_flip() +
  scale_x_reverse() +
  scale_y_reverse() +
  theme_dendro() +
  theme(plot.margin = unit(c(7,0,0.75,0), "cm")) # top, right, bottom, left

shared_brain_degs_heatmap <- DoHeatmap(brains.bulk$Brain1, features=shared_brain_degs[shared_brain_degs.gene_cluster$order], group.by=c("cluster_annotation"), group.colors = unlist(palettes$Brain_clusters), assay="Spatial", slot="scale.data") + scale_fill_gradientn("Scaled pseudobulk\nexpression", colors = rev(brewer.pal(9, "RdBu")), na.value = "white") & guides(colour = "none") & theme(axis.text = element_text(size = 12))

shared_brain_degs_comb_plot <- plot_grid(shared_brain_degs_dendro_plot, shared_brain_degs_heatmap, align="h", axis="r", rel_widths=c(1, 5))
shared_brain_degs_comb_plot

ggsave("AGE_brain_shared_DEGs_brain1_heatmap_scaled_pseudobulk_expression.png", shared_brain_degs_comb_plot, device="png", path = OUTPUT_PATH, width = 14, height=10, dpi = 300)
