# Plot diverse plots at a tissue level (e.g. Spatial clustering, mito counts,...)
#
# Load libraries
library(Seurat)
library(patchwork)
library(tidyverse)
library(fs)
library(grid)

source("scripts/helpers/config.R")
source("scripts/helpers/colors.R")
source("scripts/helpers/helpers.R")

# Load Snakemake arguments
# In- and output parameters from Snakemake
seurat_integrated <- snakemake@input[["seurat_integrated"]]
seurat_integrated <- read_rds(seurat_integrated)
# If not already calculated:
seurat_integrated$log10GenesPerUMI <- log10(seurat_integrated$nFeature_Spatial) / log10(seurat_integrated$nCount_Spatial)

plots_out <- snakemake@output[["plots_out"]]
dir_create(plots_out, recurse = TRUE)
tissue <- snakemake@wildcards[["tissue"]]

# Cleaned (thresholded)
seurat_integrated_cleaned <- readRDS(paste0(tools::file_path_sans_ext(snakemake@input[["seurat_integrated"]]), "_cleaned.rds"))
# If not already calculated:
seurat_integrated_cleaned$log10GenesPerUMI <- log10(seurat_integrated$nFeature_Spatial) / log10(seurat_integrated$nCount_Spatial)
DefaultAssay(seurat_integrated_cleaned) <- "Spatial"

# UMIs, Counts + mito counts of all samples aross a tissue
DefaultAssay(seurat_integrated) <- "Spatial"
group_name <- snakemake@params[["group_name"]]

# Plotting per integrated object
plot_stats <- function(seurat_obj, suffix = "") {
  p1 <- ggplot(seurat_obj@meta.data, aes(x = .data[[group_name]] %>% recode_age(), y = percent.mt,
    fill = fct_reorder(Sample, -percent.mt))) +
  #geom_boxplot(notch = TRUE, width = 0.1) +
  geom_violin(draw_quantiles = c(0.25, 0.5, 0.75)) +
  theme_classic() +
  geom_hline(yintercept = quantile(seurat_obj@meta.data$percent.mt, .95), lty=2) +
  geom_hline(yintercept = quantile(seurat_obj@meta.data$percent.mt, .05), lty=2) +
  #theme(axis.text.x=element_blank()) +
  xlab("Sample") +
  ylab("% mito") +
  labs(fill="Sample") +
  scale_y_continuous(n.breaks = 8)

  p2 <- ggplot(seurat_obj@meta.data, aes(x = .data[[group_name]] %>% recode_age(), y = nCount_Spatial,
      fill = fct_reorder(Sample, -nCount_Spatial))) +
    #geom_boxplot(notch = TRUE, width = 0.1) +
    geom_violin(draw_quantiles = c(0.25, 0.5, 0.75)) +
    theme_classic() +
    geom_hline(yintercept = quantile(seurat_obj@meta.data$nCount_Spatial, .95), lty=2) +
    geom_hline(yintercept = quantile(seurat_obj@meta.data$nCount_Spatial, .05), lty=2) +
    #theme(axis.text.x=element_blank()) +
    xlab("Sample") +
    ylab("Total UMIs") +
    labs(fill="Sample") +
    scale_y_continuous(n.breaks = 8) +
    theme(legend.position = "none")

  p3 <- ggplot(seurat_obj@meta.data, aes(x = .data[[group_name]] %>% recode_age(), y = nFeature_Spatial,
      fill = fct_reorder(Sample, -nFeature_Spatial))) +
    #geom_boxplot(notch = TRUE, width = 0.1) +
    geom_violin(draw_quantiles = c(0.25, 0.5, 0.75)) +
    theme_classic() +
    geom_hline(yintercept = quantile(seurat_obj@meta.data$nFeature_Spatial, .95), lty=2) +
    geom_hline(yintercept = quantile(seurat_obj@meta.data$nFeature_Spatial, .05), lty=2) +
    #theme(axis.text.x=element_blank()) +
    xlab("Sample") +
    ylab("Number of features") +
    labs(fill="Sample") +
    scale_y_continuous(n.breaks = 8) +
    theme(legend.position = "none")

  p4 <- ggplot(seurat_obj@meta.data, aes(x = .data[[group_name]] %>% recode_age(), y = log10GenesPerUMI,
      fill = fct_reorder(Sample, -log10GenesPerUMI))) +
    #geom_boxplot(notch = TRUE, width = 0.1) +
    geom_violin(draw_quantiles = c(0.25, 0.5, 0.75)) +
    theme_classic() +
    geom_hline(yintercept = quantile(seurat_obj@meta.data$log10GenesPerUMI, .95), lty=2) +
    geom_hline(yintercept = quantile(seurat_obj@meta.data$log10GenesPerUMI, .05), lty=2) +
    #theme(axis.text.x=element_blank()) +
    xlab("Sample") +
    ylab("Genes per UMI") +
    labs(fill="Sample") +
    scale_y_continuous(n.breaks = 8) +
    theme(legend.position = "none")

  num_samples <- seurat_obj$Sample %>% unique() %>% length()
  if (num_samples <= length(palettes$Cell_types)) {
    # Make sure that the mapping of colors to cell types is fixes across subplots
    color_mapping <- setNames(palettes$Cell_types[1:num_samples], nm = seurat_obj$Sample %>% unique())
    p1 <- p1 + scale_fill_manual(values = color_mapping, drop = FALSE)
    p2 <- p2 + scale_fill_manual(values = color_mapping, drop = FALSE)
    p3 <- p3 + scale_fill_manual(values = color_mapping, drop = FALSE)
    p4 <- p4 + scale_fill_manual(values = color_mapping, drop = FALSE)
  }

  p_qc <- p1 + p2 + p3 + p4 + plot_layout(guides = "collect") &
    theme(plot.title = element_text(size=7))

  ggsave(file.path(plots_out, paste0("QC_", tissue, suffix, ".pdf")), plot = p_qc, height = 5, width = 18)


  # Group per Cluster (stacked bar plot) and sample
  # TODO: Age != Ages (colors palettes)
  p_stacked <- ggplot(seurat_obj@meta.data, aes(fill=.data[[group_name]] %>% recode_age(), x=seurat_clusters)) +
    geom_bar(position="fill") +
    scale_fill_manual(values = kelly(), drop = FALSE) +
    xlab("Cluster") +
    ylab("Proportion") +
    labs(fill=group_name) +
    theme_minimal()

  ggsave(file.path(plots_out, paste0("Cluster_composition_", tissue, suffix, ".pdf")), plot = p_stacked, height = 5, width = 12)

  p_stacked2 <- ggplot(seurat_obj@meta.data, aes(fill=.data$seurat_clusters, x=fct_reorder(Sample, .data[[group_name]] %>% as.numeric()))) +
    geom_bar(position="stack") +
    xlab("Sample") +
    ylab("Proportion") +
    labs(fill="Cluster") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), axis.line=element_blank()) &
    guides(fill=guide_legend(ncol=2, byrow=TRUE))

  if (seurat_obj$seurat_clusters %>% unique() %>% length() <= length(palettes$Clusters)) {
    p_stacked2 <- p_stacked2 + scale_fill_manual(values = palettes$Clusters, drop = FALSE)
  }

  ggsave(file.path(plots_out, paste0("Sample_cluster_composition_", tissue, suffix, ".pdf")), plot = p_stacked2, height = 5, width = 12)

  # SpatialDimPlot (show the clustering in each sample individually, where row = Group, column = replicate/sample)
  p_spatial_prep <- Reduce("/", lapply(unique(seurat_obj@meta.data[,group_name]), function(group){
    group_samples <- seurat_obj@meta.data %>% filter(!!as.symbol(group_name) == !!group) %>% pull('orig.ident') %>% unique
    group_images <- ifelse(grepl("^[0-9]", group_samples), paste0("X", group_samples), group_samples)
    return((wrap_elements(panel = textGrob(group, rot=90)) | SpatialDimPlot(seurat_obj, label = FALSE, group.by="seurat_clusters", repel = TRUE, image.alpha = 0,
                                  label.box = TRUE, label.color = "white", images = group_images, crop = FALSE, stroke = NA) &
                                  theme(plot.margin = unit(c(0, 0.25, 0, 0.25), "in"))) + plot_layout(widths = c(0.05, 2)))
  }), right=F, accumulate=F)

  p_spatial <- p_spatial_prep +
    plot_layout(guides = "collect") &
    theme(legend.position = 'bottom', plot.title = element_text(size=9)) &
    guides(fill=guide_legend(nrow=length(unique(seurat_obj@meta.data[,group_name])), byrow=TRUE))

  if (seurat_obj$seurat_clusters %>% unique() %>% length() <= length(palettes$Cell_types)) {
    # Use those colors if there are not too many clusters
    p_spatial <- p_spatial &
      scale_fill_manual(values = palettes$Cell_types, drop = FALSE)
  }
  
  ggsave(file.path(plots_out, paste0("Sample_spatial_clusters_", tissue, suffix, ".pdf")), plot = p_spatial, height = 6, width = 15)

}

plot_stats(seurat_integrated, suffix = "")
plot_stats(seurat_integrated_cleaned, suffix = "_cleaned")
