library(Seurat)
library(patchwork)
library(dplyr)
library(purrr)
library(yaml)
library(ggplot2)
library(reticulate)
library(sctransform)

Sys.unsetenv("RETICULATE_PYTHON")
use_condaenv("seurat5", required=T)

source("scripts/helpers/colors.R")
source("scripts/helpers/config.R")
source("scripts/helpers/helpers.R")

set.seed(1)

# In- and output parameters from Snakemake
sample_path <- snakemake@input[["spatial_sample"]]

seurat_out <- snakemake@output[["preprocessed_seurat"]]
plots_out <- snakemake@output[["preprocessing_plots"]]

seurat_out_cleaned <- paste0(tools::file_path_sans_ext(seurat_out), "_cleaned.rds")

sample_name <- snakemake@params[["sample"]]
sample_metadata <- snakemake@params[["metadata"]]
project_name <- snakemake@params[["project_name"]]
tissue <- snakemake@params[["tissue"]] # Used for config
bin_size = snakemake@params["bin_size"] # Used for config
print(bin_size)

config <- snakemake@params[["config"]]
config <- read_yaml(snakemake@params[["config"]])

# filtering config containing all values specific to the bin_size
config_filtering <- get_filtering_paramters(config, tissue = tissue, bin_size_value = bin_size)
image_orientation <- snakemake@params[["image_orientation"]]
group_name <- snakemake@params[["group_name"]]



PATTERN = ifelse(is.null(config$prefix_mito), "^mt-", config$prefix_mito)

if (!file.exists(plots_out)) {
  dir.create(plots_out, recursive = TRUE)
}

sample_start <- readRDS(file = sample_path)

sample = CreateSeuratObject(sample_start@assays$Spatial@counts)
sample@reductions$spatial = sample_start@reductions$spatial

for (metadata in names(sample_metadata)) {
  # Seurat does not like metadata = NULL, which Snakemake provides if the column is NA
  if (is.null(sample_metadata[[metadata]])) { meta = NA }
  else { meta = sample_metadata[[metadata]] }
  sample <- AddMetaData(
    object = sample,
    metadata = meta,
    col.name = metadata
  )
}

# Get what the group is from the config
if (!("Group" %in% colnames(sample@meta.data))) {
  # Store the group for the main comparison in the Misc object + add Group column from the variable selected as group
  Misc(sample, slot = "Group") <- group_name
  if (!is.null(group_name)) {
    sample$Group <- sample[[group_name]]
    if (group_name == "Age") { sample$Group <- sample$Group }
  }
  else { sample$Group <- NA}
}

# QC
sample[["percent.mt"]] <- PercentageFeatureSet(sample, pattern = PATTERN)
sample$log10GenesPerUMI <- log10(sample$nFeature_RNA) / log10(sample$nCount_RNA)

# TRANSFORMATION

# There are issues with cells/spots without UMIs (this should not happen, but it
# does for bad samples). SCTransform throws an error: https://github.com/satijalab/sctransform/issues/146
sample <- subset(sample, nCount_RNA >= 5)

# now create an extra Seurat object that is more thoroughly cleaned to compare non-filtered with filtered results

# TODO: For now a very naive approach to remove extremely high mt reads (quantile = throw away a fixed number of spots)
non_outlier_ind <- which(sample$percent.mt < quantile(sample$percent.mt, 0.985))
sample <- sample[,names(non_outlier_ind)]

# Add columns of normal sample on what would be removed based on the thresholds (without removing them)
sample$nCount_RNA_maxThreshold <- sample$nCount_RNA <= if_else(!is.null(config_filtering$max_umi), as.numeric(config_filtering$max_umi), Inf)
sample$nCount_RNA_minThreshold <- sample$nCount_RNA >= if_else(!is.null(config_filtering$min_umi), as.numeric(config_filtering$min_umi), 1)
sample$nFeature_RNA_maxThreshold <- sample$nFeature_RNA <= if_else(!is.null(config_filtering$max_features), as.numeric(config_filtering$max_features), Inf)
sample$nFeature_RNA_minThreshold <- sample$nFeature_RNA >= if_else(!is.null(config_filtering$min_features), as.numeric(config_filtering$min_features), 1)
sample$log10GenesPerUMI_minThreshold <- sample$log10GenesPerUMI >= if_else(!is.null(config_filtering$min_complexity), as.numeric(config_filtering$min_complexity), 0.0)
sample$percent.mt_maxThreshold <- sample$percent.mt <= if_else(!is.null(config_filtering$max_percent_mt), as.numeric(config_filtering$max_percent_mt), 100)

print(sample)

# Use cleaned version for everything, beforhead named sample
sample <- subset(x = sample,
  subset= (nCount_RNA <= if_else(!is.null(config_filtering$max_umi), as.numeric(config_filtering$max_umi), Inf)) &
  (nCount_RNA >= if_else(!is.null(config_filtering$min_umi), as.numeric(config_filtering$min_umi), 1)) &
  (nFeature_RNA <= if_else(!is.null(config_filtering$max_features), as.numeric(config_filtering$max_features), Inf)) &
  (nFeature_RNA >= if_else(!is.null(config_filtering$min_features), as.numeric(config_filtering$min_features), 1)) &
  (log10GenesPerUMI >= if_else(!is.null(config_filtering$min_complexity), as.numeric(config_filtering$min_complexity), 0.0)) &
  (percent.mt <= if_else(!is.null(config_filtering$max_percent_mt), as.numeric(config_filtering$max_percent_mt), 100)))

print(sample)

# Default SCT, PCA, UMAP, Clustering workflow
run_preprocessing <- function(seurat_obj, suffix = "") {
  # Populate data slot in RNA assay and keep spatial information in the 'spatial' reduction

  # NormalizeData, FindVariableFeatures, ScaleData as alternative to SCTransform; TODO: use sctransform
  
  seurat_obj <- SCTransform(seurat_obj, assay = "RNA", verbose = FALSE,
            # currently default parameters
            ncells = 5000, vars.to.regress = c("percent.mt"),
            variable.features.n = 3000, return.only.var.genes = FALSE, conserve.memory=TRUE, vst.flavor="v2")
 
  #seurat_obj <- NormalizeData(seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)
  #seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 4000)
  #seurat_obj <- ScaleData(seurat_obj, features = rownames(seurat_obj))

  #seurat_obj <- RunPCA(seurat_obj, assay = "SCT", verbose = FALSE)
  seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(object = seurat_obj, assay = "SCT"), verbose=FALSE)
  seurat_obj <- FindNeighbors(seurat_obj, reduction = "pca", dims = 1:30, assay = "SCT")

  # Override parameters if provided in config (currently don't check validity, just pass them to Seurat as provided)
  #cluster_params <- modifyList(list(object = seurat_obj, verbose = FALSE, algorithm = 1, method = "igraph"), config$leiden)
  #seurat_obj <- do.call(FindClusters, cluster_params)
  seurat_obj <- FindClusters(seurat_obj, resolution = 1, assay = "SCT", algorithm = 4, method = "igraph")

  seurat_obj <- RunUMAP(object = seurat_obj, reduction = "pca", dims = 1:30)
  #seurat_obj <- ClearSeuratCommands(seurat_obj)
  #gc()
  print("Preprocessing finished, start plotting")
  # PLOTS
  # QC (on Spatial assay, not normalized, HVG, log, scaled)
  plot_qc <- VlnPlot(seurat_obj,
      features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
      ncol = 3, assay = "SCT") + plot_annotation(title = sample_name,
          theme = theme(plot.title = element_text(hjust = 0.5))) &
      theme(axis.title.x = element_blank(), axis.text.x = element_blank())

  if (length(seurat_obj$seurat_clusters %>% unique()) <= length(palettes$Cell_types)) {
    plot_qc <- plot_qc & scale_fill_manual(values = palettes$Cell_types, drop = FALSE)
  }

  plot_qc
  ggsave(file.path(plots_out, paste0(sample_name, "_QC_Violin", suffix, ".png")), height = 7, width = 12)

  # Plot set of marker genes of interest, defined in the config file
  # decrease min alpha: more transparency
  #SpatialFeaturePlot(sample, features = marker_genes,
  #  pt.size.factor = 1.6, alpha = c(0.5, 1))

  # UMAP + Spatial plot for the clustering

  p_umap <- DimPlot(seurat_obj, reduction = "umap", label = TRUE)
  p_spatial <- DimPlot(seurat_obj, reduction="spatial", label = TRUE, label.size = 2) +
      NoLegend()

  plots_data <- p_umap + p_spatial + plot_layout(guides = "collect") +
    plot_annotation(title = sample_name,
      theme = theme(plot.title = element_text(hjust = 0.5)))
  if (length(seurat_obj$seurat_clusters %>% unique()) <= length(palettes$Cell_types)) {
    plots_data <- plots_data &
      scale_color_manual(values = palettes$Cell_types, drop = FALSE) &
      scale_fill_manual(values = palettes$Cell_types, drop = FALSE)
  }

  plots_data
  ggsave(file.path(plots_out, paste0(sample_name, "_Clustering", suffix, ".png")), height = 7, width = 12)

  # QC plots (UMIs, Counts, Mito)
  p_qc_spatial <- FeaturePlot(seurat_obj,
    features = c("nCount_RNA", "nFeature_RNA", "percent.mt"),
    reduction = "spatial")
  ggsave(file.path(plots_out, paste0(sample_name, "_QC_Spatial", suffix, ".png")), height = 7, width = 16)
  print("Plotting finished.")
  return(seurat_obj)
}

sample <- run_preprocessing(sample, suffix = "")

saveRDS(sample, file = seurat_out)
print("Preprocessed object saved. DONE.")


# ## Filter cells by gene numbers
# seurat = subset(seurat, subset = nFeature_RNA >= 100)

# ## Normal Seurat analysis
# seurat <- NormalizeData(seurat, normalization.method = "LogNormalize", scale.factor = 10000)
# seurat <- FindVariableFeatures(seurat, selection.method = "vst", nfeatures = 4000)
# seurat <- ScaleData(seurat, features = rownames(seurat))
# seurat <- RunPCA(seurat, features = VariableFeatures(object = seurat))
# seurat <- FindNeighbors(seurat, dims = 1:20)
# seurat <- FindClusters(seurat, resolution = 2)
# seurat <- RunUMAP(seurat, dims = 1:20)

# print(seurat)
# #DotPlot(seurat, features=c("Snap25", "Slc17a7", "Slc17a6", "Tcf7l1", "Lamp5", "Cux2", "Rorb", "Pcp4", "Fezf2", "Dlg2", "Celf2", "Erc2", "Fgf14", "Cadps", "Nrg3","Ntng1", "Kcnip4", "Gad1", "Gad2", "Gabra1", "Sst", "Vip", "Avp", "Pvalb", "Npy", "Pmch", "Penk", "Th", "Hcrt","Slc1a2", "Slc1a3", "Sox10","Mobp", "Mbp", "Plp1", "Ttr", "Cd68"), group.by="seurat_clusters", scale.max = 60)+ RotatedAxis()
# umap_clusters <- DimPlot(seurat, reduction = "umap", label = TRUE, pt.size = 0.5) + NoLegend()

# # Save Plots
# ggsave(filename=file.path(plots_out, "UMAP_clustering.png"), plot=umap_clusters)

# # Save preprocessed Seurat object
# SaveSeuratRds(
#   seurat,
#   file = seurat_out
# )
# ## Snap25: pan-neuron marker
# ## Slc17a7 and Slc17a6: Ex neuron
# ## Gad1 and Gad2: In neuron
# ## Slc1a2 and Slc1a3: Astrocyte
# ## Mobp, Mbp, Plp1: Oligodendrocyte
# ## Ttr: choroid plexus epithelium