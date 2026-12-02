
#
#
library(Seurat)
library(tidyverse)
library(patchwork)
library(dplyr)
library(purrr)
library(yaml)

source("scripts/helpers/config.R")
source("scripts/helpers/seurat_helpers.R")
source("scripts/helpers/colors.R")
source("scripts/helpers/helpers.R")

set.seed(1)

# TODO: For now, ignore config file and use default parameters (prototype)
# TODO: Check that the number of genes is not shrunk (had the issue before)

if (exists("snakemake")) {
  if(!is.null(Sys.getenv("CONDA_PREFIX")) && !is.na(Sys.getenv("CONDA_PREFIX")) && Sys.getenv("CONDA_PREFIX") != "") {
    library(reticulate)
    use_condaenv(Sys.getenv("CONDA_PREFIX"))
  }
  # In- and output parameters from Snakemake
  matrix_dir <- dirname(snakemake@input[["spatial_sample"]])
  matrix_h5 <- basename(snakemake@input[["spatial_sample"]])

  seurat_out <- snakemake@output[["preprocessed_seurat"]]
  plots_out <- snakemake@output[["preprocessing_plots"]]
  seurat_out_cleaned <- paste0(tools::file_path_sans_ext(seurat_out), "_cleaned.rds")


  sample_name <- snakemake@params[["sample"]]
  sample_metadata <- snakemake@params[["metadata"]]
  project_name <- snakemake@params[["project_name"]]
  tissue <- snakemake@params[["tissue"]] # Used for config

  config <- snakemake@params[["config"]]
  config <- read_yaml(snakemake@params[["config"]])
  config <- get_parameters(config, tissue = tissue, sample = sample_name)
  image_orientation <- snakemake@params[["image_orientation"]]
  group_name <- snakemake@params[["group_name"]]
} else {
  print("Run as commandline script")
  # Quick & dirty reuse of the script outside of the Snakemake pipeline
  args <- commandArgs(trailingOnly = TRUE)
  matrix_dir <- dirname(args[1])
  matrix_h5 <- basename(args[1])

  seurat_out <- args[2]
  plots_out <- args[3]

  config <- NULL
  sample_name <- args[4]
  tissue <- args[5] # Used for config
  project_name <- "Spatial project"
  sample_metadata <- list(`Sample` = sample_name,
    `Tissue` = tissue)
  image_orientation <- list(rotation = 0, flip = "No")
  group_name <- NULL
}

PATTERN = ifelse(is.null(config$prefix_mito), "^mt-", config$prefix_mito)

if (!file.exists(plots_out)) {
  dir.create(plots_out, recursive = TRUE)
}

# Data loading
# Does Read10X_Image automatically and saves it as image
# with slice as a name

# Move tissue_positions_list.csv if newer tissue_positions.csv exists because
# of a Seurat bug
if (file.exists(file.path(matrix_dir, "spatial", "tissue_positions.csv"))) {
  file.remove(file.path(matrix_dir, "spatial", "tissue_positions_list.csv", showWarnings = FALSE))
}

sample <- Load10X_Spatial(
  matrix_dir,
  filename = matrix_h5,
  assay = "Spatial",
  slice = sample_name,
  filter.matrix = TRUE,
  to.upper = FALSE
)

# Remove Spots with issues (e.g. folds, freeze,...) from manually created annotations
if (file.exists(file.path(config$spot_annotation_dir, paste0(sample_name, ".csv")))) {
  # Format: Barcode, Issues, if entry != NA remove it
  spot_path <- file.path(config$spot_annotation_dir, paste0(sample_name, ".csv"))
  spots <- read_csv(spot_path) %>% filter(!is.na(Issues)) %>% pull(Barcode)
  sample <- subset(x = sample, cells = setdiff(colnames(sample), spots))
}

# Rotate the image in the Seurat object (if required)
slide <- ifelse(grepl("^[0-9]", sample_name), paste0("X", sample_name), sample_name)
if (!is.null(image_orientation$rotation)) {
  sample <- rotateSeuratImage(sample, slide = slide, rotation = image_orientation$rotation)
}
if (!is.null(image_orientation$flip)) {
  sample <- rotateSeuratImage(sample, slide = slide, rotation = image_orientation$flip)
}

Project(sample) <- project_name
sample$orig.ident <- sample_metadata$Sample
sample$orig.ident <- sample$orig.ident %>% as_factor()
# Duplicate Sample to Sample and orig.ident (so that orig.ident can be overwritten without issues if needed)
#sample_metadata <- sample_metadata[names(sample_metadata) != "Sample"]
# Add metadata columns for the values provided in the metadata.csv file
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
    if (group_name == "Age") { sample$Group <- recode_age(sample$Group) }
  }
  else { sample$Group <- NA}
}

# TODO: Add ENSEMBL IDs with ensembldb and EnsDb.Mmusculus.v79

# QC
sample[["percent.mt"]] <- PercentageFeatureSet(sample, pattern = PATTERN)
sample$log10GenesPerUMI <- log10(sample$nFeature_Spatial) / log10(sample$nCount_Spatial)

# TRANSFORMATION

# There are issues with cells/spots without UMIs (this should not happen, but it
# does for bad samples). SCTransform throws an error: https://github.com/satijalab/sctransform/issues/146
sample <- subset(sample, nCount_Spatial >= 5)

# now create an extra Seurat object that is more thoroughly cleaned to compare non-filtered with filtered results
sample_cleaned <- sample

# TODO: For now a very naive approach to remove extremely high mt reads (quantile = throw away a fixed number of spots)
non_outlier_ind <- which(sample$percent.mt < quantile(sample$percent.mt, 0.985))
sample <- sample[,names(non_outlier_ind)]

# Add columns of normal sample on what would be removed based on the thresholds (without removing them)
sample$nCount_Spatial_maxThreshold <- sample$nCount_Spatial <= if_else(!is.null(config$filtering$max_umi), as.numeric(config$filtering$max_umi), Inf)
sample$nCount_Spatial_minThreshold <- sample$nCount_Spatial >= if_else(!is.null(config$filtering$min_umi), as.numeric(config$filtering$min_umi), 1)
sample$nFeature_Spatial_maxThreshold <- sample$nFeature_Spatial <= if_else(!is.null(config$filtering$max_features), as.numeric(config$filtering$max_features), Inf)
sample$nFeature_Spatial_minThreshold <- sample$nFeature_Spatial >= if_else(!is.null(config$filtering$min_features), as.numeric(config$filtering$min_features), 1)
sample$log10GenesPerUMI_minThreshold <- sample$log10GenesPerUMI >= if_else(!is.null(config$filtering$min_complexity), as.numeric(config$filtering$min_complexity), 0.0)
sample$percent.mt_maxThreshold <- sample$percent.mt <= if_else(!is.null(config$filtering$max_percent_mt), as.numeric(config$filtering$max_percent_mt), 100)

sample_cleaned <- subset(x = sample,
  subset= (nCount_Spatial <= if_else(!is.null(config$filtering$max_umi), as.numeric(config$filtering$max_umi), Inf)) &
  (nCount_Spatial >= if_else(!is.null(config$filtering$min_umi), as.numeric(config$filtering$min_umi), 1)) &
  (nFeature_Spatial <= if_else(!is.null(config$filtering$max_features), as.numeric(config$filtering$max_features), Inf)) &
  (nFeature_Spatial >= if_else(!is.null(config$filtering$min_features), as.numeric(config$filtering$min_features), 1)) &
  (log10GenesPerUMI >= if_else(!is.null(config$filtering$min_complexity), as.numeric(config$filtering$min_complexity), 0.0)) &
  (percent.mt <= if_else(!is.null(config$filtering$max_percent_mt), as.numeric(config$filtering$max_percent_mt), 100)))

# Default SCT, PCA, UMAP, Clustering workflow
run_preprocessing <- function(seurat_obj, suffix = "") {
  # Populate data slot in Spatial assay
  seurat_obj <- NormalizeData(seurat_obj)
  seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000)

  # SCT as alternative to NormalizeData, FindVariableFeatures, ScaleData
  seurat_obj <- SCTransform(seurat_obj, assay = "Spatial", verbose = FALSE,
            # currently default parameters
            ncells = 5000, vars.to.regress = c("percent.mt"),
            variable.features.n = 3000, return.only.var.genes = FALSE)

  seurat_obj <- RunPCA(seurat_obj, assay = "SCT", verbose = FALSE)
  seurat_obj <- FindNeighbors(seurat_obj, reduction = "pca", dims = 1:30)
  # TODO: Set algorithm = 4 (Leiden), does not find algorithm, although
  # installed in conda (leidenalg, r-leidenalg)
  # Override parameters if provided in config (currently don't check validity, just pass them to Seurat as provided)
  cluster_params <- modifyList(list(object = seurat_obj, verbose = FALSE, algorithm = 4, method = "igraph"), config$leiden)
  seurat_obj <- do.call(FindClusters, cluster_params)
  umap_params <- modifyList(list(object = seurat_obj, reduction = "pca", dims = 1:30), config$umap)
  seurat_obj <- do.call(RunUMAP, umap_params)
  seurat_obj <- ClearSeuratCommands(seurat_obj)
  gc()

  # PLOTS
  # QC (on Spatial assay, not normalized, HVG, log, scaled)
  plot_qc <- VlnPlot(seurat_obj,
      features = c("nFeature_Spatial", "nCount_Spatial", "percent.mt"),
      ncol = 3, assay = "Spatial") + plot_annotation(title = sample_name,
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
  p_spatial <- SpatialDimPlot(seurat_obj, label = TRUE, label.size = 2, crop = FALSE) +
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
  p_qc_spatial <- SpatialFeaturePlot(seurat_obj,
    features = c("nCount_Spatial", "nFeature_Spatial", "percent.mt"),
    image.alpha = 0, crop = FALSE)
  ggsave(file.path(plots_out, paste0(sample_name, "_QC_Spatial", suffix, ".png")), height = 7, width = 16)

  return(seurat_obj)
}

sample <- run_preprocessing(sample, suffix = "")
# Exporting Seurat as RDS file
saveRDS(sample, file = seurat_out)

# If there are not enough cells after filtering, should throw it away, for now use the original file
if (ncol(sample_cleaned) > 50) {
  sample_cleaned <- run_preprocessing(sample_cleaned, suffix = "_cleaned")
} else {
  sample_cleaned <- sample
}
# Exporting Seurat as RDS file
saveRDS(sample_cleaned, file = seurat_out_cleaned)
