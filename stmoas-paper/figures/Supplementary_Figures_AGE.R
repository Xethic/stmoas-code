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
OUTPUT_PATH <- file.path("Figures", "Supplementary_Figures")
OUTPUT_PATH2 <- file.path("Supplementary_Tables")

# Load all integrated objects from the aging cohort
integrated_files <- list.files(path=file.path(PIPELINE_OUTPUTS$integrated, "filtered"), pattern = "*_cleaned_annotated_rev2.rds", full.names = T)
names(integrated_files) <- unlist(tstrsplit(basename(integrated_files), "_", keep=c(1)))
integrated_objects <- pblapply(integrated_files, readRDS, cl=2)

# Fix seed
set.seed(42)

# Load per-sample spaceranger QC stats
sample_qc_stats_spr <- fread(file.path(PIPELINE_OUTPUTS$reports, "aggregated_metrics_summary.csv"))

# Load custom per-sample and per-tissue QC stats
sample_qc_stats <- fread(file.path(PIPELINE_OUTPUTS$stats, "SampleThresholdStats.csv"))
tissue_qc_stats <- fread(file.path(PIPELINE_OUTPUTS$stats, "TissueThresholdStats.csv"))

# Get metadata of valid samples
sample_metadata <- rbindlist(lapply(integrated_objects, function(obj) { return(unique(obj[[c("Sample", "Age", "Group", "Tissue", "Mouse_id")]])) }))
sample_metadata$Age <- as.numeric(levels(sample_metadata$Age))[sample_metadata$Age]
sample_metadata$Mouse_id <- as.numeric(levels(sample_metadata$Mouse_id))[sample_metadata$Mouse_id]
setorder(sample_metadata, Tissue, Age, Mouse_id)

# Intersect QC stats with the final list of samples and store on disk
sample_qc_stats_spr.ft <- merge(sample_metadata, sample_qc_stats_spr, by=c("Sample"))
sample_qc_stats_spr.ft.ext <- merge(sample_qc_stats_spr.ft, sample_qc_stats, by=c("Sample"))
setorder(sample_qc_stats_spr.ft.ext, Mouse_id, Tissue)
save.xlsx(list("Spaceranger QC stats" = sample_qc_stats_spr.ft.ext), file.path(OUTPUT_PATH2, "AGE_Spaceranger_sample_QC_statistics.xlsx"), textcols=c(1,3:4), asTable=T)

# Define sample ordering and colors across plots
sample_colors <- setNames(palettes$Cell_types[1:uniqueN(sample_metadata$Mouse_id)][sample_metadata$Mouse_id], nm = sample_metadata$Sample)

# Define function to generate QC plits in a 2x2 grid
plot_stats <- function(seurat_obj, color_mapping, group_name) {
  p1 <- ggplot(seurat_obj@meta.data, aes(x = .data[[group_name]] %>% recode_age(), y = percent.mt,
                                         fill = fct_reorder(Sample, -percent.mt))) +
    geom_violin(draw_quantiles = c(0.25, 0.5, 0.75)) +
    theme_classic() +
    geom_hline(yintercept = quantile(seurat_obj@meta.data$percent.mt, .95), lty=2) +
    geom_hline(yintercept = quantile(seurat_obj@meta.data$percent.mt, .05), lty=2) +
    xlab(group_name) +
    ylab("% mito") +
    labs(fill="Sample") +
    scale_y_continuous(n.breaks = 8)
  
  p2 <- ggplot(seurat_obj@meta.data, aes(x = .data[[group_name]] %>% recode_age(), y = nCount_Spatial,
                                         fill = fct_reorder(Sample, -nCount_Spatial))) +
    geom_violin(draw_quantiles = c(0.25, 0.5, 0.75)) +
    theme_classic() +
    geom_hline(yintercept = quantile(seurat_obj@meta.data$nCount_Spatial, .95), lty=2) +
    geom_hline(yintercept = quantile(seurat_obj@meta.data$nCount_Spatial, .05), lty=2) +
    xlab(group_name) +
    ylab("Total UMIs") +
    labs(fill="Sample") +
    scale_y_continuous(n.breaks = 8) +
    theme(legend.position = "none")
  
  p3 <- ggplot(seurat_obj@meta.data, aes(x = .data[[group_name]] %>% recode_age(), y = nFeature_Spatial,
                                         fill = fct_reorder(Sample, -nFeature_Spatial))) +
    geom_violin(draw_quantiles = c(0.25, 0.5, 0.75)) +
    theme_classic() +
    geom_hline(yintercept = quantile(seurat_obj@meta.data$nFeature_Spatial, .95), lty=2) +
    geom_hline(yintercept = quantile(seurat_obj@meta.data$nFeature_Spatial, .05), lty=2) +
    xlab(group_name) +
    ylab("Number of features") +
    labs(fill="Sample") +
    scale_y_continuous(n.breaks = 8) +
    theme(legend.position = "none")
  
  p4 <- ggplot(seurat_obj@meta.data, aes(x = .data[[group_name]] %>% recode_age(), y = log10GenesPerUMI,
                                         fill = fct_reorder(Sample, -log10GenesPerUMI))) +
    geom_violin(draw_quantiles = c(0.25, 0.5, 0.75)) +
    theme_classic() +
    geom_hline(yintercept = quantile(seurat_obj@meta.data$log10GenesPerUMI, .95), lty=2) +
    geom_hline(yintercept = quantile(seurat_obj@meta.data$log10GenesPerUMI, .05), lty=2) +
    xlab(group_name) +
    ylab("Genes per UMI") +
    labs(fill="Sample") +
    scale_y_continuous(n.breaks = 8) +
    theme(legend.position = "none")
  
  # Make sure that the mapping of colors to cell types is fixes across subplots
  p1 <- p1 + scale_fill_manual(breaks=names(color_mapping), values = color_mapping, labels=gsub("_", " ", names(color_mapping)), drop = FALSE)
  p2 <- p2 + scale_fill_manual(breaks=names(color_mapping), values = color_mapping, labels=gsub("_", " ", names(color_mapping)), drop = FALSE)
  p3 <- p3 + scale_fill_manual(breaks=names(color_mapping), values = color_mapping, labels=gsub("_", " ", names(color_mapping)), drop = FALSE)
  p4 <- p4 + scale_fill_manual(breaks=names(color_mapping), values = color_mapping, labels=gsub("_", " ", names(color_mapping)), drop = FALSE)

  p_qc <- p1 + p2 + p3 + p4 + plot_layout(guides = "collect") &
    theme(plot.title = element_text(size=7))

  ggsave(paste("AGE", "QC", unique(seurat_obj$Tissue), "cleaned.pdf", sep="_"), plot = p_qc, device="pdf", path=OUTPUT_PATH, height = 5, width = 18, dpi=300)
  return(p_qc)
}

# Make QC plots per integrated object
qc_plots <- lapply(integrated_objects, plot_stats, color_mapping=sample_colors, group_name = "Age")
