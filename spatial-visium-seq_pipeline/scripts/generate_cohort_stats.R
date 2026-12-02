# Stats about the number of samples after filtering etc.
#
# Number of Samples per Tissue and Group (e.g. Age, Condition)
# Number of Spots before and after filtering per Sample

# Load libraries
library(Seurat)
library(patchwork)
library(tidyverse)
library(fs)
library(yaml)

source("scripts/helpers/config.R")
source("scripts/helpers/colors.R")

# Load Snakemake arguments
# In- and output parameters from Snakemake
seurat_integrated <- snakemake@input[["integrated"]]
# TODO: Not used yet, vector of lists
#sample_sheet <- snakemake@params[["sample_sheet"]]
group_name <- snakemake@params[["group_name"]]

stats_out <- snakemake@output[["stats_out"]]
dir_create(stats_out, recurse = TRUE)


seurat_integrated <- read_rds(seurat_integrated)

# Stats on a per sample and a per tissue level.
sample_stats <- seurat_integrated@meta.data %>% group_by(Sample) %>%
  summarise(Spots_before = n(),
            Spots_after = sum(nCount_Spatial_minThreshold & nCount_Spatial_maxThreshold & nFeature_Spatial_minThreshold &
                                nFeature_Spatial_maxThreshold & log10GenesPerUMI_minThreshold & percent.mt_maxThreshold),
            Spots_removed = Spots_before - Spots_after,
            filter_nCount_Spatial_minThreshold = Spots_before - sum(nCount_Spatial_minThreshold),
            filter_nCount_Spatial_maxThreshold = Spots_before - sum(nCount_Spatial_maxThreshold),
            filter_nFeature_Spatial_minThreshold = Spots_before - sum(nFeature_Spatial_minThreshold),
            filter_nFeature_Spatial_maxThreshold = Spots_before - sum(nFeature_Spatial_maxThreshold),
            filter_log10GenesPerUMI_minThreshold = Spots_before - sum(log10GenesPerUMI_minThreshold),
            filter_mt_maxThreshold = Spots_before - sum(percent.mt_maxThreshold))
write_csv(sample_stats, file = file.path(stats_out, "SampleThresholdStats.csv"))

tissue_stats <- seurat_integrated@meta.data %>% group_by(Tissue, .data[[group_name]]) %>%
  summarise(Samples = Sample %>% unique() %>% length(),
            Spots_before = n(),
            Spots_after = sum(nCount_Spatial_minThreshold & nCount_Spatial_maxThreshold & nFeature_Spatial_minThreshold &
                                nFeature_Spatial_maxThreshold & log10GenesPerUMI_minThreshold & percent.mt_maxThreshold),
            Spots_removed = Spots_before - Spots_after,
            filter_nCount_Spatial_minThreshold = Spots_before - sum(nCount_Spatial_minThreshold),
            filter_nCount_Spatial_maxThreshold = Spots_before - sum(nCount_Spatial_maxThreshold),
            filter_nFeature_Spatial_minThreshold = Spots_before - sum(nFeature_Spatial_minThreshold),
            filter_nFeature_Spatial_maxThreshold = Spots_before - sum(nFeature_Spatial_maxThreshold),
            filter_log10GenesPerUMI_minThreshold = Spots_before - sum(log10GenesPerUMI_minThreshold),
            filter_mt_maxThreshold = Spots_before - sum(percent.mt_maxThreshold))
write_csv(tissue_stats, file = file.path(stats_out, "TissueThresholdStats.csv"))

# Generate UMAP of the whole cohort (complete and split by Group like Age/Condition)
#
coord_df <- Embeddings(seurat_integrated, reduction = "umap") %>% as_tibble() %>%
        dplyr::mutate(Sample = seurat_integrated$Sample, seurat_clusters = seurat_integrated$seurat_clusters,
          Tissue = seurat_integrated$Tissue, Group = seurat_integrated@meta.data[[group_name]] %>% as.factor()) %>%
        dplyr::rename(UMAP_1 = umap_1, UMAP_2 = umap_2)

p_tissue <- coord_df %>%
    ggplot(aes(x = UMAP_1, y = UMAP_2, color = Tissue)) +
    xlab("UMAP 1") +
    ylab("UMAP 2") +
    geom_point(size = 0.2) +
    theme_classic() +
    scale_color_manual(values = palettes$Tissues, drop = FALSE) +
    guides(color = guide_legend(override.aes = list(size = 5))) +
    theme(aspect.ratio=1)

ggsave(file.path(stats_out, "UMAP_Cohort_Tissue.pdf"), plot = p_tissue, width = 8, height = 5)

p_groups <- coord_df %>%
    ggplot(aes(x = UMAP_1, y = UMAP_2, color = Group)) +
    xlab("UMAP 1") +
    ylab("UMAP 2") +
    geom_point(size = 0.2) +
    theme_classic() +
    scale_color_manual(values = palettes$Cell_types, drop = FALSE) +
    guides(color = guide_legend(override.aes = list(size = 5))) +
    theme(aspect.ratio=1)

ggsave(file.path(stats_out, "UMAP_Cohort_Groups.pdf"), plot = p_groups, width = 8, height = 5)

for (level in seurat_integrated@meta.data[[group_name]] %>% as.factor() %>% levels()) {
  coord_df_filtered <- coord_df %>% filter(Group == level)
  p_subset <- coord_df_filtered %>%
    ggplot(aes(x = UMAP_1, y = UMAP_2, color = Tissue)) +
    xlab("UMAP 1") +
    ylab("UMAP 2") +
    geom_point(size = 0.2) +
    theme_classic() +
    scale_color_manual(values = palettes$Tissues, drop = FALSE) +
    guides(color = guide_legend(override.aes = list(size = 5))) +
    theme(aspect.ratio=1)

    ggsave(file.path(stats_out, paste0("UMAP_Cohort_", group_name, "_", level, ".pdf")),
      plot = p_subset, width = 8, height = 5)
}
