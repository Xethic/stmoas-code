# Load libraries
library(Seurat)
library(harmony)
library(patchwork)
library(tidyverse)
library(fs)
library(yaml)
library(future)

source("scripts/helpers/config.R")
source("scripts/helpers/helpers.R")
source("scripts/helpers/seurat_helpers.R")
source("scripts/helpers/colors.R")

# Load Snakemake arguments
# In- and output parameters from Snakemake
if(!is.null(Sys.getenv("CONDA_PREFIX")) && !is.na(Sys.getenv("CONDA_PREFIX")) && Sys.getenv("CONDA_PREFIX") != "") {
  library(reticulate)
  use_condaenv(Sys.getenv("CONDA_PREFIX"))
}
sample_list <- snakemake@input[["spatial_samples"]]
tissue <- snakemake@wildcards[["tissue"]]

config <- snakemake@params[["config"]]
config <- read_yaml(snakemake@params[["config"]])
config <- get_parameters(config, tissue = tissue)
group_name <- snakemake@params[["group_name"]]

seurat_out <- snakemake@output[["integrated_seurat"]]
plots_out <- snakemake@output[["integrated_plots"]]
dir_create(plots_out, recurse = TRUE)


# Cleaned samples
sample_list_cleaned <- paste0(tools::file_path_sans_ext(snakemake@input[["spatial_samples"]]), "_cleaned.rds")
seurat_out_cleaned <- paste0(tools::file_path_sans_ext(snakemake@output[["integrated_seurat"]]), "_cleaned.rds")

# Define harmony-based integration
run_harmony_integration <- function(seurat_objs, out_seurat, out_plots, feature = "orig.ident", suffix = "Tissue") {
    # Do SCT on each sample individually (technical differences), merge (rescale + PCA, then Harmony)
    # Discussion: https://github.com/immunogenomics/harmony/issues/41
    seurat_features <- SelectIntegrationFeatures(object.list = seurat_objs, nfeatures = 5000)
    merged_seurat <- merge(seurat_objs[[1]], y = seurat_objs[2:length(seurat_objs)], merge.data = T,
        project = paste0("Merged", suffix))
        merged_seurat$Sample <- as.factor(merged_seurat$Sample)
    VariableFeatures(merged_seurat) <- seurat_features

    # Remove spots without UMI, as log_umi will otherwise have (unsupported NAs/Infs)
    DefaultAssay(merged_seurat) <- "SCT"
    merged_seurat <- merged_seurat %>%
        # Should already be done on individual samples, but repeat it just in case
        subset(nCount_Spatial>0) %>%
        # Perform scaling + PCA
        SCTransform(assay = "Spatial", ncells = 3000, vars.to.regress = c("Sample", "percent.mt")) %>%
        RunPCA(assay = "SCT", npcs = 50)

    # Run Harmony integration
    # Integrate the Seurat objects using Harmony
    # Make sure "feature" is a factor
    merged_seurat$Tissue <- as.factor(merged_seurat$Tissue)
    if (group_name == "Age") {
        merged_seurat$Age_fct <- as.factor(recode_age(merged_seurat$Age))
        group_name <- "Age_fct"
    }
    else if (group_name == "Group") { merged_seurat$Group <- as.factor(merged_seurat$Group) }
    lat_vars <- c("Sample", group_name)
    if ("Sex" %in% colnames(merged_seurat@meta.data) && levels(merged_seurat$Sex) %>% length() > 1) {
        lat_vars <- c(lat_vars, "Sex")
    }
    if ((merged_seurat$Tissue %>% levels() %>% length()) > 1) { lat_vars <- c(lat_vars, "Tissue")  }
    harmony_integrated <- RunHarmony(
        merged_seurat,
        group.by.vars = lat_vars, # group.by.vars specifies the metadata variable used to group the data # TODO: is orig.ident okay?
        assay.use = "SCT",
        dims.use = 1:50
    )
    harmony_integrated <- FindNeighbors(object = harmony_integrated, reduction = "harmony")
    # Perform UMAP for visualization
    umap_params <- modifyList(list(object = harmony_integrated, reduction = "harmony", dims = 1:50, assay = "SCT", reduction.key = "umap_"), config$umap)
    harmony_integrated <- RunUMAP(harmony_integrated, reduction = "harmony", dims = 1:50, assay = "SCT", reduction.key = "umap_")
    cluster_params <- modifyList(list(object = harmony_integrated, resolution = 0.8, algorithm = 4, method = "igraph"), config$leiden)
    harmony_integrated <- do.call(FindClusters, cluster_params)

    # Extract coordinates + labels, plot faceted
    coord_df <- Embeddings(harmony_integrated, reduction = "umap") %>% as_tibble() %>%
        dplyr::mutate(Sample = harmony_integrated@meta.data[[feature]], seurat_clusters = harmony_integrated$seurat_clusters) %>%
        dplyr::rename(UMAP_1 = umap_1, UMAP_2 = umap_2)

    p1 <- coord_df %>%
        ggplot(aes(x = UMAP_1, y = UMAP_2, color = Sample)) +
        xlab("UMAP 1") +
        ylab("UMAP 2") +
        geom_point(size = 0.2) +
        theme_classic()
    if (length(coord_df$Sample %>% unique()) <= length(palettes$Cell_types)) {
        p1 <- p1 & scale_color_manual(values = palettes$Cell_types, drop = FALSE)
    }
    if (length(coord_df$Sample %>% unique()) > 15) {
        p1 <- p1 & theme(legend.position = "none")
    }

    ggsave(file.path(out_plots, paste0("UMAP_integrated_", suffix, ".png")), plot = p1,
            width = 8, height = 7)

    p2 <- coord_df %>%
        ggplot(aes(x = UMAP_1, y = UMAP_2, color = seurat_clusters)) +
        geom_point(size = 0.2) +
        xlab("UMAP 1") +
        ylab("UMAP 2") +
        theme_classic()
    if (length(coord_df$seurat_clusters %>% unique()) <= length(palettes$Cell_types)) {
        p2 <- p2 & scale_color_manual(values = palettes$Cell_types, drop = FALSE)
    }

    ggsave(file.path(out_plots, paste0("UMAP_integrated_cluster_", suffix, ".png")), plot = p2,
            width = 8, height = 7)
    
    # Save Seurat object
    write_rds(harmony_integrated, file.path(out_seurat))
}

# Define scTransform-based integration
run_scTransform_integration <- function(seurat_objs, out_seurat, out_plots, suffix = "Tissue") {

  # Run steps of official scTransform integration workflow
  tissue.features <- SelectIntegrationFeatures(object.list = seurat_objs, nfeatures = 3000, verbose=T)
  tissue.samples <- PrepSCTIntegration(object.list = seurat_objs, anchor.features = tissue.features, verbose = T)
  tissue.anchors <- FindIntegrationAnchors(object.list = tissue.samples, normalization.method = "SCT", anchor.features = tissue.features, dims = 1:30, verbose=T)
  integrated.seurat <- IntegrateData(anchorset = tissue.anchors, normalization.method = "SCT", dims = 1:30, verbose=T)
  integrated.seurat$Sample <- as.factor(integrated.seurat$Sample)

  # Run downstream analysis
  # TODO: Implement the support of dynamic parameter adjustment via snakemake config.yaml
  integrated.seurat <- RunPCA(integrated.seurat, npcs=50, verbose = FALSE)
  integrated.seurat <- RunUMAP(integrated.seurat, reduction = "pca", dims = 1:30)
  integrated.seurat <- FindNeighbors(integrated.seurat, reduction = "pca", dims = 1:30)
  integrated.seurat <- FindClusters(integrated.seurat, resolution = 0.2)

  # Store UMAP plots
  p1 <- DimPlot(integrated.seurat, group.by = "Sample", split.by = "Sample", cols = "Set3", ncol=3, pt.size = 0.2) +
    xlab("UMAP 1") +
    ylab("UMAP 2") +
    theme_classic()
  if (length(unique(integrated.seurat$Sample)) <= length(palettes$Cell_types)) {
    p1 <- p1 & scale_color_manual(values = palettes$Cell_types, drop = FALSE)
  }
  if (length(unique(integrated.seurat$Sample)) > 15) {
    p1 <- p1 & theme(legend.position = "none")
  }

  ggsave(file.path(out_plots, paste0("UMAP_integrated_", suffix, ".png")), plot = p1, width = 8, height = 7)

  p2 <- DimPlot(integrated.seurat, group.by = "seurat_clusters", ncol=1, pt.size = 0.2) +
    xlab("UMAP 1") +
    ylab("UMAP 2") +
    theme_classic() +
    theme(aspect.ratio=1)
  if (length(unique(integrated.seurat$Sample)) <= length(palettes$Cell_types)) {
    p2 <- p2 & scale_color_manual(values = palettes$Cell_types, drop = FALSE)
  }

  ggsave(file.path(out_plots, paste0("UMAP_integrated_cluster_", suffix, ".png")), plot = p2, width = 8, height = 7)

  # Save Seurat object
  saveRDS(integrated.seurat, file.path(out_seurat))
}

if(length(sample_list) == 1) {
    # Don't do integration, as there is only one sample. Output the original sample
    file_copy(sample_list[1], seurat_out)
    quit(save="no")
}

sample_list <- lapply(sample_list, function(path) {
    sample_name <- tools::file_path_sans_ext(basename(path))
    # Load the Spatial assay from the preprocessed object (raw, after some QC)
    seurat <- read_rds(path)
    seurat$orig.ident <- sample_name
    DefaultAssay(seurat) <- "SCT"
    return(seurat)
})

if(tissue == "All") {
    run_harmony_integration(sample_list, out_seurat = seurat_out, out_plots = plots_out, feature = "Sample", suffix = tissue)
} else {
    run_scTransform_integration(sample_list, out_seurat = seurat_out, out_plots = plots_out, suffix = tissue)
}

rm(sample_list)

sample_list_cleaned <- sapply(sample_list_cleaned, function(path) {
    # Load the Spatial assay from the preprocessed object (raw, after some QC)
    seurat <- read_rds(path)
    return(seurat)
})

if(tissue == "All") {
    run_harmony_integration(sample_list_cleaned, out_seurat = seurat_out_cleaned, out_plots = plots_out, feature = "Sample", suffix = paste0(tissue, "_cleaned"))
} else {
    run_scTransform_integration(sample_list_cleaned, out_seurat = seurat_out_cleaned, out_plots = plots_out, suffix = paste0(tissue, "_cleaned"))
}
