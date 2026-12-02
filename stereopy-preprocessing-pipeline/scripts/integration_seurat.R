# Load libraries
# r = getOption("repos")
# r["CRAN"] = "http://cran.us.r-project.org"
# options(repos = r)
# if (!require("BiocManager", quietly = TRUE))
#     install.packages("BiocManager")

# BiocManager::install("glmGamPoi")

library(Seurat)
library(harmony)
library(patchwork)
library(tidyverse)
library(fs)
library(yaml)
library(future)
library(reticulate)
Sys.unsetenv("RETICULATE_PYTHON")
use_condaenv("seurat5", required=T)

source("scripts/helpers/config.R")
source("scripts/helpers/helpers.R")
source("scripts/helpers/colors.R")

print(packageVersion("Seurat"))
# Load Snakemake arguments
# In- and output parameters from Snakemake

sample_list <- snakemake@input[["spatial_samples"]]

config <- snakemake@params[["config"]]
config <- read_yaml(snakemake@params[["config"]])

bin_size = snakemake@params["bin_size"]


group_name <- snakemake@params[["group_name"]]

seurat_out <- snakemake@output[["integrated_seurat"]]
plots_out <- snakemake@output[["integrated_plots"]]

dir_create(plots_out, recurse = TRUE)

clustering_res = get_resolution(config, snakemake@wildcards["tissue"], bin_size_value = bin_size)


# Define harmony-based integration
run_harmony_integration <- function(seurat_objs, out_seurat, out_plots, bregma_name, feature = "orig.ident", suffix = "Tissue") {
    # Do SCT on each sample individually (technical differences), merge (rescale + PCA, then Harmony)
    # Discussion: https://github.com/immunogenomics/harmony/issues/41
    seurat_features <- SelectIntegrationFeatures(object.list = seurat_objs, nfeatures = 5000)
    merged_seurat <- merge(seurat_objs[[1]], y = seurat_objs[2:length(seurat_objs)], merge.data = T,
        project = paste0("Merged"), merge.dr = c("spatial"))

    DefaultAssay(merged_seurat) <- "SCT"
    merged_seurat$Sample <- factor(merged_seurat$Sample, levels = unique(merged_seurat$Sample))
    VariableFeatures(merged_seurat) <- seurat_features

    merged_seurat <- subset(merged_seurat, nCount_RNA>0)  
    # Don't need SCTransform on merged sample; is already performed on each sample seperately (https://github.com/immunogenomics/harmony/issues/41)
    #merged_seurat <- SCTransform(merged_seurat, assay = "RNA", vars.to.regress = c("percent.mt"))
    merged_seurat = RunPCA(merged_seurat, assay = "SCT", features = seurat_features, npcs = 50)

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

    harmony_integrated <- RunHarmony(
        merged_seurat,
        group.by.vars = lat_vars, # group.by.vars specifies the metadata variable used to group the data # TODO: is orig.ident okay?
        assay.use = "SCT",
        dims.use = 1:50
    )
    # Join layers in the RNA assay, otherwise we run into problems in FindMarkers, TODO: maybe PrepSCTFindMarkers is the better option
    harmony_integrated <- JoinLayers(harmony_integrated, assay="RNA")

    harmony_integrated <- FindNeighbors(object = harmony_integrated, reduction = "harmony")
    # Perform UMAP for visualization
    harmony_integrated <- RunUMAP(harmony_integrated, reduction = "harmony", dims = 1:50, assay = "SCT", reduction.key = "umap_")
    #TODO: should be dependent on tissue/bregma
    harmony_integrated <- FindClusters(harmony_integrated, resolution = clustering_res, algorithm = 4, method = "igraph")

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
   
    ggsave(file.path(out_plots, "UMAP_integrated.png"), plot = p1,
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
    ggsave(file.path(out_plots, "UMAP_integrated_cluster.png"), plot = p2,
            width = 8, height = 7)

    p3 <- DimPlot(harmony_integrated, reduction = "spatial", split.by = "Sample", pt.size=2)
    ggsave(file.path(out_plots, "Spatial_integrated_cluster.png"), plot = p3,
            width = 8, height = 7)
    
    # Save Seurat object

    saveRDS(harmony_integrated, file = out_seurat)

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

#samples_per_bregma <- split_by_bregma(sample_list)

run_harmony_integration(sample_list, out_seurat = seurat_out, out_plots = plots_out, feature = "Sample", suffix = bregma)

#lapply(names(samples_per_bregma), function(bregma) {
#    run_harmony_integration(samples_per_bregma[[bregma]], out_seurat = seurat_out, out_plots = plots_out, feature = "Sample", suffix = bregma)
#})

#run_harmony_integration(sample_list, out_seurat = seurat_out, out_plots = plots_out, feature = "Sample", suffix = tissue)

# rm(sample_list)

# sample_list_cleaned <- sapply(sample_list_cleaned, function(path) {
#     # Load the Spatial assay from the preprocessed object (raw, after some QC)
#     seurat <- read_rds(path)
#     return(seurat)
# })


# run_harmony_integration(sample_list_cleaned, out_seurat = seurat_out_cleaned, out_plots = plots_out, feature = "Sample", suffix = paste0(tissue, "_cleaned"))


