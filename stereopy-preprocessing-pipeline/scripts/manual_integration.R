devtools::install_github("immunogenomics/harmony@1cb12d5f53083434857cdc7dccad4c35d0d93e6d",
                         # Speed up installation
                         dependencies = c("Depends", "Imports"),
                         build_manual = FALSE,
                         build_vignettes = FALSE,
                         upgrade_dependencies = FALSE
)

library(reticulate)
Sys.unsetenv("RETICULATE_PYTHON")
use_condaenv("seurat5", required=T)

library(Seurat)
library(harmony)
library(patchwork)
library(tidyverse)
library(fs)
library(yaml)
library(future)


recode_bregmas <- function(bregmas) {
  return(forcats::fct_recode(forcats::as_factor(bregmas), "1" = "-1.7", "2" = "-2.06", "3" = "-2.7", "4" = "-3.52", "5" = "-4.72"))
}

split_by_bregma <- function(seurat_list) {
  # Recode bregmas in each Seurat object's metadata
  seurat_list <- lapply(seurat_list, function(x) {
    x$Bregma <- recode_bregmas(x$Bregma)
    return(x)
  })
  
  # Extract all unique recoded bregma values
  bregma_values <- unlist(lapply(seurat_list, function(x) unique(x$Bregma)))
  unique_bregma <- unique(bregma_values)
  
  # Initialize a list to store split Seurat objects
  split_list <- list()
  
  # Loop through each unique bregma value and split the Seurat objects
  for (bregma in unique_bregma) {
    split_list[[as.character(bregma)]] <- lapply(seurat_list, function(x) {
      if (any(x$Bregma == bregma)) {
        return(x)
      }
    })
    
    # Remove NULL entries
    split_list[[as.character(bregma)]] <- split_list[[as.character(bregma)]][!sapply(split_list[[as.character(bregma)]], is.null)]
  }
  
  return(split_list)
}
gg <- DimPlot(sample1, reduction="spatial")
gg2 <- DimPlot(sample2, reduction="spatial")
gg2
sample4$Bregma
(any(sample1$Bregma == "-1.70"))
sample1 <- readRDS("/local/stomics_preprocessing_pipeline/results/preprocessed/rds/bin200/SS200000838BL_C2.rds")
sample2 <- readRDS("/local/stomics_preprocessing_pipeline/results/preprocessed/rds/bin200/SS200000838BL_C3.rds")
sample3 <- readRDS("/local/stomics_preprocessing_pipeline/results/preprocessed/rds/bin200/SS200000953BR_B5.rds")
sample4 <- readRDS("/local/stomics_preprocessing_pipeline/results/preprocessed/rds/bin200/SS200000953BR_B6.rds")

# test sctranform

sample1
sample = CreateSeuratObject(sample1@assays$Spatial@counts)
sample@reductions$spatial = sample1@reductions$spatial

PATTERN = "^mt-"
sample[["percent.mt"]] <- PercentageFeatureSet(sample, pattern = PATTERN)
sample


SCTransform(sample, assay = "RNA", verbose = FALSE,
            # currently default parameters
            ncells = 5000, vars.to.regress = c("percent.mt"),
            variable.features.n = 3000, return.only.var.genes = FALSE)




seurat_objs <- c(sample1, sample2, sample3, sample4)

split_seurat_list <- split_by_bregma(seurat_objs)

seurat_objs

seurat_features <- SelectIntegrationFeatures(object.list = seurat_objs, nfeatures = 5000)

merged_seurat <- merge(seurat_objs[[1]], y = seurat_objs[2:length(seurat_objs)], merge.data = T,
                       project = paste0("Merged"), merge.dr = c("spatial"))

DefaultAssay(merged_seurat) <- "SCT"
VariableFeatures(merged_seurat) <- seurat_features
merged_seurat$Sample <- as.factor(merged_seurat$Sample)

#merged_seurat <- SCTransform(merged_seurat, assay = "RNA", vars.to.regress = c("percent.mt"))
# Don't need SCTransform on merged sample; is already performed on each sample seperately (https://github.com/immunogenomics/harmony/issues/41)
merged_seurat <- RunPCA(merged_seurat, assay = "SCT", npcs = 50)

lat_vars <- c("Sample")

harmony_integrated <- RunHarmony(
  merged_seurat,
  group.by.vars = lat_vars,
  assay.use = "SCT",
  dims.use = 1:50
)
harmony_integrated <- JoinLayers(harmony_integrated, assay="RNA")

harmony_integrated <- FindNeighbors(object = harmony_integrated, reduction = "harmony")
harmony_integrated <- RunUMAP(harmony_integrated, reduction = "harmony", dims = 1:50, assay = "SCT", reduction.key = "umap_")
harmony_integrated <- FindClusters(harmony_integrated, resolution = 0.8, algorithm = 4, method = "igraph")

DimPlot(harmony_integrated, reduction = "umap", group.by = "Sample")
DimPlot(harmony_integrated, reduction = "umap")
DimPlot(harmony_integrated, reduction = "spatial", split.by = "Sample", pt.size=2)


harmony_integrated <- NormalizeData(harmony_integrated, normalization.method = "LogNormalize", assay = "RNA")
markers <- FindMarkers(harmony_integrated, assay="RNA", slot="data", only.pos = TRUE, latent.vars=c("Sample"), ident.1 = 0)
markers


merged_seurat
harmony_integrated
DimPlot(harmony_integrated, reduction = "umap", group.by = "Sample")
DimPlot(merged_seurat, reduction = "umap", group.by = "Sample")


DimPlot(merged_seurat, reduction = "spatial", split.by = "Sample", pt.size=2)
p3_list <- DimPlot(harmony_integrated, reduction = "spatial", split.by = "Sample", pt.size=2)
CombinePlots(plots = p3_list, ncol = 1)
# Cleaned samples
sample_list_cleaned <- paste0(tools::file_path_sans_ext(snakemake@input[["spatial_samples"]]), "_cleaned.rds")
seurat_out_cleaned <- paste0(tools::file_path_sans_ext(snakemake@output[["integrated_seurat"]]), "_cleaned.rds")





sample_test <- readRDS("/local/stomics_preprocessing_pipeline/results/integrated_seurat/bin200/integrated.Rds")



DimPlot(sample_test, reduction = "spatial", split.by = "Sample", pt.size=2)

unique(sample_test$Bregma)





# test rotation of samples 












# Define harmony-based integration







run_harmony_integration <- function(seurat_objs, out_seurat, out_plots, feature = "orig.ident", suffix = "Tissue") {
  # Do SCT on each sample individually (technical differences), merge (rescale + PCA, then Harmony)
  # Discussion: https://github.com/immunogenomics/harmony/issues/41
  seurat_features <- SelectIntegrationFeatures(object.list = seurat_objs, nfeatures = 5000)
  merged_seurat <- merge(seurat_objs[[1]], y = seurat_objs[2:length(seurat_objs)], merge.data = T,
                         project = paste0("Merged"))
  merged_seurat$Sample <- as.factor(merged_seurat$Sample)
  
  JoinLayers(merged_seurat, assay="RNA")
  VariableFeatures(merged_seurat) <- seurat_features
  
  # Remove spots without UMI, as log_umi will otherwise have (unsupported NAs/Infs)
  DefaultAssay(merged_seurat) <- "RNA"
  print(merged_seurat)
  print(merged_seurat$percent.mt)
  print(sum(is.na(merged_seurat$Sample)))
  print(sum(is.na(merged_seurat$percent.mt)))
  
  merged_seurat$Sample <- factor(merged_seurat$Sample, levels = unique(merged_seurat$Sample))
  merged_seurat <- merged_seurat %>%
    # Should already be done on individual samples, but repeat it just in case
    subset(nCount_RNA>0) %>%
    # Perform scaling + PCA
    SCTransform(assay = "RNA", ncells = 3000, vars.to.regress = c("Sample", "percent.mt")) %>%
    RunPCA(assay = "SCT", npcs = 50)
  print(merged_seurat)
  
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
  
  print(-1)
  harmony_integrated <- RunHarmony(
    merged_seurat,
    group.by.vars = lat_vars, # group.by.vars specifies the metadata variable used to group the data # TODO: is orig.ident okay?
    assay.use = "SCT",
    dims.use = 1:50
  )
  print(0)
  harmony_integrated <- FindNeighbors(object = harmony_integrated, reduction = "harmony")
  # Perform UMAP for visualization
  umap_params <- modifyList(list(object = harmony_integrated, reduction = "harmony", dims = 1:50, assay = "SCT", reduction.key = "umap_"), config$umap)
  harmony_integrated <- RunUMAP(harmony_integrated, reduction = "harmony", dims = 1:50, assay = "SCT", reduction.key = "umap_")
  cluster_params <- modifyList(list(object = harmony_integrated, resolution = 0.8, algorithm = 4, method = "igraph"), config$leiden)
  harmony_integrated <- do.call(FindClusters, cluster_params)
  print(1)
  # Extract coordinates + labels, plot faceted
  coord_df <- Embeddings(harmony_integrated, reduction = "umap") %>% as_tibble() %>%
    dplyr::mutate(Sample = harmony_integrated@meta.data[[feature]], seurat_clusters = harmony_integrated$seurat_clusters) %>%
    dplyr::rename(UMAP_1 = umap_1, UMAP_2 = umap_2)
  print(2)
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
  print(3)
  ggsave(file.path(out_plots, paste0("UMAP_integrated.png")), plot = p1,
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
  print(5)
  ggsave(file.path(out_plots, paste0("UMAP_integrated_cluster.png")), plot = p2,
         width = 8, height = 7)
  
  # Save Seurat object
  write_rds(harmony_integrated, file.path(out_seurat))
}




sample_list <- lapply(sample_list, function(path) {
  sample_name <- tools::file_path_sans_ext(basename(path))
  # Load the Spatial assay from the preprocessed object (raw, after some QC)
  seurat <- read_rds(path)
  seurat$orig.ident <- sample_name
  print(seurat)
  DefaultAssay(seurat) <- "RNA" # RNA
  return(seurat)
})

# if(tissue == "All") {
run_harmony_integration(sample_list, out_seurat = seurat_out, out_plots = plots_out, feature = "Sample", suffix = tissue)
# } else {
#     run_scTransform_integration(sample_list, out_seurat = seurat_out, out_plots = plots_out, suffix = tissue)
# }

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


install.packages("REdaS")
library(REdaS) 


transform_coordinates <- function(sample, degree) {
  coords = sample@reductions$spatial@cell.embeddings
  theta <- deg2rad(degree)
  rotation_matrix <- matrix(c(cos(theta), -sin(theta), sin(theta), cos(theta)), ncol=2)
  transformed_coords <- coords %*% t(rotation_matrix)
  colnames(transformed_coords) <- colnames(coords)
  sample@reductions$spatial@cell.embeddings <- transformed_coords
  gg <- DimPlot(sample, reduction="spatial")
  print(gg)
  return (sample)
}

sample1 <- readRDS("/local/stomics_preprocessing_pipeline/results/preprocessed/rds/bin200/SS200000953BR_E2.rds")
DimPlot(sample1, reduction = "spatial", split.by = "Sample", pt.size=2)
sample1 <- transform_coordinates(sample1, 280)
coords = sample1@reductions$spatial@cell.embeddings
theta <- deg2rad(90)
rotation_matrix <- matrix(c(cos(theta), -sin(theta), sin(theta), cos(theta)), ncol=2)
means <- colMeans(transformed_coords)
centered_coords <- sweep(transformed_coords, 2, means)
colMeans(centered_coords)
colnames(coords)

recode_age <- function(ages) {
  return(fct_recode(as_factor(ages), Young = "17", Middle = "73", Old = "112"))
}













palettes <- list(
  # Age (single hue palettes from colorbrewer)
  Ages = list(
    Liver = list(Young = "#cccccc", Middle = "#969696", Old = "#525252"),
    Lung = list(Young = "#bdd7e7", Middle = "#6baed6", Old = "#2171b5"),
    Brain = list(Young = "#cbc9e2", Middle = "#9e9ac8", Old = "#6a51a3"),
    Spleen = list(Young = "#bae4b3", Middle = "#74c476", Old = "#238b45"),
    Kidney = list(Young = "#fdbe85", Middle = "#fd8d3c", Old = "#d94701"),
    Heart = list(Young = "#fcae91", Middle = "#fb6a4a", Old = "#cb181d")
  ),
  # Cell type (general: 20 colors, high contrast between colors)
  #Cell_types = kelly()[-c(1,2)], # remove black and white
  Cell_types = c(
    "#222222", "#F3C300", "#875692", "#F38400", "#A1CAF1", "#BE0032", "#C2B280",
    "#848482", "#008856", "#E68FAC", "#0067A5", "#F99379", "#604E97", "#F6A600",
    "#B3446C", "#DCD300", "#882D17", "#8DB600", "#654522", "#E25822", "#2B3D26"),
  # Tissues (in context without age: darkest version)
  Tissues = list(Lung = "#2171b5", Liver = "#525252", Spleen = "#238b45", Kidney = "#d94701", Heart = "#cb181d",
                 Brain = "#6a51a3", Bulb = "#9b54f3", SubcFat="#b15928",
                 # For now use the same for all 5 brain slices (otherwise there may be too many colors)
                 Brain1 = "#6a51a3", Brain2 = "#5f4993", Brain3 = "#554182", Brain4 = "#4a3972", Brain5 = "#403162"),
  Color_generator = grDevices::colors()[grep('gr(a|e)y', grDevices::colors(), invert = T)],
  # More colors (kelly darkened and brightened with colorspace package)
  Clusters = c("#1F1F1F", "#D8AD0B", "#73517C", "#D67724", "#96B3D0", 
               "#AC002C", "#AB9F79", "#767675", "#027A4D", "#C38599", "#065C94", 
               "#D18978", "#55497C", "#DB9408", "#924961", "#C4BC01", "#7A2A18", 
               "#7EA203", "#5E3D13", "#BA5A42", "#21391A", "#F6F7F8", "#5C5C5C", 
               "#FFD461", "#B182BC", "#FFA875", "#B6DBFF", "#F54E65", "#D9C897", 
               "#A7A7A5", "#4CAF7E", "#FFA9C5", "#5793D0", "#FFB3A3", "#8E7EC4", 
               "#FFBF78", "#E17296", "#EBE235", "#C06255", "#A6D042", "#98775B", 
               "#FF8568", "#63735F")
)



seurat_integrated
seurat_integrated <- readRDS(paste0("/local/stomics_preprocessing_pipeline/results/integrated_seurat/bin200/brain1.rds"))
seurat_integrated$log10GenesPerUMI <- log10(seurat_integrated$nFeature_RNA) / log10(seurat_integrated$nCount_RNA)

DefaultAssay(seurat_integrated) <- "RNA"
group_name <- "Age"

seurat_obj <- seurat_integrated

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

p1

p2 <- ggplot(seurat_obj@meta.data, aes(x = .data[[group_name]] %>% recode_age(), y = nCount_RNA,
                                       fill = fct_reorder(Sample, -nCount_RNA))) +
  #geom_boxplot(notch = TRUE, width = 0.1) +
  geom_violin(draw_quantiles = c(0.25, 0.5, 0.75)) +
  theme_classic() +
  geom_hline(yintercept = quantile(seurat_obj@meta.data$nCount_RNA, .95), lty=2) +
  geom_hline(yintercept = quantile(seurat_obj@meta.data$nCount_RNA, .05), lty=2) +
  #theme(axis.text.x=element_blank()) +
  xlab("Sample") +
  ylab("Total UMIs") +
  labs(fill="Sample") +
  scale_y_continuous(n.breaks = 8) +
  theme(legend.position = "none")

p2

p3 <- ggplot(seurat_obj@meta.data, aes(x = .data[[group_name]] %>% recode_age(), y = nFeature_RNA,
                                       fill = fct_reorder(Sample, -nFeature_RNA))) +
  #geom_boxplot(notch = TRUE, width = 0.1) +
  geom_violin(draw_quantiles = c(0.25, 0.5, 0.75)) +
  theme_classic() +
  geom_hline(yintercept = quantile(seurat_obj@meta.data$nFeature_RNA, .95), lty=2) +
  geom_hline(yintercept = quantile(seurat_obj@meta.data$nFeature_RNA, .05), lty=2) +
  #theme(axis.text.x=element_blank()) +
  xlab("Sample") +
  ylab("Number of features") +
  labs(fill="Sample") +
  scale_y_continuous(n.breaks = 8) +
  theme(legend.position = "none")
p3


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
p4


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





p_stacked <- ggplot(seurat_obj@meta.data, aes(fill=.data[[group_name]] %>% recode_age(), x=seurat_clusters)) +
  geom_bar(position="fill") +
  #scale_fill_manual(values = kelly(), drop = FALSE) +
  xlab("Cluster") +
  ylab("Proportion") +
  labs(fill=group_name) +
  theme_minimal()

p_stacked2 <- ggplot(seurat_obj@meta.data, aes(fill=.data$seurat_clusters, x=fct_reorder(Sample, .data[[group_name]] %>% as.numeric()))) +
  geom_bar(position="stack") +
  xlab("Sample") +
  ylab("Proportion") +
  labs(fill="Cluster") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), axis.line=element_blank()) &
  guides(fill=guide_legend(ncol=2, byrow=TRUE))

p_spatial_prep <- Reduce("/", lapply(unique(seurat_obj@meta.data[,group_name]), function(group){
  group_samples <- seurat_obj@meta.data %>% filter(!!as.symbol(group_name) == !!group) %>% pull('orig.ident') %>% unique
  return((wrap_elements(panel = textGrob(group, rot=90)) | DimPlot(seurat_obj, reduction="spatial", label = FALSE, group.by="seurat_clusters", repel = TRUE,
                                                                          label.box = TRUE, label.color = "white") &
            theme(plot.margin = unit(c(0, 0.25, 0, 0.25), "in"))) + plot_layout(widths = c(0.05, 2)))
}), right=F, accumulate=F)

p_spatial_prep

test <- readRDS(paste0("/local/stomics_preprocessing_pipeline/results/integrated_seurat/integrated_objects/bin200/brain1.rds"))
test$Sample
test <- subset(test, subset = Sample == "SS200000838BL_C2")
test <- transform_coordinates(test, 95)
DimPlot(test, reduction = "spatial", split.by = "Sample", pt.size=3.5, cols=Clusters)



