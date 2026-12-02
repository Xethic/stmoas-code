library(reticulate)
Sys.unsetenv("RETICULATE_PYTHON")
use_condaenv("seurat5", required=T)
install.packages("pheatmap")
library(Seurat)
library(patchwork)
library(fs)
library(yaml)
library(future)
library(readxl)
library(dplyr)
library(pheatmap)
library(gridExtra)
library(grid)
install.packages("REdaS")
library(REdaS) 
library(ggplot2)

source("helpers/helper.R")

Clusters = c("#1F1F1F", "#D8AD0B", "#73517C", "#D67724", "#96B3D0", 
             "#AC002C", "#AB9F79", "#767675", "#027A4D", "#C38599", "#065C94", 
             "#D18978", "#55497C", "#DB9408", "#924961", "#C4BC01", "#7A2A18", 
             "#7EA203", "#5E3D13", "#BA5A42", "#21391A", "#F6F7F8", "#5C5C5C", 
             "#FFD461", "#B182BC", "#FFA875", "#B6DBFF", "#F54E65", "#D9C897", 
             "#A7A7A5", "#4CAF7E", "#FFA9C5", "#5793D0", "#FFB3A3", "#8E7EC4", 
             "#FFBF78", "#E17296", "#EBE235", "#C06255", "#A6D042", "#98775B", 
             "#FF8568", "#63735F")

Cell_types = c(
  "#222222", "#F3C300", "#875692", "#F38400", "#A1CAF1", "#BE0032", "#C2B280",
  "#848482", "#008856", "#E68FAC", "#0067A5", "#F99379", "#604E97", "#F6A600",
  "#B3446C", "#DCD300", "#882D17", "#8DB600", "#654522", "#E25822", "#2B3D26")


Brain_clusters = list("Amygdala 1" ="#9BC388", "Amygdala 2" = "#D18FB2", "Basolateral amygdalar nucleus" = "#385A82", "Striatum" = "#B5B0B1",
                      "Endopiriform nucleus" = "#804C22", "Entorhinal area" = "#9C382D", "Cortex layer I" = "#F5E085", "Cortex layer II" = "#88B3E3",
                      "Cortex layer III" = "#D73880", "Cortex layer IV" = "#6C468F", "Cortex layer V" = "#EE882D", "Cortex layer VI" = "#6E468E",
                      "Retrospinal area" = "#804C22", "Retrospinal area 1" = "#804C22", "Retrospinal area 2" = "#804C22", "Cortical subplate" = "#FFCF00", "Outer cortical plate" = "#88B3E3", "Inner cortical plate" = "#6C468F",
                      "CA1 & CA3" = "#3E509B", "CA1-CA3" = "#3E509B", "CA1 & CA2" = "#3E509B", "CA3" = "#3E509B",  "CA1-CA3 (Pyramidal layer)" = "#C6B2CD", "CA1 & CA3 (Pyramidal layer)" = "#C6B2CD",
                      "Dentate gyrus" = "#33A6C2", "Molecular layer" = "#C6B2CD", "Stratum radiatum" = "#C6B2CD", "Stratum oriens" = "#C6B2CD", "Hypothalamus" = "#01733A","Hypothalamus (Ventromedial nucleus)"= "#C6B2CD",
                      "Thalamic reticular nucleus" = "#73AD4B", "Globus pallidus" = "#FFC676", "Choroid plexus" = "#CEC02D", "Thalamus 1" = "#4072B6",
                      "Thalamus 2 & 3" = "#FBA49B", "Ventricle" = "#878339", "White matter" = "#CB392F",
                      "Piriform area" = "#f46d43", "Midbrain" = "#9426A1", "Substantia nigra" = "#7fbc41",
                      "Pons" = "#80cdc1", "Retrohippocampal region" = "#bf812d", "Immune cells" = "#fb9a99", "Cerebrovasculature" = "#000000",
                      "Cerebellum" = "#ccebc5",
                      "Tissue border" = "#FFFFFF", "Unknown" = "#000000")

bregmas <- c("1", "2", "3", "4", "5")




# Function to get top N markers for each cluster based on p_val_adj
get_top_markers <- function(markers, top_n) {
  markers %>%
    group_by(cluster) %>%
    arrange(p_val_adj) %>%
    slice_head(n = top_n) 
}

sheet_num <- 5
vis_markers
# Function to process a sheet and generate the overlap matrix
process_sheet <- function(sheet_num) {
  # Load the sheet data
  vis_markers <- read_excel("/local/", sheet = paste0("Brain", sheet_num))
  clmarkers <- read.csv(paste0("/local/", sheet_num, ".csv"))
  # Get unique cluster names
  clusternames.vis <- unique(vis_markers$cluster_annotation)
  clusternames.stomics <- unique(clmarkers$cluster)
  
  # Get top 100 markers for each cluster
  top50_clmarkers <- get_top_markers(clmarkers, 50)
  top50_vis_markers <- get_top_markers(vis_markers, 50)
  
  # Initialize a matrix to store the overlap counts
  overlap_matrix <- matrix(0, nrow = length(clusternames.stomics), ncol = length(clusternames.vis))
  rownames(overlap_matrix) <- clusternames.stomics
  colnames(overlap_matrix) <- clusternames.vis
  
  # Calculate overlap for each pair of clusters
  for (cluster_stomics_idx in 1:length(clusternames.stomics)) {
    cluster_stomics <- clusternames.stomics[[cluster_stomics_idx]]
    genes_stomics <- top50_clmarkers %>% filter(cluster == cluster_stomics) %>% pull(gene)
  
    for (cluster_vis_idx in 1:length(clusternames.vis)) {
      cluster_vis = clusternames.vis[[cluster_vis_idx]]
      genes_vis <- top50_vis_markers %>% filter(cluster_annotation == cluster_vis) %>% pull(gene)
      overlap_genes <- intersect(genes_stomics, genes_vis)
      overlap_count <- length(overlap_genes)
      overlap_matrix[cluster_stomics_idx, cluster_vis] <- overlap_count
    }
  }
  
  return(overlap_matrix)
}

# List of sheets to process
sheets <- 1:5

# Initialize a list to store the overlap matrices
overlap_matrices <- list()

# Process each sheet and store the results
for (sheet in sheets) {
  overlap_matrices[[sheet]] <- process_sheet(sheet)
}

x_vals = c(-0.1, -0.1, -0.1, -0.05, 0.015)
y_vals = c(0.03, 0.025, -0.015, 0.01, 0.05)

# Arrange the heatmaps in a grid
for (i in seq_along(sheets)) {
  sheet <- sheets[i]
  overlap_matrix <- overlap_matrices[[i]]
  
  
  # Generate the heatmap
  #setHook("grid.newpage", function() pushViewport(viewport(x=1,y=1,width=0.9, height=0.9, name="vp", just=c("right","top"))), action="prepend")
  heatmap <- pheatmap(overlap_matrix, cluster_rows = FALSE, cluster_cols = FALSE, 
                      display_numbers = TRUE, fontsize_number = 3, 
                      main = paste("Overlap of Markers Between Clusters - Brain", sheet), 
                      cellwidth = 15, cellheight = 15)
  setHook("grid.newpage", NULL, "replace")
  grid.text("Visium", y=y_vals[[i]], gp=gpar(fontsize=10))
  grid.text("STOmics", x=x_vals[[i]], rot=90, gp=gpar(fontsize=10))
  
  # Print the heatmap plot
  png(paste0("/local/", sheet, ".png"), width = 800, height = 800)
  print(heatmap)
  dev.off()
}

brain1 <- readRDS(paste0("/local/"))
DimPlot(brain1, reduction = "spatial", split.by = "Sample", pt.size=2.5)
DimPlot(brain1, reduction = "umap", pt.size=2)


seurat_objects <- c(brain1, brain2, brain3, brain4, brain5)


max_col_names <- function(mat) {
  apply(mat, 1, function(row) colnames(mat)[which.max(row)])
}

for(i in 1:length(seurat_objects)) {
  mat <- overlap_matrices[[i]]
  mapping <- max_col_names(mat)
  
  brain <- seurat_objects[[i]]
  brain$integrated_cluster_visium <- plyr::mapvalues(brain$seurat_clusters, names(mapping), mapping)
  Idents(brain) <- brain$integrated_cluster_visium
  
  gg <- DimPlot(brain, reduction = "umap") + ggtitle(paste0("Mapped Visium Clusters Brain", i))
  print(gg)
  ggsave(paste0("/local/", i, "_UMAP_visium_clusters.png"), width=8, height=8)
  
}


brain1 <- seurat_objects[[1]]
mat <- overlap_matrices[[1]]

mapping <- max_col_names(mat)

brain1$integrated_cluster_visium <- plyr::mapvalues(brain1$seurat_clusters, names(mapping), mapping)

vis_markers <- read_excel("/local/", sheet = paste0("Brain", 1))


vis_markers %>%
  filter(cluster == 24)

vis_markers %>%
  filter(cluster_annotation == "Piriform area")


# Use visium annotation
cluster_ids <- levels(brain1$integrated_cluster_visium)
cluster_to_annotation = c()
for (cluster_id in cluster_ids) {
  markers_id <- filter(vis_markers, cluster == cluster_id)
  annotation <- unique(markers_id$cluster_annotation)
  print(cluster_id)
  cluster_to_annotation[[as.character(cluster_id)]] <- annotation
}
length(cluster_to_annotation)
length(cluster_ids)

cluster_to_annotation_vector <- unlist(cluster_to_annotation)
brain1$integrated_annotation_visium <- plyr::mapvalues(brain1$integrated_cluster_visium, names(cluster_to_annotation_vector), cluster_to_annotation_vector)



transform_coordinates <- function(sample, degree) {
  coords = sample@reductions$spatial@cell.embeddings
  theta <- deg2rad(degree)
  rotation_matrix <- matrix(c(cos(theta), -sin(theta), sin(theta), cos(theta)), ncol=2)
  transformed_coords <- coords %*% t(rotation_matrix)
  means <- colMeans(transformed_coords)
  transformed_coords <- sweep(transformed_coords, 2, means)
  colnames(transformed_coords) <- colnames(coords)
  sample@reductions$spatial@cell.embeddings <- transformed_coords
  return (sample)
}


transform_coordinates <- function(sample, degree = 0, mirror_x = FALSE, mirror_y = FALSE) {
  coords <- sample@reductions$spatial@cell.embeddings
  theta <- deg2rad(degree)
  rotation_matrix <- matrix(c(cos(theta), -sin(theta), sin(theta), cos(theta)), ncol = 2)
  transformed_coords <- coords %*% t(rotation_matrix)
  if (mirror_x) {
    transformed_coords[, 1] <- -transformed_coords[, 1]  # Horizontal mirror
  }
  if (mirror_y) {
    transformed_coords[, 2] <- -transformed_coords[, 2]  # Vertical mirror
  }
  means <- colMeans(transformed_coords)
  transformed_coords <- sweep(transformed_coords, 2, means)
  colnames(transformed_coords) <- colnames(coords)
  sample@reductions$spatial@cell.embeddings <- transformed_coords
  return(sample)
}

plot_cluster_id <- function (seurat_object, cluster_id) {
  cluster_of_interest <- cluster_id
  clusters <- Idents(seurat_object)
  cluster_colors <- rep("grey", length(unique(clusters)))
  names(cluster_colors) <- levels(clusters)
  cluster_colors[as.character(cluster_of_interest)] <- "blue"
  DimPlot(seurat_object, cols = cluster_colors, reduction="spatial", pt.size=4)
}



brain1 <- readRDS(paste0("/local/"))
brain1$Sample
brain1_C2 <- subset(brain1, subset = Sample == "SS200000838BL_C2")
brain1_C2 <- transform_coordinates(brain1_C2, 95)

brain1_D1 <- subset(brain1, subset = Sample == "SS200000953BR_D1")
brain1_D1 <- transform_coordinates(brain1_D1, 270)

brain1_E4 <- subset(brain1, subset = Sample == "SS200000953BR_E4")
brain1_E4 <- transform_coordinates(brain1_E4, 90)


plot_cluster_id(seurat_object = brain1_C2, cluster_id = "5")
plot_cluster_id(seurat_object = brain1_D1, cluster_id = "2")




# BRAIN1
# Annotation


# 1: Thalamus
# 2: Amygdala: Markers fit better to Hypothalamus, but anatomy + a few markers fit to amygdala
# 3: Hypothalamus: Anatomy and Markers fit
# 4: Cortex Layer II: Markers fit to Cortex Layer V, but anatomy + few markers fit better to cortex layer II
# 5: Cortex layer III: Anatomically left part is retrospinal, right is cortex -> TODO: look again, anatomy is not 100% clear anymore
# 6: Cortex layer I/tissue border
# 7: Hippocampal formation (discuss which part)
# 8: Cortex Layer V: Marker + Anatomy Fit
# 9: White Matter: Markers and Anatomy fit
# 10: White Matter: Markers and Anatomy fit
# 11: Cortex Layer IV: Markers fit better to layer V, but anatomy looks like layer IV
# 12: Cortex layer I/tissue border
# 13: White Matter: Markers and Anatomy fit
# 14: Hypothalamus: markers and anatomy fit
# 15: Striatum: Anatomy and Markers fit
# 16: Thalamus 2&3: Anatomy and Markers fit
# 17: Cortical Subplate: Markers and Anatomy fit
# 18: Retrospinal + Cortex: Anatomically left part is retrospinal, right is cortex
# 19: Basolateral Amygdalar Nucleus: only few overlapping markers
# 20: Cortical Subplate: Markers fit, but not many
# 21: Thalamic reticular nucleus / Globus Pallidus:split, more lateral part looks weird anatomically, otherwise markers + anatomy fit
# 22: Striatum: Anatomy and Markers fit
# 23: Choroid Plexus + Ventricle (probably Endothelial cells, tissue border): split into two clusters
# 24: Thalamus 2&3: Anatomy and Markers fit
# 25: Thalamus 2&3: Anatomy and Markers fit
# 26: Thalamus 1: Anatomy and Markers fit
# 27: CA1-CA3 (Pyramidal layer): Markers + anatomy fit
# 28: Cortex layer VI: markers fit to layer V but anatomy looks more like layer VI
# 29: Amygdala 2: More markers for hypothalamus, but anatmically fits to amygdala 
# 30: Dentate Gyrus: Fits markers + anatomically
# 31: Hypothalamus: markers and anatomy fit
# 32: White Matter: Fits markers + anatomically

brain1 <- readRDS(paste0("/local/"))
DefaultAssay(brain1) <- "RNA"
Idents(brain1) <- brain1$seurat_clusters

cluster_map <- c("1" = "Thalamus 1", "2" = "Amygdala 1", "3" = "Hypothalamus",
                 "4" = "Cortex layer II", "5"="Cortex layer III", "6" = "Tissue border",
                 "7" = "CA1-CA3", "8" = "Cortex layer V", "9" = "White matter",
                 "10" = "White matter", "11" = "Cortex layer IV", "12" = "Tissue border", 
                 "13" = "White matter", "14" = "Hypothalamus", "15" = "Striatum", 
                 "16" = "Thalamus 2 & 3", "17" = "Cortical subplate", "18_A" = "Cortex layer IV", "18_B" = "Retrospinal area", 
                 "19" = "Basolateral amygdalar nucleus", "20" = "Cortical subplate", "21_A" = "Globus pallidus", 
                 "21_B" = "Thalamic reticular nucleus", "22" = "Striatum", "23_A" = "Choroid plexus", "23_B" = "Ventricle",
                 "24" = "Thalamus 2 & 3", "25" = "Thalamus 2 & 3",
                 "26" = "Thalamus 1", "27" = "CA1-CA3 (Pyramidal layer)", "28" = "Cortex layer VI", 
                 "29" = "Amygdala 2", "30" = "Dentate gyrus", "31" = "Hypothalamus", 
                 "32" = "White matter")


# map annotation to all samples and split up the necessary clusters


samples <- unique(brain1$Sample)
rotations <- c(95, 270, 90)

for (sample in 1:length(samples)) {
  brain1_C2 <- subset(brain1, subset = Sample == samples[[sample]])
  brain1_C2 <- transform_coordinates(brain1_C2, rotations[[sample]], mirror_x = TRUE)
  
  # Process sample C2
  Idents(brain1_C2) <- brain1_C2$seurat_clusters
  
  # Split up cluster 18
  cluster_subset <- subset(brain1_C2, subset = seurat_clusters == "18")
  spatial_coords <- Embeddings(cluster_subset, reduction = "spatial")
  split_condition <- spatial_coords[, 1] < 2000
  new_clusters <- ifelse(split_condition, paste0("18", "_A"), paste0("18", "_B"))
  brain1_C2 <- AddMetaData(brain1_C2, new_clusters, col.name = "seurat_clusters")
  
  # Split up cluster 23
  cluster_subset <- subset(brain1_C2, subset = seurat_clusters == "23")
  spatial_coords <- Embeddings(cluster_subset, reduction = "spatial")
  split_condition <- spatial_coords[, 1] < 2000
  new_clusters <- ifelse(split_condition, paste0("23", "_A"), paste0("23", "_B"))
  brain1_C2 <- AddMetaData(brain1_C2, new_clusters, col.name = "seurat_clusters")
  
  # Split up cluster 21
  cluster_subset <- subset(brain1_C2, subset = seurat_clusters == "21")
  spatial_coords <- Embeddings(cluster_subset, reduction = "spatial")
  split_condition <- spatial_coords[, 1] < -900
  new_clusters <- ifelse(split_condition, paste0("21", "_A"), paste0("21", "_B"))
  brain1_C2 <- AddMetaData(brain1_C2, new_clusters, col.name = "seurat_clusters")
  
  # Merge new annotation (TODO: and transformed coordinates)
  
  brain1 <- AddMetaData(brain1, brain1_C2$seurat_clusters, col.name = "seurat_clusters")
  brain1@reductions$spatial@cell.embeddings[Cells(brain1_C2), ] <- brain1_C2@reductions$spatial@cell.embeddings
}

brain1$cluster_annotation <- plyr::mapvalues(brain1$seurat_clusters, names(cluster_map), cluster_map)
Idents(brain1) <- brain1$cluster_annotation
current_idents <- Idents(brain1)
sorted_idents <- sort(levels(current_idents))
new_idents <- factor(current_idents, levels = sorted_idents)
Idents(brain1) <- new_idents
DefaultAssay(brain1) <- "RNA"

p <- DimPlot(subset(brain1, subset = Sample == "SS200000838BL_C2"), reduction="spatial", pt.size=3.2, cols=Brain_clusters) + ylim(-7000, 7000) + xlim(-7000, 7000)
p <- p + labs(x = "Spatial Dim 1", y = "Spatial Dim 2")
ggsave(filename = "/local/", plot = p, width=15, height=8)

p <- DimPlot(subset(brain1, subset = Sample == "SS200000953BR_D1"), reduction="spatial", pt.size=3.2, cols=Brain_clusters) + ylim(-7000, 7000) + xlim(-7000, 7000)
p <- p + labs(x = "Spatial Dim 1", y = "Spatial Dim 2")
ggsave(filename = "/local/g", plot = p, width=15, height=8)


p <- DimPlot(subset(brain1, subset = Sample == "SS200000953BR_E4"), reduction="spatial", pt.size=3.2, cols=Brain_clusters) + ylim(-7000, 7000) + xlim(-7000, 7000)
p <- p + labs(x = "Spatial Dim 1", y = "Spatial Dim 2")
ggsave(filename = "/local", plot = p, width=15, height=8)
print(p)

saveRDS(brain1, file = "/local/")



# BRAIN2

Brain_clusters = list("Amygdala 1" ="#9BC388", "Amygdala 2" = "#D18FB2", "Basolateral amygdalar nucleus" = "#385A82", "Striatum" = "#B5B0B1",
                      "Endopiriform nucleus" = "#804C22", "Entorhinal area" = "#9C382D", "Cortex layer I" = "#F5E085", "Cortex layer II" = "#88B3E3",
                      "Cortex layer III" = "#D73880", "Cortex layer IV" = "#6C468F", "Cortex layer V" = "#EE882D", "Cortex layer VI" = "#6E468E",
                      "Retrospinal area" = "#804C22", "Retrospinal area 1" = "#804C22", "Retrospinal area 2" = "#804C22", "Cortical subplate" = "#FFCF00", "Outer cortical plate" = "#88B3E3", "Inner cortical plate" = "#6C468F",
                      "CA1 & CA3" = "#3E509B", "CA1-CA3" = "#3E509B", "CA1 & CA2" = "#3E509B", "CA3" = "#3E509B", "CA1-CA3 (Pyramidal layer)" = "#C6B2CD",
                      "Dentate gyrus" = "#33A6C2", "Molecular layer" = "#C6B2CD", "Stratum radiatum" = "#C6B2CD", "Stratum oriens" = "#C6B2CD", "Hypothalamus" = "#01733A","Hypothalamus (Ventromedial nucleus)"= "#C6B2CD",
                      "Thalamic reticular nucleus" = "#73AD4B", "Globus pallidus" = "#FFC676", "Choroid plexus" = "#CEC02D", "Thalamus 1" = "#4072B6",
                      "Thalamus 2 & 3" = "#FBA49B", "Ventricle" = "#878339", "White matter" = "#CB392F",
                      "Piriform area" = "#f46d43", "Midbrain" = "#9426A1", "Substantia nigra" = "#7fbc41",
                      "Pons" = "#80cdc1", "Retrohippocampal region" = "#bf812d", "Immune cells" = "#fb9a99", "Cerebrovasculature" = "#000000",
                      "Cerebellum" = "#ccebc5",
                      "Tissue border" = "#FFFFFF", "Unknown" = "#000000")

brain2 <- readRDS(paste0("/local/"))
brain2$Sample

brain2_C3 <- subset(brain2, subset = Sample == "SS200000838BL_C3")
brain2_C3 <- transform_coordinates(brain2_C3, 190)

brain2_D3 <- subset(brain2, subset = Sample == "SS200000953BR_D3")
brain2_D3 <- transform_coordinates(brain2_D3, 270)

brain2_E6 <- subset(brain2, subset = Sample == "SS200000953BR_E6")
brain2_E6 <- transform_coordinates(brain2_E6, 65)

plot_cluster_id(seurat_object = brain2_C3, cluster_id = "33")
plot_cluster_id(seurat_object = brain2_D3, cluster_id = "23")
plot_cluster_id(seurat_object = brain2_E6, cluster_id = "9")


# 1: White matter: markers and anatomy fit
# 2: White matter: markers and anatomy fit
# 3: Thalamus 2 & 3: markers and anatomy fit
# 4: Cortex layer II: markers and anatomy fit
# 5: Hypothalamus: markers and anatomy fit
# 6: White matter: also has markers for globus pallidus
# 7: Thalamus 1: markers and anatomy fit
# 8: Tissue border: anatomy fits, but only few markers
# 9: CA1-CA3: markers and anatomy fit
# 10: Amygdala 1: more markers for hypothalamus, but amygdala make anatomically sense
# 11: Thalamus 1: markers and anatomy fit
# 12: Striatum: markers and anatomy fit
# 13: Cortical subplate: fits anatomically, only few markers
# 14: Cortex layer III, anatomically plausible, markers fit to layer II
# 15: Cortex layer V: not sure with anatomy, but markers fit
# 16: Cortex layer II: markers and anatomy fit
# 17: Hypothalamus: markers and anatomy fit
# 18: Cortical subplate: not many matching markers, but anatomy fits
# 19: Tissue border: anatomy fits, but only few markers
# 20: Amygdala/Cortex layer II: not sure, both could fit or maye split -> maybe amygdala + piriform area or only amygdala
# 21: Cortical subplate: fits anatomically, only few markers
# 22: Thalamus 2 & 3: markers and anatomy fit, also contains small part of hypothalamus
# 23: Ventricle: markers fit, should also contain parts of choroid plexus but no markers
# 24: CA1-3 (Pyramidal layer): markers and anatomy fit
# 25: CA1-CA3: markers and anatomy fit
# 26: Retrospinal area 1: anatomy fit, few markers
# 27: Tissue border: markers and anatomy fit
# 28: Cortex layer II/III: markers and anatomy fit, probably layer II
# 29: Dentate gyrus: markers and anatomy fit
# 30: Basolateral amygdalar nucleus/cortical subplate: markers fit both, decide on anatomy
# 31: Cortex layer V: markers and anatomy fit
# 32: Amygdala 1: markers and anatomy fit
# 33: White matter: markers and anatomy fit

brain2 <- readRDS(paste0("/local/"))
DefaultAssay(brain2) <- "RNA"
Idents(brain2) <- brain2$seurat_clusters

cluster_map <- c("1" = "White matter", "2" = "White matter", "3" = "Thalamus 2 & 3",
                 "4" = "Cortex layer II", "5"="Hypothalamus", "6" = "White matter",
                 "7" = "Thalamus 1", "8" = "Tissue border", "9" = "CA1-CA3",
                 "10" = "Amygdala 1", "11" = "Thalamus 1", "12" = "Striatum", 
                 "13" = "Cortical subplate", "14" = "Cortex layer III", "15" = "Cortex layer V", 
                 "16" = "Cortex layer II", "17" = "Hypothalamus", "18" = "Cortical subplate", 
                 "19" = "Tissue border", "20" = "Amygdala 1", 
                 "21" = "Cortical subplate", "22" = "Thalamus 2 & 3", "23_A" = "Ventricle", "23_B" = "Choroid plexus", 
                 "24" = "CA1-CA3 (Pyramidal layer)", "25" = "CA1-CA3", 
                 "26" = "Retrospinal area", "27" = "Tissue border", "28" = "Cortex layer II", 
                 "29" = "Dentate gyrus", "30" = "Basolateral amygdalar nucleus", "31" = "Cortex layer V",
                 "32" = "Amygdala 1", "33" = "White matter")

samples <- unique(brain2$Sample)
rotations <- c(190, 270, 65)

for (sample in 1:length(samples)) {
  brain2_sub <- subset(brain2, subset = Sample == samples[[sample]])
  brain2_sub <- transform_coordinates(brain2_sub, rotations[[sample]], mirror_x = TRUE)
  
  
  # Split cluster 23
  cluster_subset <- subset(brain2_sub, subset = seurat_clusters == "23")
  spatial_coords <- Embeddings(cluster_subset, reduction = "spatial")
  split_condition <- spatial_coords[, 1] < -900
  new_clusters <- ifelse(split_condition, paste0("23", "_A"), paste0("23", "_B"))
  brain2_sub <- AddMetaData(brain2_sub, new_clusters, col.name = "seurat_clusters")
  
  Idents(brain2_sub) <- brain2_sub$seurat_clusters
  brain2 <- AddMetaData(brain2, brain2_sub$seurat_clusters, col.name = "seurat_clusters")
  brain2@reductions$spatial@cell.embeddings[Cells(brain2_sub), ] <- brain2_sub@reductions$spatial@cell.embeddings
}

brain2$cluster_annotation <- plyr::mapvalues(brain2$seurat_clusters, names(cluster_map), cluster_map)
Idents(brain2) <- brain2$cluster_annotation
brain2$cluster_annotation
current_idents <- Idents(brain2)
sorted_idents <- sort(levels(current_idents))
new_idents <- factor(current_idents, levels = sorted_idents)
Idents(brain2) <- new_idents
DefaultAssay(brain2) <- "RNA"
brain2$Sample
p <- DimPlot(subset(brain2, subset = Sample == "SS200000838BL_C3"), reduction="spatial", pt.size=2.5, cols=Brain_clusters) + ylim(-7000, 7000) + xlim(-7000, 7000)
p <- p + labs(x = "Spatial Dim 1", y = "Spatial Dim 2")
ggsave(filename = "/local/", plot = p, width=11, height=7)
print(p)

p <- DimPlot(subset(brain2, subset = Sample == "SS200000953BR_D3"), reduction="spatial", pt.size=2.5, cols=Brain_clusters) + ylim(-7000, 7000) + xlim(-7000, 7000)
p <- p + labs(x = "Spatial Dim 1", y = "Spatial Dim 2")
ggsave(filename = "/local/", plot = p, width=11, height=7)
print(p)


p <- DimPlot(subset(brain2, subset = Sample == "SS200000953BR_E6"), reduction="spatial", pt.size=2.5, cols=Brain_clusters) + ylim(-7000, 7000) + xlim(-7000, 7000)
p <- p + labs(x = "Spatial Dim 1", y = "Spatial Dim 2")
ggsave(filename = "/local/", plot = p, width=11, height=7)
print(p)

saveRDS(brain2, file = "/local/")


# BRAIN3
brain3 <- readRDS(paste0("/local/"))
brain3$Sample
Idents(brain3_B5) <- brain3_B5$seurat_clusters
brain3_B5 <- subset(brain3, subset = Sample == "SS200000953BR_B5")
brain3_B5 <- transform_coordinates(brain3_B5, 95)
DimPlot(brain3_D6, reduction="spatial", pt.size=2.5) + ylim(-7000, 7000) + xlim(-7000, 7000)

brain3_D6 <- subset(brain3, subset = Sample == "SS200000953BR_D6")
brain3_D6 <- transform_coordinates(brain3_D6, 90)

brain3_E1 <- subset(brain3, subset = Sample == "SS200000953BR_E1")
brain3_E1 <- transform_coordinates(brain3_E1, 90)

plot_cluster_id(seurat_object = brain3_B5, cluster_id = "11")
plot_cluster_id(seurat_object = brain3_D6, cluster_id = "2")
plot_cluster_id(seurat_object = brain3_E1, cluster_id = "2")

# 1: Midbrain: markers and anatomy fit
# 2: Thalamus: markers and anatomy fit
# 3: Midbrain: markers and anatomy fit, maybe also Thalamus
# 4: CA1-CA3: markers and anatomy fit
# 5: White matter: markers and anatomy fit
# 6: Cortex layer V: markers fit, anatomically could be other layer
# 7: CA1-CA3 (pyramidal layer): markers and anatomy fit
# 8: White matter: markers fit, could also be midbrain
# 9: Retrospinal area 1: only few markers, maybe split
# 10: Cortex layer V: markers fit, anatomy fit
# 11: Cortical subplate: markers and anatomy fit
# 12: Midbrain: markers and anatomy fit
# 13: White matter: markers and anatomy fit
# 14: Thalamus 1: markers and anatomy fit
# 15: White matter: markers and anatomy fit
# 16: Cortex layer I/Tissue border: markers fit, anatomy not sure
# 17: Cortex layer I: markers and anatomy fit
# 18: Cortex layer II/Entorhinal area/Piriform area
# 19: White matter: markers and anatomy fit
# 20: Piriform area: markers and anatomy fit
# 21: Amygdala/Basolateral amygdalar nucleus
# 22: Cortex layer II: markers and anatomy fit
# 23: CA1-CA3: markers and anatomy fit
# 24: White matter/CA1-CA3
# 25: Cortex layer II: markers and anatomy fit
# 26: Amygdala 1: markers and anatomy fit, could also have parts of piriform area
# 27: Cortex layer I: few markers and anatomy fit
# 28: White matter: markers and anatomy fit, old sample looks more like hypothalamus
# 29: Ventricle: markers and anatomy fit
# 30: White matter: markers and anatomy fit
# 31: Dentate Gyrus: markers and anatomy fit
# 32: Stratum oriens: markers and anatomy fit
# 33: Tissue border: no matching markers
# 34: Cortical subplate: markers and anatomy fit

brain3 <- readRDS(paste0("/local/"))
DefaultAssay(brain3) <- "RNA"
Idents(brain3) <- brain3$seurat_clusters

cluster_map <- c("1" = "Midbrain", "2" = "Thalamus 2 & 3", "3" = "Midbrain",
                 "4" = "CA1-CA3", "5"="White matter", "6" = "Cortex layer IV",
                 "7" = "CA1-CA3 (Pyramidal layer)", "8" = "White matter", "9" = "Retrospinal area 1",
                 "10" = "Cortex layer V", "11" = "Cortical subplate", "12" = "Midbrain", 
                 "13" = "White matter", "14" = "Thalamus 1", "15" = "White matter", 
                 "16" = "Cortex layer I", "17" = "Cortex layer I", "18" = "Cortex layer II", 
                 "19" = "White matter", "20" = "Piriform area", 
                 "21" = "Amygdala 1", "22" = "Cortex layer III", "23" = "CA1-CA3", 
                 "24" = "CA1-CA3", "25" = "Cortex layer II", 
                 "26" = "Amygdala 2", "27" = "Cortex layer I", "28" = "White matter", 
                 "29" = "Ventricle", "30" = "White matter", "31" = "Dentate gyrus",
                 "32" = "Stratum oriens", "33" = "Tissue border", "34" = "Cortical subplate")

samples <- unique(brain3$Sample)
rotations <- c(95, 90, 90)
mirrors <- c(FALSE, TRUE, TRUE)
for (sample in 1:length(samples)) {
  brain3_sub <- subset(brain3, subset = Sample == samples[[sample]])
  brain3_sub <- transform_coordinates(brain3_sub, rotations[[sample]], mirror_x = mirrors[[sample]])
  Idents(brain3_sub) <- brain3_sub$seurat_clusters
  brain3@reductions$spatial@cell.embeddings[Cells(brain3_sub), ] <- brain3_sub@reductions$spatial@cell.embeddings
}

brain3$cluster_annotation <- plyr::mapvalues(brain3$seurat_clusters, names(cluster_map), cluster_map)
Idents(brain3) <- brain3$cluster_annotation
current_idents <- Idents(brain3)
sorted_idents <- sort(levels(current_idents))
new_idents <- factor(current_idents, levels = sorted_idents)
Idents(brain3) <- new_idents
DefaultAssay(brain3) <- "RNA"
brain3$Sample
p <- DimPlot(subset(brain3, subset = Sample == "SS200000953BR_B5"), reduction="spatial", pt.size=2.5, cols=Brain_clusters) + ylim(-7000, 7000) + xlim(-7000, 7000)
p <- p + labs(x = "Spatial Dim 1", y = "Spatial Dim 2")
ggsave(filename = "/local/", plot = p, width=11, height=7)
print(p)

p <- DimPlot(subset(brain3, subset = Sample == "SS200000953BR_D6"), reduction="spatial", pt.size=2.5, cols=Brain_clusters) + ylim(-7000, 7000) + xlim(-7000, 7000)
p <- p + labs(x = "Spatial Dim 1", y = "Spatial Dim 2")
ggsave(filename = "/local/", plot = p, width=11, height=7)
print(p)


p <- DimPlot(subset(brain3, subset = Sample == "SS200000953BR_E1"), reduction="spatial", pt.size=2.5, cols=Brain_clusters) + ylim(-7000, 7000) + xlim(-7000, 7000)
p <- p + labs(x = "Spatial Dim 1", y = "Spatial Dim 2")
ggsave(filename = "/local/", plot = p, width=11, height=7)
print(p)

saveRDS(brain3, file = "/local/")

# BRAIN4
brain4 <- readRDS(paste0("/local/"))
brain4$Sample

brain4_B6 <- subset(brain4, subset = Sample == "SS200000953BR_B6")
brain4_B6 <- transform_coordinates(brain4_B6, 210)

brain4_E2 <- subset(brain4, subset = Sample == "SS200000953BR_E2")
brain4_E2 <- transform_coordinates(brain4_E2, 90)

brain4_F3 <- subset(brain4, subset = Sample == "SS200000953BR_F3")
brain4_F3 <- transform_coordinates(brain4_F3, 0)


plot_cluster_id(seurat_object = brain4_B6, cluster_id = "2")
plot_cluster_id(seurat_object = brain4_E2, cluster_id = "24")
plot_cluster_id(seurat_object = brain4_F3, cluster_id = "6")

# 1: CA1 & CA3 (pyramidal layer): markers and anatomy fit
# 2: Midbrain: markers and anatomy fit
# 3: Midbrain: markers and anatomy fit
# 4: Midbrain: markers and anatomy fit
# 5: CA1 & CA3: markers and anatomy fit
# 6: White matter/Tissue border: markers fit, only borders
# 7: Cortical subplate: markers and anatomy fit
# 8: White matter/Tissue border: markers fit, only borders
# 9: Midbrain: markers and anatomy fit
# 10: Cortex layer I/II
# 11: Tissue border: no matching markers
# 12: White matter: markers and anatomy fit, also markers for substantia nigra
# 13: Midbrain: markers and anatomy fit
# 14: Cortex layer IV
# 15: Dentate gyrus: markers and anatomy fit
# 16: Midbrain: markers and anatomy fit
# 17: Midbrain: markers and anatomy fit
# 18: Cortex layer V: markers and anatomy fit
# 19: Cortical subplate + Cortex layer: split
# 20: Entorhinal area, few markers but anatomy fits
# 21: Hypothalamus: only one spot
# 22: Midbrain: markers and anatomy fit
# 23: CA1 & CA3: markers and anatomy fit
# 24: CA1 & CA3: matches anatomically, but more markers for Cortex layer IV
# 25: White matter: more markers for midbrain, but white matter makes more sense anatomically
# 26: Cortex layer III: more markers for other layers
# 27: Midbrain: markers and anatomy fit
# 28: Cortical subplate: markers fit, anatomy weird but could work
# 29: Stratum oriens: markers and anatomy fit
# 30: Retrospinal area: markers fit, anatomy unclear
# 31: CA1 & CA3

brain4 <- readRDS(paste0("/local/"))
DefaultAssay(brain4) <- "RNA"
Idents(brain4) <- brain4$seurat_clusters

cluster_map <- c("1" = "CA1 & CA3 (Pyramidal layer)", "2" = "Midbrain", "3" = "Midbrain",
                 "4" = "Midbrain", "5"="CA1 & CA3", "6" = "Tissue border",
                 "7" = "Cortical subplate", "8" = "Tissue border", "9" = "Midbrain",
                 "10" = "Cortex layer II", "11" = "Tissue border", "12_A" = "White matter", "12_B" = "Substantia nigra",
                 "13" = "Midbrain", "14" = "Cortex layer IV", "15" = "Dentate gyrus", 
                 "16" = "Midbrain", "17" = "Midbrain", "18" = "Cortex layer V", 
                 "19" = "Cortical subplate", "20" = "Entorhinal area", 
                 "21" = "Hypothalamus", "22" = "Midbrain", "23" = "CA1 & CA3", 
                 "24" = "CA1 & CA3", "25" = "White matter", 
                 "26" = "Cortex layer III", "27" = "Midbrain", "28" = "Cortical subplate", 
                 "29" = "Stratum oriens", "30" = "Retrospinal area", "31" = "CA1 & CA3")


samples <- unique(brain4$Sample)
rotations <- c(210, 90, 0)

for (sample in 1:length(samples)) {
  brain4_sub <- subset(brain4, subset = Sample == samples[[sample]])
  brain4_sub <- transform_coordinates(brain4_sub, rotations[[sample]], mirror_x = T)
  Idents(brain4_sub) <- brain4_sub$seurat_clusters
  brain4@reductions$spatial@cell.embeddings[Cells(brain4_sub), ] <- brain4_sub@reductions$spatial@cell.embeddings
}

# Split up cluster 12
cluster_subset <- subset(brain4, subset = seurat_clusters == "12")
spatial_coords <- Embeddings(cluster_subset, reduction = "spatial")
split_condition <- spatial_coords[, 2] > -1000 
new_clusters <- ifelse(split_condition, paste0("12", "_A"), paste0("12", "_B"))
brain4 <- AddMetaData(brain4, new_clusters, col.name = "seurat_clusters")

brain4$cluster_annotation <- plyr::mapvalues(brain4$seurat_clusters, names(cluster_map), cluster_map)
Idents(brain4) <- brain4$cluster_annotation
current_idents <- Idents(brain4)
sorted_idents <- sort(levels(current_idents))
new_idents <- factor(current_idents, levels = sorted_idents)
Idents(brain4) <- new_idents
DefaultAssay(brain4) <- "RNA"

p <- DimPlot(subset(brain4, subset = Sample == "SS200000953BR_B6"), reduction="spatial", pt.size=2.5, cols=Brain_clusters) + ylim(-7000, 7000) + xlim(-7000, 7000)
p <- p + labs(x = "Spatial Dim 1", y = "Spatial Dim 2")
ggsave(filename = "/local/", plot = p, width=11, height=7)
print(p)

p <- DimPlot(subset(brain4, subset = Sample == "SS200000953BR_E2"), reduction="spatial", pt.size=2.5, cols=Brain_clusters) + ylim(-7000, 7000) + xlim(-7000, 7000)
p <- p + labs(x = "Spatial Dim 1", y = "Spatial Dim 2")
ggsave(filename = "/local/", plot = p, width=11, height=7)
print(p)


p <- DimPlot(subset(brain4, subset = Sample == "SS200000953BR_F3"), reduction="spatial", pt.size=2.5, cols=Brain_clusters) + ylim(-7000, 7000) + xlim(-7000, 7000)
p <- p + labs(x = "Spatial Dim 1", y = "Spatial Dim 2")
ggsave(filename = "/local/", plot = p, width=11, height=7)
print(p)

saveRDS(brain4, file = "/local/")

# BRAIN5

brain5 <- readRDS(paste0("/local/"))
brain5$Sample

brain5_C1 <- subset(brain5, subset = Sample == "SS200000953BR_C1")
brain5_C1 <- transform_coordinates(brain5_C1, 180)

brain5_F2 <- subset(brain5, subset = Sample == "SS200000953BR_F2")
brain5_F2 <- transform_coordinates(brain5_F2, 90)

brain5_F5 <- subset(brain5, subset = Sample == "SS200000953BR_F5")
brain5_F5 <- transform_coordinates(brain5_F5, 90)

plot_cluster_id(seurat_object = brain5_C1, cluster_id = "20")
plot_cluster_id(seurat_object = brain5_F2, cluster_id = "14")
plot_cluster_id(seurat_object = brain5_F5, cluster_id = "2")

# 1: Midbrain/Pons
# 2: White matter: Markers and anatomy fit
# 3: Pons: Markers and anatomy fit
# 4: Outer cortical plate: markers and anatomy fit
# 5: Midbrain: could also be white matter
# 6: White matter: markers and anatomy fit
# 7: Midbrain: markers and anatomy fit
# 8: Tissue border: markers and anatomy fit
# 9: Midbrain: fits anatomically better than pons
# 10: Ventricle: marker and anatomy fit
# 11: Pons: marker and anatomy fit
# 12: Outer cortical plate: markers and anatomy fit
# 13: Tissue border: no markers but clear from anatomy
# 14: Entorhinal area: markers + anatomy fit
# 15: Midbrain: markers and anatomy fit
# 16: Tissue border: markers and anatomy fit
# 17: Entorhinal area: markers and anatomy fit
# 18: Cerebellum: markers and anatomy fit
# 19: Midbrain
# 20: Outer cortical plate: anatomy fits, only few markers
# 21: Outer cortical plate
# 22: Pons
# 23: Entorhinal
# 24: Outer cortical plate

brain5 <- readRDS(paste0("/local/"))
DefaultAssay(brain5) <- "RNA"
Idents(brain5) <- brain5$seurat_clusters

cluster_map <- c("1" = "Midbrain", "2" = "White matter", "3" = "Pons",
                 "4" = "Outer cortical plate", "5"="Midbrain", "6" = "White matter",
                 "7" = "Midbrain", "8" = "Tissue border", "9" = "Midbrain",
                 "10" = "Ventricle", "11" = "Pons", "12" = "Outer cortical plate", 
                 "13" = "Tissue border", "14" = "Entorhinal area", "15" = "Midbrain", 
                 "16" = "Tissue border", "17" = "Entorhinal area", "18" = "Cerebellum", 
                 "19" = "Midbrain", "20" = "Outer cortical plate", 
                 "21" = "Outer cortical plate", "22" = "Pons", "23" = "Entorhinal area", 
                 "24" = "Outer cortical plate")

samples <- unique(brain5$Sample)
rotations <- c(180, 90, 90)

for (sample in 1:length(samples)) {
  brain5_sub <- subset(brain5, subset = Sample == samples[[sample]])
  brain5_sub <- transform_coordinates(brain5_sub, rotations[[sample]], mirror_x = TRUE)
  Idents(brain5_sub) <- brain5_sub$seurat_clusters
  brain5@reductions$spatial@cell.embeddings[Cells(brain5_sub), ] <- brain5_sub@reductions$spatial@cell.embeddings
}

brain5$cluster_annotation <- plyr::mapvalues(brain5$seurat_clusters, names(cluster_map), cluster_map)
Idents(brain5) <- brain5$cluster_annotation
current_idents <- Idents(brain5)
sorted_idents <- sort(levels(current_idents))
new_idents <- factor(current_idents, levels = sorted_idents)
Idents(brain5) <- new_idents
DefaultAssay(brain5) <- "RNA"

p <- DimPlot(subset(brain5, subset = Sample == "SS200000953BR_C1"), reduction="spatial", pt.size=2.5, cols=Brain_clusters) + ylim(-7000, 7000) + xlim(-7000, 7000)
p <- p + labs(x = "Spatial Dim 1", y = "Spatial Dim 2")
ggsave(filename = "/local/", plot = p, width=11, height=7)
print(p)

p <- DimPlot(subset(brain5, subset = Sample == "SS200000953BR_F2"), reduction="spatial", pt.size=2.5, cols=Brain_clusters) + ylim(-7000, 7000) + xlim(-7000, 7000)
p <- p + labs(x = "Spatial Dim 1", y = "Spatial Dim 2")
ggsave(filename = "/local/", plot = p, width=11, height=7)
print(p)


p <- DimPlot(subset(brain5, subset = Sample == "SS200000953BR_F5"), reduction="spatial", pt.size=2.5, cols=Brain_clusters) + ylim(-7000, 7000) + xlim(-7000, 7000)
p <- p + labs(x = "Spatial Dim 1", y = "Spatial Dim 2")
ggsave(filename = "/local/", plot = p, width=11, height=7)
print(p)

saveRDS(brain5, file = "/local/")







# Compare with markers from https://www.cell.com/cell/pdf/S0092-8674(23)00805-X.pdf as second validation


hahn_markers <- read_excel("/local/", sheet = "10X Visium cluster marker genes")
clmarkers <- read.csv(paste0("/local/"))
colnames(hahn_markers) <- hahn_markers[1,]
hahn_markers <- hahn_markers[-1, ]
# Get unique cluster names
clusternames.hahn <- unique(hahn_markers$Cluster)
clusternames.stomics <- unique(clmarkers$cluster)

# Get top 100 markers for each cluster
top50_clmarkers <- get_top_markers(clmarkers, 100)
#top50_vis_markers <- get_top_markers(hahn_markers, 50)

# Initialize a matrix to store the overlap counts
overlap_matrix <- matrix(0, nrow = length(clusternames.stomics), ncol = length(clusternames.hahn))
rownames(overlap_matrix) <- clusternames.stomics
colnames(overlap_matrix) <- clusternames.hahn

# Calculate overlap for each pair of clusters
for (cluster_stomics_idx in 1:length(clusternames.stomics)) {
  cluster_stomics <- clusternames.stomics[[cluster_stomics_idx]]
  genes_stomics <- top50_clmarkers %>% filter(cluster == cluster_stomics) %>% pull(gene)
  
  for (cluster_vis_idx in 1:length(clusternames.hahn)) {
    cluster_vis = clusternames.hahn[[cluster_vis_idx]]
    genes_vis <- hahn_markers %>% filter(Cluster == cluster_vis) %>% pull(`Gene Symbol`)
    overlap_genes <- intersect(genes_stomics, genes_vis)
    overlap_count <- length(overlap_genes)
    overlap_matrix[cluster_stomics_idx, cluster_vis] <- overlap_count
  }
}
overlap_matrix
setHook("grid.newpage", function() pushViewport(viewport(x=1,y=1,width=0.9, height=0.9, name="vp", just=c("right","top"))), action="prepend")
pheatmap(overlap_matrix, cluster_rows = FALSE, cluster_cols = FALSE, 
                    display_numbers = TRUE, fontsize_number = 3, 
                    main = "Overlap of Markers Between Clusters - Brain1 vs Hahn et al.", 
                    cellwidth = 15, cellheight = 15)

