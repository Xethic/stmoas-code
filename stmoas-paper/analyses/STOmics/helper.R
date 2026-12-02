library(reticulate)
Sys.unsetenv("RETICULATE_PYTHON")
use_condaenv("seurat5", required=T)
library(Seurat)
library(patchwork)
library(REdaS) 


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
  DimPlot(seurat_object, cols = cluster_colors, reduction="spatial", pt.size=0.1)
}