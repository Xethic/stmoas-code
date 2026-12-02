library(reticulate)
Sys.unsetenv("RETICULATE_PYTHON")
use_condaenv("seurat5", required=T)
library(Seurat)
library(tidyverse)
library(optparse)

option_list <- list(
    make_option(c("--tissue"), type="character", default="Lung",
                help="Specify the tissue type [default = %default]")
)

# Parse command-line arguments
opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

tissue <- opt$tissue

print(paste0("Converting seurat object to squidpy for tissue ", tissue))

in_dir <- "/local/"
out_dir <- "/local/"
seurat_obj <- readRDS(file = file.path(in_dir, paste0(tissue, "_cleaned_annotated_rev2.rds")))

expression_matrix <- GetAssayData(seurat_obj, assay = "Spatial", slot = "counts")


spatial_coords_list <- list()
for (image_name in names(seurat_obj@images)) {
  spatial_coords <- seurat_obj@images[[image_name]]@coordinates
  spatial_coords_list[[image_name]] <- spatial_coords
}
combined_spatial_coords <- do.call(rbind, spatial_coords_list)
metadata <- seurat_obj@meta.data

# Save the data to CSV files
write.csv(expression_matrix, file = file.path(out_dir, paste0(tissue, "_expression_matrix.csv")))
write.csv(combined_spatial_coords, file = file.path(out_dir, paste0(tissue, "_spatial_coords.csv")))
write.csv(metadata, file = file.path(out_dir, paste0(tissue, "_metadata.csv")))
