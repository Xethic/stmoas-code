require(pbapply)
require(future)
require(Seurat)
require(harmony)
require(tidyverse)

run_SCT_integration <- function(seurat_objs, reduction="cca",
                                nfeatures=3000, reference=NULL, dims=1:30,
                                k.anchor=5, cl=NULL) {
  features <- SelectIntegrationFeatures(object.list = seurat_objs,
                                        nfeatures = nfeatures,
                                        fvf.nfeatures=nfeatures, verbose=T)
  seurat_objs <- PrepSCTIntegration(object.list = seurat_objs,
                                    anchor.features = features, verbose=T)
  ### Apply PCA on each sample before running fast rPCA workflow
  if (reduction == "rpca") {
    print("Running PCA on each sample...")
    seurat_objs <- pbapply(seurat_objs, RunPCA, features=features, verbose=T, cl=cl)
  }
  anchors <- FindIntegrationAnchors(object.list = seurat_objs, reference=reference,
                                    anchor.features = features, normalization.method = "SCT",
                                    reduction = reduction, dims = dims, k.anchor = k.anchor,
                                    verbose=T)
  combined_seurat <- IntegrateData(anchorset = anchors, normalization.method = "SCT",
                                dims = dims, verbose=T)
  return(combined_seurat)
}

OUTPUT_PATH = ifelse(exists("OUTPUT_PATH"), OUTPUT_PATH, ".")
run_harmony_integration <- function(seurat_objs, out_dir = OUTPUT_PATH, feature = "orig.ident", suffix = "Brain") {
  merged_seurat <- merge(seurat_objs[[1]], y = seurat_objs[2:length(seurat_objs)], merge.data = T, project = "MergedSamples")
  DefaultAssay(merged_seurat) <- "Spatial"
  # Remove spots without UMI, as log_umi will otherwise have (unsupported NAs/Infs)
  print("Merging")
  merged_seurat <- subset(merged_seurat, nCount_Spatial>0)
  print("Processing")
  merged_seurat <- merged_seurat %>%
    # Perform scaling + PCA
    SCTransform(assay = "Spatial", ncells = 3000) %>%
    RunPCA(assay = "SCT", npcs = 50)
  
  # Run Harmony integration
  # Integrate the Seurat objects using Harmony
  DefaultAssay(merged_seurat) <- "SCT"
  print("Integrating")
  harmony_integrated <- RunHarmony(
    merged_seurat,
    assay.use = "SCT",
    group.by.vars = "orig.ident", # group.by.vars specifies the metadata variable used to group the data
    #theta = 3 # theta controls the strength of batch correction
  )
  # Perform UMAP for visualization
  harmony_integrated <- RunUMAP(harmony_integrated, reduction = "harmony", dims = 1:40, assay = "SCT")
  # Visualize the integrated data with UMAP
  # DimPlot(merged_seurat, group.by = "orig.ident", pt.size = 0.5, label = TRUE)
  harmony_integrated <- FindNeighbors(object = harmony_integrated, reduction = "harmony")
  harmony_integrated <- FindClusters(harmony_integrated)

  # Extract coordinates + labels, plot faceted
  coord_df <- as_tibble(harmony_integrated@reductions$umap@cell.embeddings) %>%
    dplyr::mutate(Sample = harmony_integrated@meta.data[[feature]])
  p_facet <- coord_df %>%
    # TODO: Rename color label
    ggplot(aes(x = UMAP_1, y = UMAP_2, color = Sample)) +
    geom_point(size = 0.2) +
    # facet_grid(Tissue ~ .) +
    theme_classic()
  
  ggsave(file.path(out_dir, paste0("UMAP_integrated_facet_", suffix, ".png")), plot = p_facet,
         width = 8, height = 7)
  
  return(harmony_integrated)
}
