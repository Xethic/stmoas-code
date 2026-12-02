library(reticulate)
Sys.unsetenv("RETICULATE_PYTHON")
use_condaenv("seurat5", required=T)
library(Seurat)
library(ComplexHeatmap)
library(RColorBrewer)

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

OUTPUT_PATH <- "/local/"

brain1_cell <- readRDS(paste0("/local/"))
brain1_cell <- NormalizeData(brain1_cell, normalization.method = "LogNormalize", assay = "RNA")
brain1_cell <- ScaleData(object = brain1_cell, do.scale = TRUE, do.center = TRUE, scale.max = 10)

cluster_map <- c("1" = "Neurons", "2" = "Oligodendrocytes", "3" = "Neurons",
                 "4" = "Neurons", "5"="Neurons", "6" = "Astrocytes",
                 "7" = "Excitatory Neurons", "8" = "Thalamic Neurons", "9" = "Inhibitory Neurons",
                 "10" = "Hypothalamic Neurons", "11" = "Meningeal cells", "12" = " Magnocellular Neurons (Hypothalamus)", 
                 "13" = "Choroid Plexus Epithelial Cells")
brain1_cell$cluster_annotation <- plyr::mapvalues(brain1_cell$seurat_clusters, names(cluster_map), cluster_map)
Idents(brain1_cell) <- brain1_cell$cluster_annotation



top_markers <- list(
  "Neurons" = c("Nrgn", "Meg3", "Dlg2"),
  "Oligodendrocytes" = c("Plp1", "Mbp", "Apod"),
  "Astrocytes" = c("Apoe", "Cst3", "Slc1a2"),
  "Excitatory Neurons" = c("Snap25", "Calm1", "Calm2"),
  "Thalamic Neurons" = c("Kcnip4", "Pcp4", "Igsf5"),
  "Inhibitory Neurons" = c("Sst", "Npy", "Gad1"),
  "Hypothalamic Neurons" = c("Pmch", "Cartpt", "Hcrt"),
  "Meningeal Cells" = c("Ptgds", "Atp1a2", "Mgp"),
  "Magnocellular Neurons (Hypothalamus)" = c("Avp", "Oxt", "Resp18"),
  "Choroid Plexus Epithelial Cells" = c("Ttr", "Enpp2", "Igfbp2")
)

marker_expr_dotplot <- DotPlot(object = brain1_cell, features = top_markers, group.by = "cluster_annotation", cols = "Spectral") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), strip.text.x = element_blank(), axis.title.x = element_blank(), axis.title.y = element_blank())

ggsave("Brain1_cellbin_marker_expression_dotplot.pdf", plot = marker_expr_dotplot, device = "pdf", path = OUTPUT_PATH, width = 14, height=5, dpi = 300)


brain1_C2_start <- readRDS(paste0("/local/"))



samples <- list("brain1" = c("Young" = "SS200000838BL_C2", "Middle" = "SS200000953BR_D1", "Old" = "SS200000953BR_E4"),
                "brain2" = c("Young" = "SS200000838BL_C3", "Middle" = "SS200000953BR_D3", "Old" = "SS200000953BR_E6"),
                "brain3" = c("Young" = "SS200000953BR_B5", "Middle" = "SS200000953BR_E1", "Old" = "SS200000953BR_D6"),
                "brain4" = c("Young" = "SS200000953BR_B6", "Middle" = "SS200000953BR_E2", "Old" = "SS200000953BR_F3"),
                "brain5" = c("Young" = "SS200000953BR_C1", "Middle" = "SS200000953BR_F2", "Old" = "SS200000953BR_F5"))

rotations <- list("brain1" = c("Young" = 95, "Middle" = 270, "Old" = 90),
                "brain2" = c("Young" = 190, "Middle" = 270, "Old" = 65),
                "brain3" = c("Young" = 95, "Middle" = 90, "Old" = 90),
                "brain4" = c("Young" = 210, "Middle" = 90, "Old" = 0),
                "brain5" = c("Young" = 180, "Middle" = 90, "Old" = 90))

#genes <- c("Rbm3", "Egr1", "Neat1", "Sgk1", "Gfap", "C4b", "Lyz2", "Serpina3n", "Tyrobp", "C1qb", "C1qc", "C1qa", "Ctss", "Trem2", "B2m", "H2-K1", "H2-D1")
SpatialColors <- colorRampPalette(colors = rev(brewer.pal(n = 11, name = "Spectral")))
genes <- c("Trem2")
for (bregma in names(samples)) {
  for (age in names(samples[[bregma]])) {
    sample_name <- samples[[bregma]][[age]]
    sample_start <- readRDS(paste0("/local/", sample_name,".rds"))
    sample = CreateSeuratObject(sample_start@assays$Spatial@counts)
    sample@reductions$spatial = sample_start@reductions$spatial
    sample <- NormalizeData(sample, normalization.method = "LogNormalize", assay = "RNA")
    mirror <- sample_name != "SS200000953BR_B5"
    sample <- transform_coordinates(sample = sample, degree = rotations[[bregma]][[age]], mirror_x = mirror)
    for (gene in genes) {
      gene_expression <- GetAssayData(sample, assay = "RNA")[gene, ]
      sample$expression <- gene_expression

      sample$plot_size <- ifelse(
        sample$expression > 0,   
        0.3, 
        0.05   
      )
      coords <- sample@reductions$spatial@cell.embeddings
      df <- data.frame(
        x = coords[,1],
        y = coords[,2],
        expression = sample$expression,
        plot_size = sample$plot_size
      )
      gene_spatial <- ggplot(df, aes(x = x, y = y)) +
        geom_point(aes(color = expression, size = plot_size)) +
        scale_color_gradientn(colours = c("grey95", SpatialColors(100)), limits = c(0, 6)) +
        scale_size_continuous(range = c(0.1, 1.5)) +
        labs(x = "Spatial Dim 1", y = "Spatial Dim 2") +
        ylim(-7000, 7000) +
        xlim(-7000, 7000) +
        theme_minimal() +
        theme(
          panel.grid = element_blank(),     # Remove gridlines
          axis.line = element_line(),       # Add axis lines
          axis.ticks = element_line()       # Add axis ticks
        ) +
        guides(size = "none")
      
      ggsave(paste0(gene, "_", age, "_", bregma, "spatial_expression_bin20.pdf"), plot = gene_spatial, device = "pdf", path = OUTPUT_PATH, width = 12, height=10, dpi = 300)
      
    }
    
  }
}
FeaturePlot(sample, features = c("expression"), pt.size = sample$plot_size, reduction = "spatial")
sample$plot_size

sum(is.na(sample$plot_size))


gene_spatial


