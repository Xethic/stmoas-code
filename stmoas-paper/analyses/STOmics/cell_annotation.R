library(reticulate)
Sys.unsetenv("RETICULATE_PYTHON")
use_condaenv("seurat5", required=T)
library(Seurat)
library(ComplexHeatmap)
library(RColorBrewer)
library(scCustomize)
install.packages("Cairo")
source("helpers/colors.R")


brain1_cell <- readRDS(paste0("/local/"))
brain1_cell <- NormalizeData(brain1_cell, normalization.method = "LogNormalize", assay = "RNA")
brain1_cell_sub <- subset(brain1_cell, subset = Sample == "SS200000953BR_E4")
brain1_cell <- ScaleData(object = brain1_cell, do.scale = TRUE, do.center = TRUE, scale.max = 10)

plot_cluster_id <- function (seurat_object, cluster_id) {
  cluster_of_interest <- cluster_id
  clusters <- Idents(seurat_object)
  cluster_colors <- rep("grey", length(unique(clusters)))
  names(cluster_colors) <- levels(clusters)
  cluster_colors[as.character(cluster_of_interest)] <- "blue"
  p <- DimPlot(seurat_object, cols = cluster_colors, reduction="spatial", pt.size=1)
  return(p)
}

brain1_cell_sub <- transform_coordinates(brain1_cell_sub, 90)

for (cluster in 1:12) {
  p <- plot_cluster_id(brain1_cell_sub, cluster)
  ggsave(paste0("/local/", cluster, ".png"), width=10, height=10)
}


# 1: Neurons
# 2: Oligodendrocytes
# 3: Neurons
# 4: Neurons
# 5: Neurons (maybe development?)
# 6: Astrocytes
# 7: Excitatory Neurons
# 8: Thalamic Neurons
# 9: Inhibitory (GABAergic) Interneurons
# 10: Hypothalamic Neurons
# 11: Meningeal cells
# 12: Magnocellular Neurons (Hypothalamus)
# 13: Choroid Plexus Epithelial Cell

cluster_map <- c("1" = "Neurons", "2" = "Oligodendrocytes", "3" = "Neurons",
                 "4" = "Neurons", "5"="Neurons", "6" = "Astrocytes",
                 "7" = "Excitatory Neurons", "8" = "Thalamic Neurons", "9" = "Inhibitory Neurons",
                 "10" = "Hypothalamic Neurons", "11" = "Meningeal cells", "12" = " Magnocellular Neurons (Hypothalamus)", 
                 "13" = "Choroid Plexus Epithelial Cells")
brain1_cell$cluster_annotation <- plyr::mapvalues(brain1_cell$seurat_clusters, names(cluster_map), cluster_map)
Idents(brain1_cell) <- brain1_cell$cluster_annotation
saveRDS(brain1_cell, file = "/local/")


neuron_markers <- FindMarkers(brain1_cell, assay="RNA", ident.1="Neurons", slot="data", logfc.threshold=logfc.threshold, test.use="MAST", min.pct=0.1, verbose=T, only.pos=T, random.seed=42, latent.vars=c("Sample"), return.thresh = 0.01, densify=F)

neuron_markers

  
  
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


  
dotplot <- DotPlot(object = brain1_cell, features = top_markers, group.by = "cluster_annotation", cols = "Spectral") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), strip.text.x = element_blank(), axis.title.x = element_blank(), axis.title.y = element_blank())




# Remove x-axis labels (column labels)
DotPlot_scCustom(object = brain1_cell, features = top_markers, group.by = "cluster_annotation", cols = "Spectral", remove_axis_titles=TRUE)



brain1_cell$Age <- factor(brain1_cell$Age, levels = c("Young", "Middle", "Old"))
brain1_cell <- NormalizeData(brain1_cell, normalization.method = "LogNormalize", assay = "RNA")
glia_sub <- subset(brain1_cell, subset = cluster_annotation %in% c("Oligodendrocytes", "Astrocytes"))
vln_plot <- VlnPlot(glia_sub, 
                    features = "C4b", 
                    assay = "RNA", 
                    group.by = "cluster_annotation", 
                    split.by = "Age",
                    cols = Brain_clusters,
                    ncol = 2)
vln_plot

vln_plot <- VlnPlot(glia_sub, 
                    features = "Serpina3n", 
                    assay = "RNA", 
                    group.by = "cluster_annotation", 
                    split.by = "Age",
                    cols = Brain_clusters,
                    ncol = 2)

vln_plot <- VlnPlot(glia_sub, 
                    features = "H2-D1", 
                    assay = "RNA", 
                    group.by = "cluster_annotation", 
                    split.by = "Age",
                    cols = Brain_clusters,
                    ncol = 2)

vln_plot <- VlnPlot(glia_sub, 
                    features = "H2-K1", 
                    assay = "RNA", 
                    group.by = "cluster_annotation", 
                    split.by = "Age",
                    cols = Brain_clusters,
                    ncol = 2)

vln_plot <- VlnPlot(glia_sub, 
                    features = "B2m", 
                    assay = "RNA", 
                    group.by = "cluster_annotation", 
                    split.by = "Age",
                    cols = Brain_clusters,
                    ncol = 2)
vln_plot

FeaturePlot(brain1_cell_sub, "B2m", reduction = "spatial", pt.size = 0.5)

unique(brain1_cell$Age)

brain1_cell_sub <- subset(brain1_cell, subset = Sample == "SS200000953BR_E4")
brain1_cell_sub <- transform_coordinates(brain1_cell_sub, 90)
FeaturePlot(brain1_cell_sub, "C4b", reduction = "spatial", pt.size = 0.5)

dom_signature <- list(c("C4b", "Serpina3n", "H2-D1", "B2m", "H2-K1", "Klk6", "Cd63", "Il33", "Cd9"))
dom_signature <- list(c("C4b", "Serpina3n"))
brain1_cell_sub <- AddModuleScore(
  brain1_cell_sub,
  dom_signature,
  name = "DOM_features",
)
umap_signature_plot <- FeaturePlot(
  object = brain1_cell_sub,
  features = "DOM_features1",  # Ensure this matches the exact name of your calculated signature
  reduction = "spatial",           # Specify that you want to plot on UMAP
  cols = c("lightgrey", "blue"), # Adjust the color gradient for low to high expression
  pt.size = 0.5                 # Adjusts the size of the points on the plot
)
umap_signature_plot

signature_summary <- brain1_cell_sub@meta.data %>%
  group_by(cluster_annotation) %>%  # Group by cell type
  summarise(avg_signature = mean(DOM_features1, na.rm = TRUE),   # Average of the signature
            sd_signature = sd(DOM_features1, na.rm = TRUE),     # Standard deviation
            count = n())

signature_summary


ggplot(signature_summary, aes(x = reorder(cluster_annotation, avg_signature), y = avg_signature)) +
  geom_bar(stat = "identity", fill = "skyblue") +
  geom_errorbar(aes(ymin = avg_signature - sd_signature, ymax = avg_signature + sd_signature), 
                width = 0.2, color = "red") +
  coord_flip() +  # Flip the plot to make it horizontal
  labs(title = "Average Signature by Cell Type",
       x = "Cell Type",
       y = "Average Signature") +
  theme_minimal()

ggplot(brain1_cell_sub@meta.data, aes(x = cluster_annotation, y = DOM_features1)) +
  geom_boxplot(fill = "lightblue") +
  theme_minimal() +
  labs(title = "Comparison of DOM Signature Across Cell Types",
       x = "Cell Type",
       y = "DOM Signature Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

oligo_threshold
oligo_threshold <- mean(brain1_cell_sub$DOM_features1[brain1_cell_sub$cluster_annotation == "Oligodendrocytes"], na.rm = TRUE) +
  sd(brain1_cell_sub$DOM_features1[brain1_cell_sub$cluster_annotation == "Oligodendrocytes"], na.rm = TRUE)

astro_threshold <- mean(brain1_cell_sub$DOM_features1[brain1_cell_sub$cluster_annotation == "Astrocytes"], na.rm = TRUE) +
  sd(brain1_cell_sub$DOM_features1[brain1_cell_sub$cluster_annotation == "Astrocytes"], na.rm = TRUE)

brain1_cell_sub$oligo_outlier <- ifelse(brain1_cell_sub$cluster_annotation == "Oligodendrocytes" & brain1_cell_sub$DOM_features1 > oligo_threshold, "Oligo_Outlier", "Non_Outlier")
brain1_cell_sub$astro_outlier <- ifelse(brain1_cell_sub$cluster_annotation == "Astrocytes" & brain1_cell_sub$DOM_features1 > astro_threshold, "Astro_Outlier", "Non_Outlier")
brain1_cell_sub$outlier_status <- ifelse(brain1_cell_sub$oligo_outlier == "Oligo_Outlier", "Oligo_Outlier",
                                         ifelse(brain1_cell_sub$astro_outlier == "Astro_Outlier", "Astro_Outlier", "Non_Outlier"))
outlier_colors <- c("Oligo_Outlier" = "red", "Astro_Outlier" = "blue", "Non_Outlier" = "grey")

# Plot outliers on the spatial tissue map
spatial_outliers_plot <- DimPlot(
  object = brain1_cell_sub,
  reduction = "spatial",
  group.by = "outlier_status",  # Group cells by the outlier status column
  cols = outlier_colors,        # Use the defined colors for each category
  #pt.size = 1.5          # Adjust the size of points in the plot
)


spatial_outliers_plot

brain1_cell_sub$cluster_annotation


astro_outlier <- subset(brain1_cell_sub, subset = astro_outlier == "Astro_Outlier")


# Check if astrocytes with c4b+serpina3n+ signature are really astrocytes
meta_data <- astro_outlier@meta.data
meta_data$Apoe_expression <- FetchData(astro_outlier, vars = "Apoe")[, 1]
scatter_plot <- ggplot(meta_data, aes(x = DOM_features1, y = Apoe_expression)) +
  geom_point(alpha = 0.6, color = "blue") +
  theme_minimal() +
  labs(title = "DOM Signature vs APOE Expression",
       x = "DOM Signature Score",
       y = "APOE Expression") +
  theme(plot.title = element_text(hjust = 0.5))

# Display the scatter plot
print(scatter_plot)
meta_data$DOM_features1

meta_data$Apoe_expression



















###### Figure 4 last panel

# Stereo-seq 
brain1_cell_sub$Sample
brain1_cell_sub <- subset(brain1_cell, subset = Sample == "SS200000838BL_C2")
#brain1_cell_sub <- subset(brain1_cell, subset = Sample == "SS200000953BR_E4")
#brain1_cell_sub <- transform_coordinates(brain1_cell_sub, 90, mirror_x = T)

# Oligodendrocytes
oligos <- subset(brain1_cell_sub, idents = "Oligodendrocytes") 
oligos 
C4b_expression <- GetAssayData(oligos, assay = "RNA")["C4b", ]
Serpina3a_expression <- GetAssayData(oligos, assay = "RNA", slot = "data")["Serpina3n", ]

oligos$expression_score
oligos$expression_score <- C4b_expression * Serpina3a_expression

young_oligos <- oligos
old_oligos <- oligos

expression_data <- data.frame(
  expression_score = c(old_oligos$expression_score, young_oligos$expression_score),
  group = c(rep("Old", length(old_oligos$expression_score)), rep("Young", length(young_oligos$expression_score)))
)

expression_data$group <- factor(expression_data$group, levels = c("Young", "Old"))

p <- ggplot(expression_data, aes(x = group, y = expression_score, fill = group)) +
  geom_violin(trim = TRUE, draw_quantiles = NULL) +
  geom_jitter(width = 0.2, alpha = 0.6) +
  labs(x = "Group (Oligodendrocytes only)", y = "C4b x Serpina3n") +
  scale_fill_manual(values = c("Young" = "#F4E8C7", "Old" = "#84551F")) +
  theme_minimal() 
p
ggsave("/local/", plot = p, dpi = 300, height = 4, width = 4)

brain1_cell_sub$expression_score <- 0
brain1_cell_sub$expression_score[Cells(old_oligos)] <- old_oligos$expression_score

SpatialColors <- colorRampPalette(colors = rev(brewer.pal(n = 11, name = "Spectral")))

# Create a custom color vector
brain1_cell_sub$plot_color <- ifelse(
  Cells(brain1_cell_sub) %in% Cells(old_oligos),   # Condition for oligos
  as.numeric(cut(brain1_cell_sub$expression_score, breaks = 100)),  # Create breaks for colors
  NA  # Non-oligos will have NA
)

brain1_cell_sub$plot_size <- ifelse(
  Cells(brain1_cell_sub) %in% Cells(old_oligos) & brain1_cell_sub$expression_score > 0,   # Oligos with expression > 0 get a larger size
  2,  # Size for oligos with expression > 0
  0.2   # Size for non-oligos and oligos with expression = 0
)

brain1_cell_sub$plot_size

p <- FeaturePlot(brain1_cell_sub, features = c("expression_score"), pt.size = brain1_cell_sub$plot_size, reduction = "spatial") + 
  scale_color_gradientn(colours = c("lightgrey", SpatialColors(100)),  limits = c(0, 20)) + 
  labs(color = "C4b x Serpina3a", title = "") +
  theme(
    legend.position = "top",   # Move legend to the top
    legend.title.align = 0.5,  # Center align legend title
    legend.justification = "center"  # Center justification for better appearance
  )
p
ggsave("/local/", plot = p, dpi = 300, height = 8, width = 8)


# Astrocytes
astros <- subset(brain1_cell_sub, idents = "Astrocytes") 
C4b_expression <- GetAssayData(astros, assay = "RNA")["C4b", ]
Serpina3a_expression <- GetAssayData(astros, assay = "RNA", slot = "data")["Serpina3n", ]
astros$expression_score <- C4b_expression * Serpina3a_expression

young_astros <- astros
old_astros <- astros

expression_data <- data.frame(
  expression_score = c(old_astros$expression_score, young_astros$expression_score),
  group = c(rep("Old", length(old_astros$expression_score)), rep("Young", length(young_astros$expression_score)))
)
expression_data$group <- factor(expression_data$group, levels = c("Young", "Old"))

p <- ggplot(expression_data, aes(x = group, y = expression_score, fill = group)) +
  geom_violin(trim = TRUE, draw_quantiles = c(0.25, 0.5, 0.75)) +
  geom_jitter(width = 0.2, alpha = 0.6) +
  labs(x = "Group (Oligodendrocytes only)", y = "C4b x Serpina3n") +
  scale_fill_manual(values = c("Young" = "#F4E8C7", "Old" = "#84551F")) +
  theme_minimal() 
p
ggsave("/local/", plot = p, dpi = 300, height = 4, width = 4)

# Make important cells larger
brain1_cell_sub$expression_score <- 0
brain1_cell_sub$expression_score[Cells(old_astros)] <- old_astros$expression_score
brain1_cell_sub$plot_color <- ifelse(
  Cells(brain1_cell_sub) %in% Cells(old_astros),   # Condition for oligos
  as.numeric(cut(brain1_cell_sub$expression_score, breaks = 100)),  # Create breaks for colors
  NA  # Non-oligos will have NA
)
brain1_cell_sub$plot_size <- ifelse(
  Cells(brain1_cell_sub) %in% Cells(old_astros) & brain1_cell_sub$expression_score > 0,   # Oligos with expression > 0 get a larger size
  2,  # Size for oligos with expression > 0
  0.2   # Size for non-oligos and oligos with expression = 0
)

p <- FeaturePlot(brain1_cell_sub, features = c("expression_score"), pt.size = brain1_cell_sub$plot_size, reduction = "spatial") + 
  scale_color_gradientn(colours = c("lightgrey", SpatialColors(100)),  limits = c(0, 20)) + 
  labs(color = "C4b x Serpina3a", title = "") +
  theme(
    legend.position = "top",   # Move legend to the top
    legend.title.align = 0.5,  # Center align legend title
    legend.justification = "center"  # Center justification for better appearance
  )
ggsave("/local/", plot = p, dpi = 300, height = 8, width = 8)



brain1_cell_sub$plot_size








# Combine the B2m status with existing C4b and Serpina3n status for further classification if needed


# Assign colors to each group

# Assign cell type colors to the brain1_cell_sub dataset
brain1_cell_sub$cell_type_color <- "Other"
brain1_cell_sub$cell_type_color[Cells(astrocytes)] <- astrocytes$C4b_Serpina3n_status

# Generate the spatial plot
spatial_plot <- DimPlot(brain1_cell_sub, reduction = "spatial", group.by = "cell_type_color", cols = astrocyte_colors)
spatial_plot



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

brain1_cell$cluster_annotation











### Cell-type based analysis C4b, Serpina3a ###


get_expression_data <- function(seurat_sample, signature, cohort="aging") {
  #print(unique(seurat_sample$Age))
  print(cohort)
  print(signature)
  signature <- list(signature)
  seurat_sample <- AddModuleScore(
    seurat_sample,
    signature,
    name = "signature",
  )
  
  threshold <- quantile(seurat_sample$signature1, 0.95, na.rm = TRUE)
  signature_enriched_spots <- subset(seurat_sample, subset = signature1 > threshold)
  
  if (cohort == "infection") {
    C4b_expression <- GetAssayData(signature_enriched_spots, assay = "Spatial")["mm39-C4b", ]
    Serpina3a_expression <- GetAssayData(signature_enriched_spots, assay = "Spatial", slot = "data")["mm39-Serpina3n", ]
  } else {
    C4b_expression <- GetAssayData(signature_enriched_spots, assay = "Spatial")["C4b", ]
    Serpina3a_expression <- GetAssayData(signature_enriched_spots, assay = "Spatial", slot = "data")["Serpina3n", ]
  }
  
  signature_enriched_spots$expression_score <- C4b_expression * Serpina3a_expression
  return(signature_enriched_spots)
}

# Visium Aging 
brain1_visium <- readRDS(paste0("/local/"))
brain1_visium_young <- subset(brain1_visium, subset = Age == "17")
brain1_visium_old <- subset(brain1_visium, subset = Age == "112")

# Oligos
oligo_signature <- c("Plp1", "Mbp", "Apod")
young_oligo_enriched_spots <- get_expression_data(seurat_sample = brain1_visium_young, signature = oligo_signature)
old_oligo_enriched_spots <- get_expression_data(seurat_sample = brain1_visium_old, signature = oligo_signature)

expression_data <- data.frame(
  expression_score = c(old_oligo_enriched_spots$expression_score, young_oligo_enriched_spots$expression_score),
  group = c(rep("Old", length(old_oligo_enriched_spots$expression_score)), rep("Young", length(young_oligo_enriched_spots$expression_score)))
)
expression_data$group <- factor(expression_data$group, levels = c("Young", "Old"))
p <- ggplot(expression_data, aes(x = group, y = expression_score, fill = group)) +
  geom_violin(trim = TRUE, draw_quantiles = c(0.25, 0.5, 0.75)) +
  geom_jitter(width = 0.2, alpha = 0.6) +
  labs(x = "Group (Oligodendrocyte-enriched spots only)", y = "C4b x Serpina3n") +
  scale_fill_manual(values = c("Young" = "#F4E8C7", "Old" = "#84551F")) +
  theme_minimal() 
ggsave("/local/", plot = p, dpi = 300, height = 4, width = 4)
p <- SpatialFeaturePlot(subset(old_oligo_enriched_spots, subset = Sample == "AGE_6_112_Brain1_GEX24_A1"), features=c("expression_score"), image.alpha=0.2, pt.size.factor = 3.0) + 
  scale_fill_gradientn(limits=c(0, 5), colours=SpatialColors(n=100)) +
  labs(fill = "C4b x Serpina3a")
ggsave("/local/", plot = p, dpi = 300, height = 8, width = 8)

# Astros
astro_signature <- c("Apoe", "Cst3", "Slc1a2")
young_astro_enriched_spots <- get_expression_data(seurat_sample = brain1_visium_young, signature = astro_signature)
old_astro_enriched_spots <- get_expression_data(seurat_sample = brain1_visium_old, signature = astro_signature)

expression_data <- data.frame(
  expression_score = c(old_astro_enriched_spots$expression_score, young_astro_enriched_spots$expression_score),
  group = c(rep("Old", length(old_astro_enriched_spots$expression_score)), rep("Young", length(young_astro_enriched_spots$expression_score)))
)
expression_data$group <- factor(expression_data$group, levels = c("Young", "Old"))
p <- ggplot(expression_data, aes(x = group, y = expression_score, fill = group)) +
  geom_violin(trim = TRUE, draw_quantiles = c(0.25, 0.5, 0.75)) +
  geom_jitter(width = 0.2, alpha = 0.6) +
  labs(x = "Group (Astrocyte-enriched spots only)", y = "C4b x Serpina3n") +
  scale_fill_manual(values = c("Young" = "#F4E8C7", "Old" = "#84551F")) +
  theme_minimal() 
ggsave("/local/", plot = p, dpi = 300, height = 4, width = 4)
p <- SpatialFeaturePlot(subset(old_astro_enriched_spots, subset = Sample == "AGE_6_112_Brain1_GEX24_A1"), features=c("expression_score"), image.alpha=0.2, pt.size.factor = 3.0) + 
  scale_fill_gradientn(limits=c(0, 5), colours=SpatialColors(n=100)) +
  labs(fill = "C4b x Serpina3a")
ggsave("/local/", plot = p, dpi = 300, height = 8, width = 8)



# Visium Infection

brain1_visium <- readRDS(paste0("/local/spatial_infection_mouse_spaceranger/results/integrated_seurat/filtered/Brain_cleaned_annotated_rev2.rds"))
brain1_visium_ctrl <- subset(brain1_visium, subset = Group == "ctrl")
brain1_visium_day6 <- subset(brain1_visium, subset = Group == "day6")

# Oligo
oligo_signature <- c("mm39-Plp1", "mm39-Mbp", "mm39-Apod")
ctrl_oligo_enriched_spots <- get_expression_data(seurat_sample = brain1_visium_ctrl, signature = oligo_signature, cohort = "infection")
day6_oligo_enriched_spots <- get_expression_data(seurat_sample = brain1_visium_day6, signature = oligo_signature, cohort = "infection")

expression_data <- data.frame(
  expression_score = c(day6_oligo_enriched_spots$expression_score, ctrl_oligo_enriched_spots$expression_score),
  group = c(rep("Day 6", length(day6_oligo_enriched_spots$expression_score)), rep("Control", length(ctrl_oligo_enriched_spots$expression_score)))
)
p <- ggplot(expression_data, aes(x = group, y = expression_score, fill = group)) +
  geom_violin(trim = TRUE, draw_quantiles = c(0.25, 0.5, 0.75)) +
  geom_jitter(width = 0.2, alpha = 0.6) +
  labs(x = "Group (Oligodendrocyte-enriched spots only)", y = "C4b x Serpina3n") +
  scale_fill_manual(values = c("Control" = "#71B1AB", "Day 6" = "#125248")) +
  theme_minimal() 
p
ggsave("/local/", plot = p, dpi = 300, height = 4, width = 4)
p <- SpatialFeaturePlot(subset(day6_oligo_enriched_spots, subset = Sample == "INF_H299_M_Day6_Brain_GEX53_B1"), features=c("expression_score"), image.alpha=0.2, pt.size.factor = 3.0) + 
  scale_fill_gradientn(limits=c(0, 5), colours=SpatialColors(n=100)) +
  labs(fill = "C4b x Serpina3a")
ggsave("/local/", plot = p, dpi = 300, height = 8, width = 8)

# Astro 
astro_signature <- c("mm39-Apoe", "mm39-Cst3", "mm39-Slc1a2")
ctrl_astro_enriched_spots <- get_expression_data(seurat_sample = brain1_visium_ctrl, signature = astro_signature, cohort = "infection")
day6_astro_enriched_spots <- get_expression_data(seurat_sample = brain1_visium_day6, signature = astro_signature, cohort = "infection")

expression_data <- data.frame(
  expression_score = c(day6_astro_enriched_spots$expression_score, ctrl_astro_enriched_spots$expression_score),
  group = c(rep("Day 6", length(day6_astro_enriched_spots$expression_score)), rep("Control", length(ctrl_astro_enriched_spots$expression_score)))
)
p <- ggplot(expression_data, aes(x = group, y = expression_score, fill = group)) +
  geom_violin(trim = TRUE, draw_quantiles = c(0.25, 0.5, 0.75)) +
  geom_jitter(width = 0.2, alpha = 0.6) +
  labs(x = "Group (Astrocyte-enriched spots only)", y = "C4b x Serpina3n") +
  scale_fill_manual(values = c("Control" = "#71B1AB", "Day 6" = "#125248")) +
  theme_minimal() 
ggsave("/local/", plot = p, dpi = 300, height = 4, width = 4)
p <- SpatialFeaturePlot(subset(day6_astro_enriched_spots, subset = Sample == "INF_H299_M_Day6_Brain_GEX53_B1"), features=c("expression_score"), image.alpha=0.2, pt.size.factor = 3.0) + 
  scale_fill_gradientn(limits=c(0, 5), colours=SpatialColors(n=100)) +
  labs(fill = "C4b x Serpina3a")
ggsave("/local/", plot = p, dpi = 300, height = 8, width = 8)


# Stereo-seq Aging
brain1_cell_young <- subset(brain1_cell, subset = Sample == "SS200000838BL_C2")
brain1_cell_old <- subset(brain1_cell, subset = Sample == "SS200000953BR_E4")
brain1_cell_old <- transform_coordinates(brain1_cell_old, 90, mirror_x = T)

# Oligodendrocytes
young_oligos <- subset(brain1_cell_young, idents = "Oligodendrocytes") 
C4b_expression <- GetAssayData(young_oligos, assay = "RNA")["C4b", ]
Serpina3a_expression <- GetAssayData(young_oligos, assay = "RNA", slot = "data")["Serpina3n", ]
young_oligos$expression_score <- C4b_expression * Serpina3a_expression

old_oligos <- subset(brain1_cell_old, idents = "Oligodendrocytes") 
C4b_expression <- GetAssayData(old_oligos, assay = "RNA")["C4b", ]
Serpina3a_expression <- GetAssayData(old_oligos, assay = "RNA", slot = "data")["Serpina3n", ]
old_oligos$expression_score <- C4b_expression * Serpina3a_expression

expression_data <- data.frame(
  expression_score = c(old_oligos$expression_score, young_oligos$expression_score),
  group = c(rep("Old", length(old_oligos$expression_score)), rep("Young", length(young_oligos$expression_score)))
)
expression_data$group <- factor(expression_data$group, levels = c("Young", "Old"))
p <- ggplot(expression_data, aes(x = group, y = expression_score, fill = group)) +
  geom_violin(trim = TRUE, draw_quantiles = NULL) +
  geom_jitter(width = 0.2, alpha = 0.6) +
  labs(x = "Group (Oligodendrocytes only)", y = "C4b x Serpina3n") +
  scale_fill_manual(values = c("Young" = "#F4E8C7", "Old" = "#84551F")) +
  theme_minimal() 
ggsave("/local/", plot = p, dpi = 300, height = 4, width = 4)

brain1_cell_old$expression_score <- 0
brain1_cell_old$expression_score[Cells(old_oligos)] <- old_oligos$expression_score
brain1_cell_old$plot_color <- ifelse(
  Cells(brain1_cell_old) %in% Cells(old_oligos),   # Condition for oligos
  as.numeric(cut(brain1_cell_old$expression_score, breaks = 100)),  # Create breaks for colors
  NA  # Non-oligos will have NA
)

brain1_cell_old$plot_size <- ifelse(
  Cells(brain1_cell_old) %in% Cells(old_oligos) & brain1_cell_old$expression_score > 0,   # Oligos with expression > 0 get a larger size
  2,  # Size for oligos with expression > 0
  0.2   # Size for non-oligos and oligos with expression = 0
)

p <- FeaturePlot(brain1_cell_old, features = c("expression_score"), pt.size = brain1_cell_old$plot_size, reduction = "spatial") + 
  scale_color_gradientn(colours = c("lightgrey", SpatialColors(100)),  limits = c(0, 20)) + 
  labs(color = "C4b x Serpina3a", title = "") +
  theme(
    legend.position = "top",   # Move legend to the top
    legend.title.align = 0.5,  # Center align legend title
    legend.justification = "center"  # Center justification for better appearance
  )
ggsave("/local/", plot = p, dpi = 300, height = 8, width = 8)

# Astrocytes
young_astros <- subset(brain1_cell_young, idents = "Astrocytes") 
C4b_expression <- GetAssayData(young_astros, assay = "RNA")["C4b", ]
Serpina3a_expression <- GetAssayData(young_astros, assay = "RNA", slot = "data")["Serpina3n", ]
young_astros$expression_score <- C4b_expression * Serpina3a_expression

old_astros <- subset(brain1_cell_old, idents = "Astrocytes") 
C4b_expression <- GetAssayData(old_astros, assay = "RNA")["C4b", ]
Serpina3a_expression <- GetAssayData(old_astros, assay = "RNA", slot = "data")["Serpina3n", ]
old_astros$expression_score <- C4b_expression * Serpina3a_expression

expression_data <- data.frame(
  expression_score = c(old_astros$expression_score, young_astros$expression_score),
  group = c(rep("Old", length(old_astros$expression_score)), rep("Young", length(young_astros$expression_score)))
)
expression_data$group <- factor(expression_data$group, levels = c("Young", "Old"))
p <- ggplot(expression_data, aes(x = group, y = expression_score, fill = group)) +
  geom_violin(trim = TRUE, draw_quantiles = NULL) +
  geom_jitter(width = 0.2, alpha = 0.6) +
  labs(x = "Group (Astrocytes only)", y = "C4b x Serpina3n") +
  scale_fill_manual(values = c("Young" = "#F4E8C7", "Old" = "#84551F")) +
  theme_minimal() 
ggsave("/local/", plot = p, dpi = 300, height = 4, width = 4)

# Make important cells larger
brain1_cell_old$expression_score <- 0
brain1_cell_old$expression_score[Cells(old_astros)] <- old_astros$expression_score
brain1_cell_old$plot_color <- ifelse(
  Cells(brain1_cell_old) %in% Cells(old_astros),   # Condition for oligos
  as.numeric(cut(brain1_cell_old$expression_score, breaks = 100)),  # Create breaks for colors
  NA  # Non-oligos will have NA
)
brain1_cell_old$plot_size <- ifelse(
  Cells(brain1_cell_old) %in% Cells(old_astros) & brain1_cell_old$expression_score > 0,   # Oligos with expression > 0 get a larger size
  2,  # Size for oligos with expression > 0
  0.2   # Size for non-oligos and oligos with expression = 0
)

p <- FeaturePlot(brain1_cell_old, features = c("expression_score"), pt.size = brain1_cell_old$plot_size, reduction = "spatial") + 
  scale_color_gradientn(colours = c("lightgrey", SpatialColors(100)),  limits = c(0, 20)) + 
  labs(color = "C4b x Serpina3a", title = "") +
  theme(
    legend.position = "top",   # Move legend to the top
    legend.title.align = 0.5,  # Center align legend title
    legend.justification = "center"  # Center justification for better appearance
  )
p
ggsave("/local/", plot = p, dpi = 300, height = 8, width = 8)


brain1_cell_old$plot_size




























