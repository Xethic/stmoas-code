# Note: Load env. seurat_v4_stmoas before running this script
library(reticulate)
Sys.unsetenv("RETICULATE_PYTHON")
use_condaenv("seurat_v4_stmoas", required=T)

BASE_PATH <- "Scripts"
source(file.path(BASE_PATH, "helpers/dependencies.R"))
source(file.path(BASE_PATH, "helpers/paths.R"))
source(file.path(BASE_PATH, "helpers/constants.R"))
source(file.path(BASE_PATH, "helpers/colors.R"))
source(file.path(BASE_PATH, "helpers/helpers.R"))
source(file.path(BASE_PATH, "helpers/plot_spatial.R"))

# Load script-specific libraries
library(data.table)
library(forcats)
OUTPUT_PATH3 <- file.path(DATA_PATH, "differential_expression")

# Fix seed
set.seed(42)

###### Compare and plot DEG results
comb.cldegs.age.list.red <- readRDS(file.path(DATA_PATH, "differential_expression/Aging_spatial_transcriptomics_organs_integrated_samples_cleaned_rev_2_seurat_MAST_LV_Sample_Age_112_vs_17_DEGs_by_cluster_annotation.rds"))
comb.cldegs.inf.list.red <- readRDS(file.path(DATA_PATH_INF, "differential_expression/Infection_spatial_transcriptomics_organs_integrated_samples_cleaned_rev_2_seurat_MAST_LV_Sample_Group_day6_vs_ctrl_DEGs_by_cluster_annotation.rds"))
comb.cldegs.inf.list.red <- lapply(comb.cldegs.inf.list.red, function(obj) {
  obj$gene <- gsub("mm39-", "", obj$gene, fixed=T)
  return(obj)
})

# Combine brain DEGs
all_brain_degs <- list("Brain1" = comb.cldegs.age.list.red$Brain1, "Brain2" = comb.cldegs.age.list.red$Brain2, "Brain3" = comb.cldegs.age.list.red$Brain3, "Brain4" = comb.cldegs.age.list.red$Brain4, "Brain5" = comb.cldegs.age.list.red$Brain5)
all_brain_degs.comb <- rbindlist(all_brain_degs, idcol = "source")
all_brain_stats.down <- as.data.frame(table(all_brain_degs.comb[all_brain_degs.comb$avg_log2FC < 0,]$cluster, all_brain_degs.comb[all_brain_degs.comb$avg_log2FC < 0,]$source))
all_brain_stats.down$Freq <- -all_brain_stats.down$Freq
all_brain_stats.up <- as.data.frame(table(all_brain_degs.comb[all_brain_degs.comb$avg_log2FC > 0,]$cluster, all_brain_degs.comb[all_brain_degs.comb$avg_log2FC > 0,]$source))
all_brain_stats <- rbindlist(list("Down" = all_brain_stats.down, "Up" = all_brain_stats.up), idcol="Dysregulation")
setnames(all_brain_stats, c("Var1", "Var2", "Freq"), c("Cluster", "Source", "Gene_count"))
all_brain_stats$Size <- abs(all_brain_stats$Gene_count) / 10

all_brain_spot_counts <- rbindlist(list("Brain1"=as.data.frame(table(integrated_objects$Brain1$cluster_annotation)), "Brain2"=as.data.frame(table(integrated_objects$Brain2$cluster_annotation)), "Brain3"=as.data.frame(table(integrated_objects$Brain3$cluster_annotation)), "Brain4"=as.data.frame(table(integrated_objects$Brain4$cluster_annotation)), "Brain5"=as.data.frame(table(integrated_objects$Brain5$cluster_annotation))), idcol="Source")
setnames(all_brain_spot_counts, c("Var1", "Freq"), c("Cluster", "Spot_count"))
all_brain_spot_counts$log10_spot_count <- log10(all_brain_spot_counts$Spot_count)

all_brain_stats.ext <- merge(all_brain_stats, all_brain_spot_counts, by=c("Source", "Cluster"))

ggplot(all_brain_stats, aes(Source, Gene_count, fill=Cluster)) +
  geom_jitter(aes(size=Size), shape=21) +
  scale_y_continuous(labels = abs, n.breaks=10) +
  scale_fill_manual(values=palettes$Brain_clusters) +
  labs(x="", y="Number of up- / down-regulated genes", fill="Region") +
  guides(size = "none") +
  theme_classic()

ggplot(all_brain_stats.ext, aes(Source, Gene_count, fill=Cluster)) +
  geom_jitter(aes(size=Spot_count), shape=21) +
  scale_y_continuous(labels = abs, n.breaks=10) +
  scale_fill_manual(values=palettes$Brain_clusters) +
  labs(x="", y="Number of up- / down-regulated genes", size="Number of spots", fill="Region") +
  theme_classic()

# Workspace
# Merge by tissue
brain_degs <- merge(comb.cldegs.age.list.red$Brain2, comb.cldegs.inf.list.red$Brain, by=c("cluster", "gene"), suffixes=c(".age", ".inf"), allow.cartesian=F)
kidney_degs <- merge(comb.cldegs.age.list.red$Kidney, comb.cldegs.inf.list.red$Kidney, by=c("cluster", "gene"), suffixes=c(".age", ".inf"), allow.cartesian=F)
liver_degs <- merge(comb.cldegs.age.list.red$Liver, comb.cldegs.inf.list.red$Liver, by=c("cluster", "gene"), suffixes=c(".age", ".inf"), allow.cartesian=F)
lung_degs <- merge(comb.cldegs.age.list.red$Lung, comb.cldegs.inf.list.red$Lung, by=c("cluster", "gene"), suffixes=c(".age", ".inf"), allow.cartesian=F)

###### Plot DEG results
VlnPlot(integrated_objects$Brain2, features = c("Sgk1", "Serpina3n"), assay = "Spatial", group.by = "Sample", split.by = "Age")

VlnPlot(integrated_objects$Spleen, features = c("C1qa", "C2", "C3", "C4a", "C4b", "Hc"), assay = "Spatial", group.by = "Sample", split.by = "Age")

VlnPlot(integrated_objects$Brain2, features = c("Serpina3n", "Serpina1d", "Serpina1e", "Sgk1"), assay = "Spatial", group.by = "Sample", split.by = "Age")
VlnPlot(integrated_objects$Liver, features = c("Serpina3n", "Serpina1d", "Serpina1e", "Sgk1"), assay = "Spatial", group.by = "Sample", split.by = "Age")
VlnPlot(integrated_objects$Liver, features = c("Tsku"), assay = "Spatial", group.by = "Sample", split.by = "Age")
VlnPlot(integrated_objects$Brain2, features = c("Sgk1"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")

comb.cldegs.age.list.red$Brain1$cluster <- as.factor(comb.cldegs.age.list.red$Brain1$cluster)
comb.cldegs.age.list.red$Brain1$nlog10_p <- -log10(comb.cldegs.age.list.red$Brain1$p_val_adj)

ggplot(comb.cldegs.age.list.red$Brain1, aes(avg_log2FC, p_val_adj, color=cluster)) +
  geom_point() +
  facet_wrap(~cluster) +
  theme_classic()

ggplot(comb.cldegs.age.list.red$Brain1, aes(fct_infreq(cluster), fill=cluster)) +
  geom_bar(color="black") +
  labs(x="Brain Bregma #1", y="Number of DEGs") +
  scale_fill_manual(values=palettes$Brain_clusters) +
  theme_classic() +
  theme(legend.position = "none", axis.text.x = element_text(angle=45, hjust=1))

ggplot(comb.cldegs.age.list.red$Brain2, aes(fct_infreq(cluster), fill=cluster)) +
  geom_bar(color="black") +
  labs(x="Brain Bregma #2", y="Number of DEGs") +
  scale_fill_manual(values=palettes$Brain_clusters) +
  theme_classic() +
  theme(legend.position = "none", axis.text.x = element_text(angle=45, hjust=1))

ggplot(comb.cldegs.age.list.red$Brain3, aes(fct_infreq(cluster), fill=cluster)) +
  geom_bar(color="black") +
  labs(x="Brain Bregma #3", y="Number of DEGs") +
  scale_fill_manual(values=palettes$Brain_clusters) +
  theme_classic() +
  theme(legend.position = "none", axis.text.x = element_text(angle=45, hjust=1))

ggplot(comb.cldegs.age.list.red$Brain4, aes(fct_infreq(cluster), fill=cluster)) +
  geom_bar(color="black") +
  labs(x="Brain Bregma #4", y="Number of DEGs") +
  scale_fill_manual(values=palettes$Brain_clusters) +
  theme_classic() +
  theme(legend.position = "none", axis.text.x = element_text(angle=45, hjust=1))

ggplot(comb.cldegs.age.list.red$Brain5, aes(fct_infreq(cluster), fill=cluster)) +
  geom_bar(color="black") +
  labs(x="Brain Bregma #5", y="Number of DEGs") +
  scale_fill_manual(values=palettes$Brain_clusters) +
  theme_classic() +
  theme(legend.position = "none", axis.text.x = element_text(angle=45, hjust=1))

ggplot(comb.cldegs.age.list.red$Brain1, aes(fct_infreq(cluster), fill=cluster)) +
  geom_bar(color="black") +
  labs(x="Brain Bregma #5", y="Number of DEGs") +
  scale_fill_manual(values=palettes$Brain_clusters) +
  theme_classic() +
  theme(legend.position = "none", axis.text.x = element_text(angle=45, hjust=1))

## Compare across brain sections
p1 <- ggplot(comb.cldegs.list.red$Brain1, aes(avg_log2FC, diff_pct, fill=cluster)) +
  geom_point() +
  theme_classic()

## Plot specific genes
VlnPlot(integrated_objects$Brain1, features = c("C4b"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Brain2, features = c("C4b"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Brain3, features = c("C4b"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Brain4, features = c("C4b"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Brain5, features = c("C4b"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Heart, features = c("C4b"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Kidney, features = c("C4b"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Liver, features = c("C4b"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Lung, features = c("C4b"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects$Spleen, features = c("C4b"), assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")

# Number of unique clusters
uniqueN(c(levels(integrated_objects.age$Heart),
          levels(integrated_objects.age$Kidney),
          levels(integrated_objects.age$Liver),
          levels(integrated_objects.age$Lung),
          levels(integrated_objects.age$Spleen),
          levels(integrated_objects.age$Brain1),
          levels(integrated_objects.age$Brain2),
          levels(integrated_objects.age$Brain3),
          levels(integrated_objects.age$Brain4),
          levels(integrated_objects.age$Brain5),
          levels(integrated_objects.inf$Brain),
          levels(integrated_objects.inf$Bulb),
          levels(integrated_objects.inf$Kidney),
          levels(integrated_objects.inf$Liver),
          levels(integrated_objects.inf$Lung)))

# Total number of spots
sum(c(ncol(integrated_objects.age$Heart),
      ncol(integrated_objects.age$Kidney),
      ncol(integrated_objects.age$Liver),
      ncol(integrated_objects.age$Lung),
      ncol(integrated_objects.age$Spleen),
      ncol(integrated_objects.age$Brain1),
      ncol(integrated_objects.age$Brain2),
      ncol(integrated_objects.age$Brain3),
      ncol(integrated_objects.age$Brain4),
      ncol(integrated_objects.age$Brain5),
      ncol(integrated_objects.inf$Brain),
      ncol(integrated_objects.inf$Bulb),
      ncol(integrated_objects.inf$Kidney),
      ncol(integrated_objects.inf$Liver),
      ncol(integrated_objects.inf$Lung)))

