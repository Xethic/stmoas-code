# Plot Venn diagrams of common SVGs in each tissue and between tissues
# Default Seurat env (or just tidyverse) + devtools::install_github("nicolash2/ggvenn")

BASE_PATH <- "Scripts"
source(file.path(BASE_PATH, "helpers/dependencies.R"))
source(file.path(BASE_PATH, "helpers/paths.R"))
source(file.path(BASE_PATH, "helpers/constants.R"))
source(file.path(BASE_PATH, "helpers/colors.R"))
source(file.path(BASE_PATH, "helpers/helpers.R"))
source(file.path(BASE_PATH, "helpers/plot_spatial.R"))
source(file.path(BASE_PATH, "helpers/gene_sets.R"))

# Load script-specific libraries
#if (!require(devtools)) install.packages("devtools")
#devtools::install_github("gaospecial/ggVennDiagram")
#install.packages("ggpmisc")
library(data.table)
library(ggVennDiagram)
library(viridis)
#library(ggpmisc) # Load to use limits=ggpmisc::symmetric_limits with ggplot2
OUTPUT_PATH <- file.path(DATA_PATH, "svg_analysis")

# Load metadata
units_sheet.age <- read_csv(UNITS_META_PATH, comment = "#")
units_sheet.age.ft <- units_sheet.age[!units_sheet.age$outlier,]
sample_sheet.age <- read_csv(SAMPLE_META_PATH, comment = "#")
sample_sheet.age.ft <- sample_sheet.age[sample_sheet.age$Sample %in% units_sheet.age.ft$Sample,]

units_sheet.inf <- read_csv(UNITS_META_PATH_INF, comment = "#")
units_sheet.inf.ft <- units_sheet.inf[!units_sheet.inf$outlier,]
sample_sheet.inf <- read_csv(SAMPLE_META_PATH_INF, comment = "#")
sample_sheet.inf.ft <- sample_sheet.inf[sample_sheet.inf$Sample %in% sample_sheet.inf$Sample,]

# Load preprocessed Seurat objects
integrated_objects.age <- pblapply(unique(sample_sheet.age$Tissue), function(tissue) {
  readRDS(file.path(PIPELINE_OUTPUTS$integrated, "filtered", sprintf("%s_cleaned_annotated_rev2.rds", tissue)))
}, cl=3)
names(integrated_objects.age) <- unique(sample_sheet.age$Tissue)

integrated_objects.inf <- pblapply(unique(sample_sheet.inf$Tissue), function(tissue) {
  readRDS(file.path(PIPELINE_OUTPUTS_INF$integrated, "filtered", sprintf("%s_cleaned_annotated_rev2.rds", tissue)))
}, cl=3)
names(integrated_objects.inf) <- unique(sample_sheet.inf$Tissue)

## Make pseudobulk objects
integrated_objects.age.bulk <- imap(integrated_objects.age, function(obj, name) {
  obj.bulk <- AggregateExpression(obj, group.by = c("Age", "Sample"), return.seurat = TRUE)
  levels(obj.bulk) <- c("17", "73", "112")
  obj.bulk$Tissue <- name
  return(obj.bulk)
})

integrated_objects.inf.bulk <- imap(integrated_objects.inf, function(obj, name) {
  obj.bulk <- AggregateExpression(obj, group.by = c("Group", "Sample"), return.seurat = TRUE)
  levels(obj.bulk) <- c("ctrl", "day6")
  obj.bulk$Tissue <- name
  rownames(obj.bulk@assays$Spatial@counts) <- gsub("^mm39-", "", rownames(obj.bulk@assays$Spatial@counts))
  rownames(obj.bulk@assays$Spatial@data) <- gsub("^mm39-", "", rownames(obj.bulk@assays$Spatial@data))
  return(obj.bulk)
})

# Load DEGs
comb.cldegs.age.list.red <- readRDS(file.path(DATA_PATH, "differential_expression/Aging_spatial_transcriptomics_organs_integrated_samples_cleaned_rev_2_seurat_MAST_LV_Sample_Age_112_vs_17_DEGs_by_cluster_annotation.rds"))
comb.cldegs.inf.list.red <- readRDS(file.path(DATA_PATH_INF, "differential_expression/Infection_spatial_transcriptomics_organs_integrated_samples_cleaned_rev_2_seurat_MAST_LV_Sample_Group_day6_vs_ctrl_DEGs_by_cluster_annotation.rds"))
comb.cldegs.inf.list.red <- lapply(comb.cldegs.inf.list.red, function(obj) {
  obj$gene <- gsub("mm39-", "", obj$gene, fixed=T)
  return(obj)
})

# Load SVG objects
svg_objs.age <- pblapply(units_sheet.age.ft$Sample, function(sample_name) {
  rds_obj <- read_rds(file.path(PIPELINE_OUTPUTS$svg, sample_name, "filtered", "sparkX_results.Rds"))
  return(rds_obj)
}, cl=1)
names(svg_objs.age) <- units_sheet.age.ft$Sample

svg_objs.inf <- pblapply(sample_sheet.inf.ft$Sample, function(sample_name) {
  rds_obj <- read_rds(file.path(PIPELINE_OUTPUTS_INF$svg, sample_name, "filtered", "sparkX_results.Rds"))
  return(rds_obj)
}, cl=1)
names(svg_objs.inf) <- sample_sheet.inf.ft$Sample

# Define utility functions
concat_svgs <- function(svg_objs) {
  svg_tbl <- svg_objs %>% imap(function(obj, name) {
    obj$res_mtest %>% rownames_to_column(var = "gene_symbol") %>%
      arrange(adjustedPval) %>%
      filter(adjustedPval < 0.01) %>%
      #slice_min(adjustedPval, n = 100) %>%
      mutate(Sample = name)
  }) %>% bind_rows() %>% arrange(adjustedPval)
  svg_tbl$logAdjustedPval <- -log10(svg_tbl$adjustedPval)
  svg_tbl[svg_tbl$adjustedPval == 0,]$logAdjustedPval <- -log10(.Machine$double.xmin)
  return(svg_tbl)
}

# Concatenate all variable genes into one table
svg_tbl.age <- concat_svgs(svg_objs.age)
svg_tbl.inf <- concat_svgs(svg_objs.inf)

# Join and format metadata
svg_tbl.age <- svg_tbl.age %>% left_join(sample_sheet.age.ft %>% select(Sample, Tissue, Age))
svg_tbl.age$Age <- recode_factor(svg_tbl.age$Age, "17" = "Young", "73" = "Middle", "112" = "Old")

svg_tbl.inf <- svg_tbl.inf %>% left_join(sample_sheet.inf.ft %>% select(Sample, Tissue, Group))
svg_tbl.inf$Group <- recode_factor(svg_tbl.inf$Group, "ctrl" = "Controls", "day6" = "Infection Day6")
svg_tbl.inf.ANKA <- svg_tbl.inf[grepl("^ANKA-", svg_tbl.inf$gene_symbol),]
svg_tbl.inf.MM <- svg_tbl.inf[grepl("^mm39-", svg_tbl.inf$gene_symbol),]

## Aging cohort
# Plot p-value distribution for aging peripheral organs
svg_tbl.age.peripheral <- svg_tbl.age[svg_tbl.age$Tissue %in% c("Heart", "Kidney", "Liver", "Lung", "Spleen"),]
svg_tbl.age.peripheral$Tissue <- as.factor(svg_tbl.age.peripheral$Tissue)
svg_tbl.age.peripheral$Tissue_Age <- factor(paste(svg_tbl.age.peripheral$Tissue, svg_tbl.age.peripheral$Age, sep="."), levels=unique(apply(expand.grid(levels(svg_tbl.age.peripheral$Tissue), levels(svg_tbl.age.peripheral$Age)), 1, paste, collapse=".")))

svg_tbl.age.peripheral_pval_plot <- ggplot(svg_tbl.age.peripheral, aes(logAdjustedPval, fill=Tissue_Age)) +
  geom_histogram() +
  scale_fill_manual(values = unlist(palettes$Ages)) +
  scale_y_log10() +
  facet_grid(Age~Tissue) +
  labs(x="-log10(Adjusted p-value)", y="Number of SVGs") +
  theme_classic() +
  guides(fill="none")

ggsave("AGE_svg_pval_distribution_peripheral_organs_by_age.pdf", plot = svg_tbl.age.peripheral_pval_plot, device = "pdf", path=OUTPUT_PATH, width = 8, height = 6)

svg_tbl.age.brains <- svg_tbl.age[svg_tbl.age$Tissue %in% c("Brain1", "Brain2", "Brain3", "Brain4", "Brain5"),]
svg_tbl.age.brains$Tissue <- as.factor(svg_tbl.age.brains$Tissue)
svg_tbl.age.brains$Tissue_Age <- factor(paste(svg_tbl.age.brains$Tissue, svg_tbl.age.brains$Age, sep="."), levels=unique(apply(expand.grid(levels(svg_tbl.age.brains$Tissue), levels(svg_tbl.age.brains$Age)), 1, paste, collapse=".")))

svg_tbl.age.brains_pval_plot <- ggplot(svg_tbl.age.brains, aes(logAdjustedPval, fill=Tissue_Age)) +
  geom_histogram() +
  scale_fill_manual(values = unlist(palettes$Ages)) +
  scale_y_log10() +
  facet_grid(Age~Tissue) +
  labs(x="-log10(Adjusted p-value)", y="Number of SVGs") +
  theme_classic() +
  guides(fill="none")

ggsave("AGE_svg_pval_distribution_brains_organs_by_age.pdf", plot = svg_tbl.age.brains_pval_plot, device = "pdf", path=OUTPUT_PATH, width = 8, height = 6)

# Plot the number of replicates per SVG, tissue and age
svg.age.stats <- as.data.frame(table(svg_tbl.age$gene_symbol, svg_tbl.age$Tissue, svg_tbl.age$Age))
setnames(svg.age.stats, c("gene_symbol", "Tissue", "Age", "Freq_samples"))

svg.age.stats.peripheral <- svg.age.stats[svg.age.stats$Freq > 0 & svg.age.stats$Tissue %in% c("Heart", "Kidney", "Liver", "Lung", "Spleen"),]
svg.age.stats.peripheral$Tissue_Age <- factor(paste(svg.age.stats.peripheral$Tissue, svg.age.stats.peripheral$Age, sep="."), levels=unique(apply(expand.grid(levels(svg.age.stats.peripheral$Tissue), levels(svg.age.stats.peripheral$Age)), 1, paste, collapse=".")))

svg.age.stats.peripheral_plot <- ggplot(svg.age.stats.peripheral, aes(Freq_samples, fill=Tissue_Age, color=Age)) +
  geom_bar() +
  scale_fill_manual(values = unlist(palettes$Ages)) +
  scale_color_brewer(palette="Greys") +
  facet_wrap(~Tissue, ncol = 5) +
  labs(x="Number of replicates", y="Number of SVGs") +
  theme_classic() +
  guides(color=guide_legend(override.aes=list(fill=NA)), fill="none")

ggsave("AGE_svg_statistics_peripheral_organs_by_age.pdf", plot = svg.age.stats.peripheral_plot, device = "pdf", path=OUTPUT_PATH, width = 7, height = 6)

svg.age.stats.brains <- svg.age.stats[svg.age.stats$Freq > 0 & svg.age.stats$Tissue %in% c("Brain1", "Brain2", "Brain3", "Brain4", "Brain5"),]
svg.age.stats.brains$Tissue_Age <- factor(paste(svg.age.stats.brains$Tissue, svg.age.stats.brains$Age, sep="."), levels=unique(apply(expand.grid(levels(svg.age.stats.brains$Tissue), levels(svg.age.stats.brains$Age)), 1, paste, collapse=".")))

svg.age.stats.brains_plot <- ggplot(svg.age.stats.brains, aes(Freq_samples, fill=Tissue_Age, color=Age)) +
  geom_bar() +
  scale_fill_manual(values = unlist(palettes$Ages)) +
  scale_color_brewer(palette="Greys") +
  facet_wrap(~Tissue, ncol = 5) +
  labs(x="Number of replicates", y="Number of SVGs") +
  theme_classic() +
  guides(color=guide_legend(override.aes=list(fill=NA)), fill="none")

ggsave("AGE_svg_statistics_brains_by_age.pdf", plot = svg.age.stats.brains_plot, device = "pdf", path=OUTPUT_PATH, width = 7, height = 6)

## Infection cohort
# Plot p-value distribution for infected organs
svg_tbl.inf.MM$Tissue <- as.factor(svg_tbl.inf.MM$Tissue)
svg_tbl.inf.MM$Tissue_Group <- factor(paste(svg_tbl.inf.MM$Tissue, svg_tbl.inf.MM$Group, sep="."), levels=unique(apply(expand.grid(levels(svg_tbl.inf.MM$Tissue), levels(svg_tbl.inf.MM$Group)), 1, paste, collapse=".")))

svg_tbl.inf_pval_plot <- ggplot(svg_tbl.inf.MM, aes(logAdjustedPval, fill=Tissue_Group)) +
  geom_histogram() +
  scale_fill_manual(values = unlist(palettes$Groups)) +
  scale_y_log10() +
  facet_grid(Group~Tissue) +
  labs(x="-log10(Adjusted p-value)", y="Number of SVGs (mm39)") +
  theme_classic() +
  guides(fill="none")

ggsave("INF_svg_pval_distribution_all_organs_by_group.pdf", plot = svg_tbl.inf_pval_plot, device = "pdf", path=OUTPUT_PATH, width = 8, height = 6)

# Plot the number of replicates per SVG, tissue and group
svg.inf.stats <- as.data.frame(table(svg_tbl.inf.MM$gene_symbol, svg_tbl.inf.MM$Tissue, svg_tbl.inf.MM$Group))
setnames(svg.inf.stats, c("gene_symbol", "Tissue", "Group", "Freq_samples"))

svg.inf.stats.ft <- svg.inf.stats[svg.inf.stats$Freq > 0,]
svg.inf.stats.ft$Tissue_Group <- factor(paste(svg.inf.stats.ft$Tissue, svg.inf.stats.ft$Group, sep="."), levels=unique(apply(expand.grid(levels(svg.inf.stats.ft$Tissue), levels(svg.inf.stats.ft$Group)), 1, paste, collapse=".")))

svg.inf.stats_plot <- ggplot(svg.inf.stats.ft, aes(Freq_samples, fill=Tissue_Group, color=Group)) +
  geom_bar() +
  scale_fill_manual(values = unlist(palettes$Groups)) +
  scale_color_brewer(palette="Greys") +
  facet_wrap(~Tissue, ncol = 5) +
  labs(x="Number of replicates", y="Number of SVGs (mm39)") +
  theme_classic() +
  guides(color=guide_legend(override.aes=list(fill=NA)), fill="none")

ggsave("INF_svg_statistics_all_organs_by_group.pdf", plot = svg.inf.stats_plot, device = "pdf", path=OUTPUT_PATH, width = 7, height = 6)

## Store combined SVG tables on disk
svg_tbl.age.list <- split(as.data.table(svg_tbl.age[,c(-5)]), by=c("Tissue"), drop=F, sorted=T, keep.by=F)
svg_tbl.age.list <- lapply(svg_tbl.age.list, function(dt) { setorder(dt, adjustedPval, gene_symbol, Sample) })
save.xlsx(svg_tbl.age.list[6:10], filename = file.path(OUTPUT_PATH, "Aging_spatial_transcriptomics_peripheral_organs_rev_1_combined_SPARKX_SVG_statistics.xlsx"), textcols=c(1,4,5), asTable=T)
saveRDS(svg_tbl.age.list[6:10], file = file.path(OUTPUT_PATH, "Aging_spatial_transcriptomics_peripheral_organs_rev_1_combined_SPARKX_SVG_statistics.rds"))
save.xlsx(svg_tbl.age.list[1:5], filename = file.path(OUTPUT_PATH, "Aging_spatial_transcriptomics_brains_rev_1_combined_SPARKX_SVG_statistics.xlsx"), textcols=c(1,4,5), asTable=T)
saveRDS(svg_tbl.age.list[1:5], file = file.path(OUTPUT_PATH, "Aging_spatial_transcriptomics_brains_rev_1_combined_SPARKX_SVG_statistics.rds"))

svg_tbl.inf.MM.list <- split(as.data.table(svg_tbl.inf.MM[,c(-5,-8)]), by=c("Tissue"), drop=F, sorted=T, keep.by=F)
svg_tbl.inf.MM.list <- lapply(svg_tbl.inf.MM.list, function(dt) { setorder(dt, adjustedPval, gene_symbol, Sample) })
save.xlsx(svg_tbl.inf.MM.list, filename = file.path(OUTPUT_PATH, "Infection_spatial_transcriptomics_all_organs_rev_1_combined_SPARKX_SVG_statistics.xlsx"), textcols=c(1,4,5), asTable=T)
saveRDS(svg_tbl.inf.MM.list, file = file.path(OUTPUT_PATH, "Infection_spatial_transcriptomics_all_organs_rev_1_combined_SPARKX_SVG_statistics.rds"))

## Distill the top SVGs
svg_tbl.age$gene_symbol <- as.factor(svg_tbl.age$gene_symbol)
svg_tbl.age$Tissue <- as.factor(svg_tbl.age$Tissue)

svg_tbl.inf.MM$gene_symbol <- as.factor(svg_tbl.inf.MM$gene_symbol)

# Compute number of occurrences per gene
svg_tbl.age.ext <- svg_tbl.age %>%
  filter(adjustedPval <= quantile(svg_tbl.age$adjustedPval, probs=c(0.15))) %>%
  group_by(Age) %>%
  count(Tissue, gene_symbol, name = "Gene_occurrence", .drop=F) %>%
  left_join(tibble(Tissue = svg_tbl.age$Tissue, Sample = svg_tbl.age$Sample, Age = svg_tbl.age$Age) %>%
                  distinct() %>% count(Tissue, Age, name = "Num_samples")) %>%
  mutate(Proportion = Gene_occurrence / Num_samples) %>%
  ungroup()

svg_tbl.inf.ext <- svg_tbl.inf.MM %>%
  filter(adjustedPval <= quantile(svg_tbl.inf.MM$adjustedPval, probs=c(0.15))) %>%
  group_by(Group) %>%
  count(Tissue, gene_symbol, name = "Gene_occurrence", .drop=F) %>%
  left_join(tibble(Tissue = svg_tbl.inf.MM$Tissue, Sample = svg_tbl.inf.MM$Sample, Group = svg_tbl.inf.MM$Group) %>%
              distinct() %>% count(Tissue, Group, name = "Num_samples")) %>%
  mutate(Proportion = Gene_occurrence / Num_samples) %>%
  ungroup()

# View unique genes
distinct_tissue_svg.age <- svg_tbl.age.ext %>%
  filter(Gene_occurrence > 0 & Proportion > 0.5) %>%
  distinct(Tissue, Age, gene_symbol, .keep_all = TRUE)

distinct_tissue_svg_uniq.age <- svg_tbl.age.ext %>%
  group_by(Tissue, gene_symbol) %>%
  summarize(Prop_age_diff = max(Proportion) - min(Proportion)) %>%
  arrange(-Prop_age_diff) %>%
  filter(Prop_age_diff == 1)

##
table(distinct_tissue_svg_uniq.age$Tissue)
##

distinct_tissue_svg.inf <- svg_tbl.inf.ext %>%
  filter(Gene_occurrence > 0 & Proportion > 0.5) %>%
  distinct(Tissue, Group, gene_symbol, .keep_all = TRUE)
distinct_tissue_svg.inf$gene_symbol <- gsub("mm39-", "", distinct_tissue_svg.inf$gene_symbol, fixed=T)

distinct_tissue_svg_uniq.inf <- svg_tbl.inf.ext %>%
  group_by(Tissue, gene_symbol) %>%
  summarize(Prop_age_diff = max(Proportion) - min(Proportion)) %>%
  arrange(-Prop_age_diff) %>%
  filter(Prop_age_diff == 1)
distinct_tissue_svg_uniq.inf$gene_symbol <- gsub("mm39-", "", distinct_tissue_svg_uniq.inf$gene_symbol, fixed=T)

##
table(distinct_tissue_svg_uniq.inf$Tissue)
##

# Make Venn diagram for each tissue comparing DEGs and SVGs
vplots_svgs_degs.age <- lapply(names(comb.cldegs.age.list.red), function(tissue) {
  svg_tbl.age.ext <- svg_tbl.age %>%
    filter(adjustedPval <= quantile(svg_tbl.age[svg_tbl.age$Tissue == tissue,]$adjustedPval, probs=c(0.1))) %>%
    group_by(Age) %>%
    count(Tissue, gene_symbol, name = "Gene_occurrence", .drop=F) %>%
    left_join(tibble(Tissue = svg_tbl.age$Tissue, Sample = svg_tbl.age$Sample, Age = svg_tbl.age$Age) %>%
                distinct() %>% count(Tissue, Age, name = "Num_samples")) %>%
    mutate(Proportion = Gene_occurrence / Num_samples) %>%
    ungroup()

  distinct_tissue_svg.age <- svg_tbl.age.ext %>%
    filter(Gene_occurrence > 0 & Proportion > 0.5) %>%
    distinct(Tissue, Age, gene_symbol, .keep_all = TRUE)

  tissue_degs_svgs <- list(unique(comb.cldegs.age.list.red[[tissue]]$gene),
                           unique(as.character(distinct_tissue_svg.age[distinct_tissue_svg.age$Tissue == tissue,]$gene_symbol)))
  names(tissue_degs_svgs) <- c(paste(tissue, "DEGs"), paste(tissue, "SVGs"))
  tissue_degs_svgs_venn_plot <- ggVennDiagram(tissue_degs_svgs, label_alpha = 0, label_size=6) +
    scale_fill_gradientn("Number of genes", colors = viridis::plasma(9, begin=0.3, end=0.9, direction=1)) +
    coord_flip() +
    scale_x_reverse() #+
    #theme(plot.margin = margin(0.5,0.5,0.5,0.5,"cm")) # margin: top, right, bottom and left
  ggsave(sprintf("AGE_%s_DEGs_SVGs_venn_diagram.pdf", tissue), tissue_degs_svgs_venn_plot, device="pdf", path = OUTPUT_PATH, width = 7, height=4.25, dpi = 300)
  return(tissue_degs_svgs_venn_plot)
})
names(vplots_svgs_degs.age) <- names(comb.cldegs.age.list.red)

# Make Venn diagram for each tissue comparing DEGs and SVGs
vplots_svgs_degs.inf <- lapply(names(comb.cldegs.inf.list.red), function(tissue) {
  svg_tbl.inf.ext <- svg_tbl.inf.MM %>%
    filter(adjustedPval <= quantile(svg_tbl.inf.MM[svg_tbl.inf.MM$Tissue == tissue,]$adjustedPval, probs=c(0.1))) %>%
    group_by(Group) %>%
    count(Tissue, gene_symbol, name = "Gene_occurrence", .drop=F) %>%
    left_join(tibble(Tissue = svg_tbl.inf.MM$Tissue, Sample = svg_tbl.inf.MM$Sample, Group = svg_tbl.inf.MM$Group) %>%
                distinct() %>% count(Tissue, Group, name = "Num_samples")) %>%
    mutate(Proportion = Gene_occurrence / Num_samples) %>%
    ungroup()

  distinct_tissue_svg.inf <- svg_tbl.inf.ext %>%
    filter(Gene_occurrence > 0 & Proportion > 0.5) %>%
    distinct(Tissue, Group, gene_symbol, .keep_all = TRUE)
  distinct_tissue_svg.inf$gene_symbol <- as.character(gsub("mm39-", "", distinct_tissue_svg.inf$gene_symbol, fixed=T))

  tissue_degs_svgs <- list(unique(comb.cldegs.inf.list.red[[tissue]]$gene),
                           unique(distinct_tissue_svg.inf[distinct_tissue_svg.inf$Tissue == tissue,]$gene_symbol))
  names(tissue_degs_svgs) <- c(paste(tissue, "DEGs"), paste(tissue, "SVGs"))
  tissue_degs_svgs_venn_plot <- ggVennDiagram(tissue_degs_svgs, label_alpha = 0, label_size=6) +
    scale_fill_gradientn("Number of genes", colors = viridis::plasma(9, begin=0.3, end=0.9, direction=1)) +
    coord_flip() +
    scale_x_reverse() #+
  #theme(plot.margin = margin(0.5,0.5,0.5,0.5,"cm")) # margin: top, right, bottom and left
  ggsave(sprintf("INF_%s_DEGs_SVGs_venn_diagram.pdf", tissue), tissue_degs_svgs_venn_plot, device="pdf", path = OUTPUT_PATH, width = 7, height=4.25, dpi = 300)
  return(tissue_degs_svgs_venn_plot)
})
names(vplots_svgs_degs.inf) <- names(comb.cldegs.inf.list.red)

# Intersect SVGs with DEGs
comb.cldegs.age.list.red.svg <- imap(comb.cldegs.age.list.red, function(obj, name) {
  #return(merge(obj, distinct_tissue_svg_uniq.age[distinct_tissue_svg_uniq.age$Tissue == name,], by.x=c("gene"), by.y=c("gene_symbol")))
  return(merge(obj, distinct_tissue_svg.age[distinct_tissue_svg.age$Tissue == name,], by.x=c("gene"), by.y=c("gene_symbol")))
})
lapply(comb.cldegs.age.list.red.svg, dim)

comb.cldegs.inf.list.red.svg <- imap(comb.cldegs.inf.list.red, function(obj, name) {
  #return(merge(obj, distinct_tissue_svg_uniq.inf[distinct_tissue_svg_uniq.inf$Tissue == name,], by.x=c("gene"), by.y=c("gene_symbol")))
  return(merge(obj, distinct_tissue_svg.inf[distinct_tissue_svg.inf$Tissue == name,], by.x=c("gene"), by.y=c("gene_symbol")))
})
lapply(comb.cldegs.inf.list.red.svg, dim)

# Intersect SVGS and DEGs between cohorts
#View(merge(comb.cldegs.age.list.red.svg$Brain2, comb.cldegs.inf.list.red.svg$Brain, by=c("gene", "cluster")))
#View(merge(comb.cldegs.age.list.red.svg$Kidney, comb.cldegs.inf.list.red.svg$Kidney, by=c("gene", "cluster")))
#View(merge(comb.cldegs.age.list.red.svg$Liver, comb.cldegs.inf.list.red.svg$Liver, by=c("gene", "cluster")))
#View(merge(comb.cldegs.age.list.red.svg$Lung, comb.cldegs.inf.list.red.svg$Lung, by=c("gene", "cluster")))

# Intersect only DEGs between cohorts
brain_degs_age_inf <- merge(comb.cldegs.age.list.red$Brain2, comb.cldegs.inf.list.red$Brain, by=c("gene", "cluster"), suffixes = c(".AGE", ".INF"))
kidney_degs_age_inf <- merge(comb.cldegs.age.list.red$Kidney, comb.cldegs.inf.list.red$Kidney, by=c("gene", "cluster"), suffixes = c(".AGE", ".INF"))
liver_degs_age_inf <- merge(comb.cldegs.age.list.red$Liver, comb.cldegs.inf.list.red$Liver, by=c("gene", "cluster"), suffixes = c(".AGE", ".INF"))
lung_degs_age_inf <- merge(comb.cldegs.age.list.red$Lung, comb.cldegs.inf.list.red$Lung, by=c("gene", "cluster"), suffixes = c(".AGE", ".INF"))

kidney_cluster_colors <- get_cluster_colors(unique(levels(integrated_objects.age$Kidney), levels(integrated_objects.inf$Kidney)))
liver_cluster_colors <- get_cluster_colors(unique(levels(integrated_objects.age$Liver), levels(integrated_objects.inf$Liver)))
lung_cluster_colors <- get_cluster_colors(unique(levels(integrated_objects.age$Lung), levels(integrated_objects.inf$Lung)))

genes_to_highlight <- c("C4b")
brain_degs_age_inf$gene_labels <- ifelse(brain_degs_age_inf$gene %in% genes_to_highlight, brain_degs_age_inf$gene, "")
kidney_degs_age_inf$gene_labels <- ifelse(kidney_degs_age_inf$gene %in% genes_to_highlight, kidney_degs_age_inf$gene, "")
liver_degs_age_inf$gene_labels <- ifelse(liver_degs_age_inf$gene %in% genes_to_highlight, liver_degs_age_inf$gene, "")
lung_degs_age_inf$gene_labels <- ifelse(lung_degs_age_inf$gene %in% genes_to_highlight, lung_degs_age_inf$gene, "")

brain_degs_age_inf_scatterplot <- ggplot(brain_degs_age_inf, aes(avg_log2FC.AGE, avg_log2FC.INF, fill=cluster, label=gene)) +
  geom_point(shape=21) +
  geom_label_repel(show.legend = F) +
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = 0) +
  geom_abline(slope=1, intercept=0, linetype="dashed") +
  scale_fill_manual("Expression\ncluster", values=palettes$Brain_clusters) +
  lims(x=c(-1.5, 1.5), y=c(-1.5, 1.5)) +
  labs(x="Average log2 (fold change) - Old vs. Young", y="Average log2 (fold change) - Infection Day6 vs. Controls") +
  theme_classic() +
  theme(aspect.ratio=1)

ggsave("AGE_vs_INF_DEGs_by_brain_cluster_fold_change_scatter_plot.pdf", brain_degs_age_inf_scatterplot, device="pdf", path = OUTPUT_PATH, width = 7, height=5, dpi = 300)

kidney_degs_age_inf_scatterplot <- ggplot(kidney_degs_age_inf, aes(avg_log2FC.AGE, avg_log2FC.INF, fill=cluster, label=gene)) +
  geom_point(shape=21) +
  geom_label_repel(show.legend = F) +
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = 0) +
  geom_abline(slope=1, intercept=0, linetype="dashed") +
  scale_fill_manual("Expression\ncluster", values=kidney_cluster_colors, labels=function(x){str_wrap(x,width=30)}) +
  lims(x=c(-1.5, 1.5), y=c(-1.5, 1.5)) +
  labs(x="Average log2 (fold change) - Old vs. Young", y="Average log2 (fold change) - Infection Day6 vs. Controls") +
  theme_classic() +
  theme(aspect.ratio=1)

ggsave("AGE_vs_INF_DEGs_by_kidney_cluster_fold_change_scatter_plot.pdf", kidney_degs_age_inf_scatterplot, device="pdf", path = OUTPUT_PATH, width = 7, height=5, dpi = 300)

liver_degs_age_inf_scatterplot <- ggplot(liver_degs_age_inf, aes(avg_log2FC.AGE, avg_log2FC.INF, fill=cluster, label=gene)) +
  geom_point(shape=21) +
  geom_label_repel(show.legend = F) +
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = 0) +
  geom_abline(slope=1, intercept=0, linetype="dashed") +
  scale_fill_manual("Expression\ncluster", values=liver_cluster_colors, labels=function(x){str_wrap(x,width=30)}) +
  lims(x=c(-2.5, 2.5), y=c(-2.5, 2.5)) +
  labs(x="Average log2 (fold change) - Old vs. Young", y="Average log2 (fold change) - Infection Day6 vs. Controls") +
  theme_classic() +
  theme(aspect.ratio=1)

ggsave("AGE_vs_INF_DEGs_by_liver_cluster_fold_change_scatter_plot.pdf", liver_degs_age_inf_scatterplot, device="pdf", path = OUTPUT_PATH, width = 7, height=5, dpi = 300)

lung_degs_age_inf_scatterplot <- ggplot(lung_degs_age_inf, aes(avg_log2FC.AGE, avg_log2FC.INF, fill=cluster, label=gene)) +
  geom_point(shape=21) +
  geom_label_repel(show.legend = F) +
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = 0) +
  geom_abline(slope=1, intercept=0, linetype="dashed") +
  scale_fill_manual("Expression\ncluster", values=lung_cluster_colors, labels=function(x){str_wrap(x,width=30)}) +
  lims(x=c(-2.5, 2.5), y=c(-2.5, 2.5)) +
  labs(x="Average log2 (fold change) - Old vs. Young", y="Average log2 (fold change) - Infection Day6 vs. Controls") +
  theme_classic() +
  theme(aspect.ratio=1)

ggsave("AGE_vs_INF_DEGs_by_lung_cluster_fold_change_scatter_plot.pdf", lung_degs_age_inf_scatterplot, device="pdf", path = OUTPUT_PATH, width = 7, height=5, dpi = 300)

# Plot pathway enrichment analysis results
brain_degs_age_inf_pathways <- read_xls(path=file.path(DATA_PATH, "pathway_analysis", "brain_degs_age_inf.xls"), sheet="Sheet2", skip=1)
kidney_degs_age_inf_pathways <- read_xls(path=file.path(DATA_PATH, "pathway_analysis", "kidney_degs_age_inf.xls"), sheet="Sheet2", skip=1)
liver_degs_age_inf_pathways <- read_xls(path=file.path(DATA_PATH, "pathway_analysis", "liver_degs_age_inf.xls"), sheet="Sheet2", skip=1)
lung_degs_age_inf_pathways <- read_xls(path=file.path(DATA_PATH, "pathway_analysis", "lung_degs_age_inf.xls"), sheet="Sheet2", skip=1)

comb_degs_age_inf_pathways <- rbindlist(list("Brain" = brain_degs_age_inf_pathways, "Kidney" = kidney_degs_age_inf_pathways, "Liver" = liver_degs_age_inf_pathways, "Lung" = lung_degs_age_inf_pathways), idcol="Tissue")
comb_degs_age_inf_pathways$`-log10 adjusted p-value` <- -log10(comb_degs_age_inf_pathways$`Adjusted p-value`)
comb_degs_age_inf_pathways.ft <- comb_degs_age_inf_pathways[comb_degs_age_inf_pathways$Name %in% names(which(table(comb_degs_age_inf_pathways$Name) > 1)),]
comb_degs_age_inf_pathways.ft$appearance <- table(comb_degs_age_inf_pathways.ft$Name)[match(comb_degs_age_inf_pathways.ft$Name, names(table(comb_degs_age_inf_pathways.ft$Name)))]
setorder(comb_degs_age_inf_pathways.ft, -appearance, Name, Tissue)
comb_degs_age_inf_pathways.ft$Name <- factor(comb_degs_age_inf_pathways.ft$Name, levels=unique(comb_degs_age_inf_pathways.ft$Name))

comb_degs_age_inf_pathways_dotplot <- ggplot(comb_degs_age_inf_pathways.ft, aes(Name, Tissue, color=`-log10 adjusted p-value`)) +
  geom_point(aes(size=`Number of hits`)) +
  scale_x_discrete(labels=function(x){str_wrap(x,width=65)}) +
  scale_y_discrete(limits=rev) +
  scale_color_viridis() +
  labs(x="", y="", title="REACTOME pathway analysis") +
  theme_classic() +
  guides(size = guide_legend(reverse=T)) +
  theme(axis.text.x = element_text(angle=45, hjust=1, size=8), axis.text.y = element_text(size=12), plot.title = element_text(hjust=0.5), plot.margin = unit(c(0.5, 0.5, 0.5, 2), "cm")) # top, right, bottom, left

ggsave("AGE_vs_INF_Reactome_pathway_analysis_shared_DEGs_by_tissue_cluster.pdf", comb_degs_age_inf_pathways_dotplot, device="pdf", path = OUTPUT_PATH, width = 14, height=6, dpi = 300)

# Merge bulk Seurat objects
names(integrated_objects.age.bulk) <- paste("AGE", names(integrated_objects.age.bulk), sep="_")
names(integrated_objects.inf.bulk) <- paste("INF", names(integrated_objects.inf.bulk), sep="_")
merged_obj.bulk <- merge(x = integrated_objects.age.bulk[[1]], y = c(integrated_objects.age.bulk[2:10], integrated_objects.inf.bulk), add.cell.ids=NULL, merge.data=T)
merged_obj.bulk <- ScaleData(merged_obj.bulk)
Group_combined <- tstrsplit(names(merged_obj.bulk$orig.ident), "_", keep=c(1,2))
merged_obj.bulk$Group_combined <- paste(Group_combined[[1]], Group_combined[[2]], merged_obj.bulk$Tissue, sep="_")
merged_obj.bulk$Group <- factor(merged_obj.bulk$orig.ident, levels=c("17", "73", "112", "ctrl", "day6"))

# Analyze expression of Complement pathway
merged_obj.bulk <- MetaFeature(merged_obj.bulk, features=c("C1qa", "C2", "C3", "C4b", "Hc"), meta.name="complement_pathway_activity", assay="Spatial", slot="data")
merged_obj.bulk <- AddModuleScore(merged_obj.bulk, features=list(complement_pathway_activity=c("C1qa", "C2", "C3", "C4b", "Hc")), name="complement_pathway", seed=42, assay="Spatial", slot="data")
ann_colors <- list(Tissue=unlist(palettes$Tissues), Group=c("17"="#f6e8c3", "73"="#d8b365", "112"="#8c510a", "ctrl"="#5ab4ac", "day6"="#01665e"))

pb_complement_activity_plot <- VlnPlot(merged_obj.bulk, features=c("complement_pathway1"), group.by = "Tissue", split.by = "Group", cols = ann_colors$Group) + labs(x="", y="Gene module score", title="Complement pathway activity\n(early + mid phase)", fill="Group")
pb_complement_activity_plot

ggsave("AGE_and_INF_complement_pathway_module_score_by_tissue_and_group.pdf", plot = pb_complement_activity_plot, device = "pdf", path=OUTPUT_PATH, width = 8, height = 6)

# Analyze expression of Serpin* gene family
SERPIN_FAMILY.all <- sort(rownames(merged_obj.bulk@assays$Spatial@counts)[grepl("Serpin", rownames(merged_obj.bulk@assays$Spatial@counts))])
serpin_family_exp <- GetAssayData(merged_obj.bulk, assay = "Spatial", slot="scale.data")[SERPIN_FAMILY.all,]
serpin_family_exp.ft <- serpin_family_exp[rownames(serpin_family_exp) %in% unique(rbindlist(c(comb.cldegs.age.list.red, comb.cldegs.inf.list.red))$gene),]

serpin_family_gene_cluster <- hclust(dist(serpin_family_exp.ft, method="euclidean"))
serpin_family_sample_cluster <- hclust(dist(t(serpin_family_exp.ft), method="euclidean"))

merged_obj.bulk$Group_combined <- factor(merged_obj.bulk$Group_combined, levels=unique(merged_obj.bulk$Group_combined[serpin_family_sample_cluster$order]))
serpin_family_exp.ft.clipped <- MinMax(serpin_family_exp.ft, min = -2.5, max = 2.5)

pdf(file.path(OUTPUT_PATH, "AGE_and_INF_serpin_family_degs_scaled_pseudobulk_expression_heatmap_clustered.pdf"), width=10, height=6, bg = "white")
pheatmap(serpin_family_exp.ft.clipped, cluster_rows = T, cluster_cols=T, scale="none", annotation_col = merged_obj.bulk@meta.data[,c("Tissue", "Group")], annotation_colors = ann_colors, show_colnames=F, heatmap_legend_param = list(title = "Scaled\npb. exp."))
dev.off()

# Plot selected feature scatter plots
pb_scatter_plot_C4b_Serpina3n <- FeatureScatter(merged_obj.bulk, feature1 = "C4b", feature2 = "Serpina3n", group.by = "Group", cols = ann_colors$Group) + labs(x="C4b - Normalized expression", y="Serpina3n - Normalized expression", color="Group", title="Co-expression analysis\n(Pearson cor. 0.91)") + geom_abline(slope=1, intercept=0, linetype="dashed") + theme(aspect.ratio=1)
pb_scatter_plot_C4b_Serpina3n
ggsave("AGE_and_INF_C4b_Serpina3n_pseudobulk_co-expression_scatter_plot.pdf", plot = pb_scatter_plot_C4b_Serpina3n, device = "pdf", path=OUTPUT_PATH, width = 7, height = 6, bg="white")

# TODO: Analyze correlation matrices in detail
merged_obj.bulk.cor.spearman = cor(t(as.matrix(merged_obj.bulk@assays$Spatial@data)), method = "spearman")
C4b_cor <- sort(merged_obj.bulk.cor.spearman["C4b",], decreasing = T)
Cd74_cor <- sort(merged_obj.bulk.cor.spearman["Cd74",], decreasing = T)
Ifi27l2a_cor <- sort(merged_obj.bulk.cor.spearman["Ifi27l2a",], decreasing = T)

# Plot activity of complement pathway genes
# Potential signature genes: C1qa, C3, C4b up (Brain2 /Brain / Bulb, Heart, Kidney, Lung (weak), Liver, Spleen), + C2 up (Kidney, Liver) + HC down (Inf Lung)
VlnPlot(integrated_objects.age$Spleen, features = GENE_SETS$classical_complement_pathway, assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects.inf$Brain, features = paste0("mm39-", GENE_SETS$classical_complement_pathway), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
# Potential signature genes: Mbl2 up (Age Liver), Mbl2 down (Inf liver)
VlnPlot(integrated_objects.age$Liver, features = GENE_SETS$lectin_complement_pathway, assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects.inf$Liver, features = paste0("mm39-", GENE_SETS$lectin_complement_pathway), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
# Potential signature genes: Cfd down (Age Heart (weak)), Cfb + Cfp down (Age Liver (weak)), Cfd up (Age Spleen (weak)), Cfb up (Inf Bulb (weak), Inf lung), Cfb + Cfp up (Inf Liver)
VlnPlot(integrated_objects.age$Spleen, features = GENE_SETS$alternative_complement_pathway, assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects.inf$Lung, features = paste0("mm39-", GENE_SETS$alternative_complement_pathway), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
# Potential signature genes: C6, C8b, C9 down (Age Liver), Hc down (Age Lung (weak)), C6 up (Age Spleen (weak)), C6, C8b down (Inf Liver (weak)), Hc, C6 down (Inf Lung)
VlnPlot(integrated_objects.age$Spleen, features = GENE_SETS$complement_pathway_late, assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects.inf$Lung, features = paste0("mm39-", GENE_SETS$complement_pathway_late), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
# Potential signature genes: Serpin1g up (Age Kidney, Inf Brain, Inf Bulb, Inf Kidney, Inf Lung), Cd59a, Cd59b down (Age Kidney), Cfh up (Age Liver), Cd59a, Cfh down (Inf Kidney (weak)), Serpin1g, C4bp up (Inf Liver), Cd55, Cfh down (Inf Lung)
VlnPlot(integrated_objects.age$Liver, features = GENE_SETS$complement_pathway_inhibitors, assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects.inf$Lung, features = paste0("mm39-", GENE_SETS$complement_pathway_inhibitors), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")
# Potential signature genes: ?
VlnPlot(integrated_objects.age$Kidney, features = GENE_SETS$complement_pathway_receptors, assay = "Spatial", group.by = "cluster_annotation", split.by = "Age")
VlnPlot(integrated_objects.inf$Brain, features = paste0("mm39-", GENE_SETS$complement_pathway_receptors), assay = "Spatial", group.by = "cluster_annotation", split.by = "Group")

## Other genes of interest
col_layouts <- c(rep(4, 6), 3, 4, 4, 5)
names(col_layouts) <- c("Brain1", "Brain2", "Brain3", "Brain4", "Brain5", "Heart", "Kidney", "Liver", "Lung", "Spleen")
DefaultAssay(integrated_objects.age$Brain1) <- "Spatial"
DefaultAssay(integrated_objects.age$Brain2) <- "Spatial"
DefaultAssay(integrated_objects.age$Brain5) <- "Spatial"
DefaultAssay(integrated_objects.age$Heart) <- "Spatial"
DefaultAssay(integrated_objects.age$Kidney) <- "Spatial"
DefaultAssay(integrated_objects.age$Liver) <- "Spatial"
DefaultAssay(integrated_objects.age$Lung) <- "Spatial"
DefaultAssay(integrated_objects.age$Spleen) <- "Spatial"

plot_SpatialFeaturePlot_clean(integrated_objects.age$Brain1, features = c("Avp"), slot = "data", ncol = col_layouts["Brain1"], crop = F, images=levels(integrated_objects.age$Brain1$Sample), title=sprintf("%s expression", ""), keep.scale="feature", plot_titles=tstrsplit(levels(integrated_objects.age$Brain1$Sample), "_", keep=c(1, 3)))
plot_SpatialFeaturePlot_clean(integrated_objects.age$Brain2, features = c("Ifi27l2a"), slot = "data", ncol = col_layouts["Brain2"], crop = F, images=levels(integrated_objects.age$Brain2$Sample), title=sprintf("%s expression", ""), keep.scale="feature", plot_titles=tstrsplit(levels(integrated_objects.age$Brain2$Sample), "_", keep=c(1, 3)))
plot_SpatialFeaturePlot_clean(integrated_objects.age$Brain5, features = c("Pcp2"), slot = "data", ncol = col_layouts["Brain5"], crop = F, images=levels(integrated_objects.age$Brain5$Sample), title=sprintf("%s expression", ""), keep.scale="feature", plot_titles=tstrsplit(levels(integrated_objects.age$Brain5$Sample), "_", keep=c(1, 3)))

plot_SpatialFeaturePlot_clean(integrated_objects.age$Heart, features = c("H2-K1"), slot = "data", ncol = col_layouts["Heart"], crop = F, images=levels(integrated_objects.age$Heart$Sample), title=sprintf("%s expression", ""), keep.scale="feature", plot_titles=tstrsplit(levels(integrated_objects.age$Heart$Sample), "_", keep=c(1, 3)))
plot_SpatialFeaturePlot_clean(integrated_objects.age$Kidney, features = c("C1qc"), slot = "data", ncol = col_layouts["Kidney"], crop = F, images=levels(integrated_objects.age$Kidney$Sample), title=sprintf("%s expression", ""), keep.scale="feature", plot_titles=tstrsplit(levels(integrated_objects.age$Kidney$Sample), "_", keep=c(1, 3)))
plot_SpatialFeaturePlot_clean(integrated_objects.age$Liver, features = c("Bcl3"), slot = "data", ncol = col_layouts["Liver"], crop = F, images=levels(integrated_objects.age$Liver$Sample), title=sprintf("%s expression", ""), keep.scale="feature", plot_titles=tstrsplit(levels(integrated_objects.age$Liver$Sample), "_", keep=c(1, 3)))
plot_SpatialFeaturePlot_clean(integrated_objects.age$Lung, features = c("Lyve1"), slot = "data", ncol = col_layouts["Lung"], crop = F, images=levels(integrated_objects.age$Lung$Sample), title=sprintf("%s expression", ""), keep.scale="feature", plot_titles=tstrsplit(levels(integrated_objects.age$Lung$Sample), "_", keep=c(1, 3)))
plot_SpatialFeaturePlot_clean(integrated_objects.age$Spleen, features = c("Slpi"), slot = "data", ncol = col_layouts["Spleen"], crop = F, images=levels(integrated_objects.age$Spleen$Sample), title=sprintf("%s expression", ""), keep.scale="feature", plot_titles=tstrsplit(levels(integrated_objects.age$Spleen$Sample), "_", keep=c(1, 3)))

plot_SpatialDimPlot_clean(integrated_objects.age$Brain1, title="Clusters", group.by = "cluster_annotation", cols=palettes$Brain_clusters, ncol=4, images=levels(integrated_objects.age$Brain$Sample), plot_titles=tstrsplit(levels(integrated_objects.age$Brain$Sample), "_", keep=c(4, 3)))

DefaultAssay(integrated_objects.inf$Brain) <- "Spatial"
DefaultAssay(integrated_objects.inf$Bulb) <- "Spatial"
DefaultAssay(integrated_objects.inf$Kidney) <- "Spatial"
DefaultAssay(integrated_objects.inf$Liver) <- "Spatial"
DefaultAssay(integrated_objects.inf$Lung) <- "Spatial"

col_layouts.inf <- c(4, 4, 5, 5, 4)
names(col_layouts.inf) <- c("Brain", "Bulb", "Kidney", "Liver", "Lung")

plot_SpatialFeaturePlot_clean(integrated_objects.inf$Brain, features = c("mm39-Ifi27l2a"), slot = "data", ncol = col_layouts.inf["Brain"], crop = F, images=levels(integrated_objects.inf$Brain$Sample), title=sprintf("%s expression", ""), keep.scale="feature", plot_titles=tstrsplit(levels(integrated_objects.inf$Brain$Sample), "_", keep=c(1, 4)))
plot_SpatialFeaturePlot_clean(integrated_objects.inf$Bulb, features = c("mm39-Wfs1"), slot = "data", ncol = col_layouts.inf["Bulb"], crop = F, images=levels(integrated_objects.inf$Bulb$Sample), title=sprintf("%s expression", ""), keep.scale="feature", plot_titles=tstrsplit(levels(integrated_objects.inf$Bulb$Sample), "_", keep=c(1, 4)))
plot_SpatialFeaturePlot_clean(integrated_objects.inf$Kidney, features = c("mm39-Cd52"), slot = "data", ncol = col_layouts.inf["Kidney"], crop = F, images=levels(integrated_objects.inf$Kidney$Sample), title=sprintf("%s expression", ""), keep.scale="feature", plot_titles=tstrsplit(levels(integrated_objects.inf$Kidney$Sample), "_", keep=c(1, 4)))
plot_SpatialFeaturePlot_clean(integrated_objects.inf$Liver, features = c("mm39-"), slot = "data", ncol = col_layouts.inf["Liver"], crop = F, images=levels(integrated_objects.inf$Liver$Sample), title=sprintf("%s expression", ""), keep.scale="feature", plot_titles=tstrsplit(levels(integrated_objects.inf$Liver$Sample), "_", keep=c(1, 4)))
plot_SpatialFeaturePlot_clean(integrated_objects.inf$Lung, features = c("mm39-Lyve1"), slot = "data", ncol = col_layouts.inf["Lung"], crop = F, images=levels(integrated_objects.inf$Lung$Sample), title=sprintf("%s expression", ""), keep.scale="feature", plot_titles=tstrsplit(levels(integrated_objects.inf$Lung$Sample), "_", keep=c(1, 4)))
