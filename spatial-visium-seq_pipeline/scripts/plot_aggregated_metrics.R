#
#
library(tidyverse)
library(ggpubr)
library(GGally)
library(stringr)
library(ggrepel)

source("scripts/helpers/colors.R")

metrics_path <- snakemake@input[["stats_file"]]
output_path <- snakemake@output[["stats_plots"]]
outliers <- snakemake@params[["outliers"]]
metadata_path <- snakemake@params[["metadata"]]

# Find outliers based on individual metrics (simple, only one direction here)
#is_outlier_bottom <- function(x) {
#  return(x < quantile(x, 0.25) - 1.5 * IQR(x))
#}

## TODO: Set2 has white in the palette, choose something that does not have this issue.

# Load data + create output folder
# Format of Sample: INF_H308_F_Ctrl_Lung_GEX56_A1
metadata <- read_csv(metadata_path, comment="#")
aggregate_metrics <- read_csv(metrics_path)
# TODO: Hardcoded, should be dynamic

aggregate_metrics <- aggregate_metrics %>%
  mutate(Tissue = as.factor(metadata[match(aggregate_metrics$Sample, metadata$Sample),]$Tissue))
dir.create(output_path, showWarnings = TRUE, recursive = TRUE)

# Create a table of potential outlier Samples based on the Spaceranger metrics
# Get the right columns in case of multiple genomes (take first)

columns <- list(
  `Total Genes Detected` = (aggregate_metrics %>% select(starts_with("Total Genes")) %>% select(1) %>% colnames()),
  `Fraction Reads in Spots Under Tissue` = (aggregate_metrics %>% select(starts_with("Fraction Reads in Spots")) %>% select(1) %>% colnames()),
  `Mean Reads Under Tissue per Spot` = (aggregate_metrics %>% select(starts_with("Mean Reads Under Tissue")) %>% select(1) %>% colnames()),
  `Median Genes per Spot` = (aggregate_metrics %>% select(starts_with("Median Genes per Spot")) %>% select(1) %>% colnames()),
  `Reads Mapped Confidently to Genome` = (aggregate_metrics %>% select(starts_with("Reads Mapped Confidently")) %>% select(1) %>% colnames())
)

# Plot Total Genes Detected per Tissue (Violin plot)
# Assume the first genome is the "interesting" one of the target organism
col_total_genes_str <- (aggregate_metrics %>% select(starts_with("Total Genes")) %>% select(1) %>% colnames())[1]

aggregate_metrics_filtered <- aggregate_metrics %>% filter(!(Sample %in% outliers))

ggplot(aggregate_metrics, aes(
  x = `Tissue`,
  # Take first genome (in case there are multiple ones in the form Total Genes Detected (GenomeX))
  y = .data[[col_total_genes_str]],
  fill = `Tissue`
)) +
  geom_boxplot() +
  geom_jitter(position = position_jitter(seed = 1)) +
  theme_classic(base_size = 14) +
  ylab("Total Genes Detected") +
  scale_y_continuous(labels = scales::comma, limits = c(0, NA)) +
  scale_fill_manual(values = palettes$Tissues)
ggsave(file.path(output_path, "TotalGenesDetectedBoxplot.pdf"), height = 7, width = 12)

# Plot Total Genes Detected per Sample (Column plot)
ggplot(
  aggregate_metrics,
  aes(
    x = fct_reorder(`Sample`, .data[[col_total_genes_str]], .desc = TRUE),
    y = .data[[col_total_genes_str]],
    fill = `Tissue`
  )
) +
  geom_col() +
  xlab("Sample") +
  ylab("Total Genes Detected") +
  scale_y_continuous(labels = scales::comma, limits = c(0, NA)) +
  theme_classic(base_size = 14) +
  scale_fill_manual(values = palettes$Tissues) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
ggsave(file.path(output_path, "TotalGenesDetectedColumn.pdf"), height = 7, width = 18)

# Plot Median Genes per Spot per Sample (Column plot)
col_median_genes_str <- (aggregate_metrics %>% select(starts_with("Median Genes")) %>% select(1) %>% colnames())[1]
ggplot(
  aggregate_metrics,
  aes(
    x = fct_reorder(`Sample`, .data[[col_median_genes_str]], .desc = TRUE),
    y = .data[[col_median_genes_str]], fill = `Tissue`
  )
) +
  geom_col() +
  theme_classic(base_size = 14) +
  xlab("Sample") +
  ylab("Median Genes Detected") +
  scale_y_continuous(labels = scales::comma, limits = c(0, NA)) +
  scale_fill_manual(values = palettes$Tissues) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
ggsave(file.path(output_path, "MedianGenesPerSpotBar.pdf"), height = 7, width = 18)

ggplot(
  aggregate_metrics_filtered,
  aes(
    x = fct_reorder(`Sample`, .data[[col_median_genes_str]], .desc = TRUE),
    y = .data[[col_median_genes_str]], fill = `Tissue`
  )
) +
  geom_col() +
  theme_classic(base_size = 16) +
  xlab("Sample") +
  ylab("Median Genes Detected") +
  scale_y_continuous(labels = scales::comma, limits = c(0, NA)) +
  scale_fill_manual(values = palettes$Tissues) +
  scale_x_discrete(guide = guide_axis(angle = 70))
ggsave(file.path(output_path, "MedianGenesPerSpotBar_noOutliers.pdf"), height = 7, width = 20)

# Correlated Fraction of Spots Under Tissue to Fraction of
#  Reads in Spots Under Tissue (Scatter plot)
col_fraction_spots_str <- (aggregate_metrics %>% select(starts_with("Fraction of Spots Under Tissue")) %>% select(1) %>% colnames())[1]
col_fraction_genes_str <- (aggregate_metrics %>% select(starts_with("Fraction Reads in Spots Under Tissue")) %>% select(1) %>% colnames())[1]
ggplot(
  aggregate_metrics,
  aes(
    x = .data[[col_fraction_spots_str]],
    y = .data[[col_fraction_genes_str]]
  )
) +
  geom_point(aes(color = `Tissue`)) +
  xlab("Fraction of Spots Under Tissue") +
  ylab("Fraction Reads in Spots Under Tissue") +
  geom_smooth(method = "lm", formula = y ~ x, aes(color = NULL), se = FALSE) +
  stat_cor(method = "pearson", label.x = 0.45, label.y = 0.8) +
  theme_classic(base_size = 14) +
  scale_y_continuous(limits = c(0, 1)) +
  scale_color_manual(values = palettes$Tissues) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
ggsave(file.path(output_path, "FractionOfSpotsUnderTissueCorrelation.pdf"))

col_reads_per_spot_str <- (aggregate_metrics %>% select(starts_with("Mean Reads per Spot")) %>% select(1) %>% colnames())[1]
ggplot(
  aggregate_metrics,
  aes(
    x = fct_reorder(`Sample`, .data[[col_reads_per_spot_str]], .desc = TRUE),
    y = .data[[col_reads_per_spot_str]], fill = `Tissue`
  )
) +
  geom_col() +
  theme_classic(base_size = 14) +
  xlab("Sample") +
  ylab("Mean Reads per Spot") +
  scale_y_continuous(labels = scales::comma, limits = c(0, NA)) +
  scale_fill_manual(values = palettes$Tissues) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  geom_hline(yintercept = 50000, linetype = "dashed") +
  annotate("segment",
    x = 12, y = 100000, xend = 12, yend = 60000,
    arrow = arrow(type = "closed", length = unit(0.04, "npc"))
  ) +
  annotate("text",
    x = 11, y = 140000,
    label = "minimum read pairs\nper covered spot", parse = FALSE
  )
ggsave(file.path(output_path, "MeanReadsPerSpot.pdf"), height = 7, width = 18)

# Plot pairwise correlation matrix (without Reads Mapped stats)
aggr_columns <- aggregate_metrics %>% select(-starts_with("Reads Mapped")) %>%
  # TODO: make this generic for other genomes
  select(-ends_with("(ANKA)"))

p1 <- ggpairs(aggr_columns %>% select(-starts_with("Sample")),
  lower = list(continuous = "smooth"),
  # Make facet labels more readable
  columnLabels = str_wrap(colnames(aggr_columns %>%
    select(-starts_with("Sample"))), width = 12)
) +
  theme(
    strip.text.x = element_text(angle = 90, hjust = 1),
    strip.text.y = element_text(angle = 0, hjust = 1),
    axis.text.x = element_blank(),
    axis.text.y = element_blank()
  )

# Correlation matrix plot (use as basis for colors in upper part of ggpairs)
p2 <- ggcorr(aggr_columns %>% select(-starts_with("Sample")),
  label = TRUE, label_round = 1, label_size = 2
)

g2 <- ggplotGrob(p2)
colors <- g2$grobs[[6]]$children[[3]]$gp$fill

# Change background color to tiles in the upper triangular matrix of plots
# TODO: Fix colored box plots, by accident reverted to an older version of
# the script (see MOAS initial slides)
idx <- 1
p <- ncol(aggr_columns %>% select(-starts_with("Sample"))) - 1
for (k1 in 1:(p - 1)) {
  for (k2 in (k1 + 1):p) {
    plt <- getPlot(p1, k1, k2) +
      theme(
        panel.background = element_rect(fill = colors[idx], color = "white"),
        panel.grid.major = element_line(color = colors[idx])
      )
    p1 <- putPlot(p1, plt, k1, k2)
    idx <- idx + 1
  }
}
print(p1)
ggsave(file.path(output_path, "CorrelationMatrix.pdf"))
