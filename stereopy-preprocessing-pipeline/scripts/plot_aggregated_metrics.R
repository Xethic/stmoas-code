library(tidyverse)
library(ggpubr)
library(GGally)
library(stringr)
library(ggrepel)

source("scripts/helpers/colors.R")

metrics_path <- snakemake@input[["stats_file"]]
output_path <- snakemake@output[["stats_plots"]]
outliers <- snakemake@params[["outliers"]]

# Find outliers based on individual metrics (simple, only one direction here)
is_outlier_bottom <- function(x) {
  return(x < quantile(x, 0.25) - 1.5 * IQR(x))
}

# Load data + create output folder
# Format of Sample: INF_H308_F_Ctrl_Lung_GEX56_A1
aggregate_metrics <- read_csv(metrics_path)
# TODO: Currently hardcoded
aggregate_metrics <- aggregate_metrics %>%
  mutate(Tissue = as.factor("Brain"))
dir.create(output_path, showWarnings = TRUE, recursive = TRUE)

# Create a table of potential outlier Samples based on the Spaceranger metrics
# Get the right columns in case of multiple genomes (take first)

columns <- list(
  `Total Genes Detected` = (aggregate_metrics %>% select(starts_with("Genes Under Tissue")) %>% select(1) %>% colnames()),
  `Fraction Reads in Spots Under Tissue` = (aggregate_metrics %>% select(starts_with("Fraction Reads in Spots Under Tissue")) %>% select(1) %>% colnames()),
  `Mean MID Under Tissue per Bin200` = (aggregate_metrics %>% select(starts_with("Mean MID per Bin200")) %>% select(1) %>% colnames()),
  `Mean Genes Under Tissue per Bin200` = (aggregate_metrics %>% select(starts_with("Mean Gene per Bin200")) %>% select(1) %>% colnames()),
  `Clean Reads` = (aggregate_metrics %>% select(starts_with("Clean Reads")) %>% select(1) %>% colnames()),
  `mRNA-Captured DNBs Under Tissue` = (aggregate_metrics %>% select(starts_with("mRNA-Captured DNBs Under Tissue")) %>% select(1) %>% colnames()),
  `Mean MID` = (aggregate_metrics %>% select(starts_with("Mean MID")) %>% select(1) %>% colnames())
)
outlier_tbls <- aggregate_metrics %>%
  group_by(Tissue) %>%
  group_map(.f = function(group, name) {

  outlier_tbl <- tibble(
    Sample = group$Sample,
    Total_genes_outlier =
      is_outlier_bottom(group[[columns$`Total Genes Detected`]]),
    Fraction_reads_outlier =
      is_outlier_bottom(group[[columns$`Fraction Reads in Spots Under Tissue`]]),
    Mean_reads_outlier =
      is_outlier_bottom(group[[columns$`Mean MID Under Tissue per Bin200`]]),
    Median_genes_outlier =
      is_outlier_bottom(group[[columns$`Mean Genes Under Tissue per Bin200`]]),
    Genome_mapping_outlier =
      is_outlier_bottom(group[[columns$`Clean Reads`]]),
    Manual_outlier = group$Sample %in% outliers,
    Outlier = Total_genes_outlier | Fraction_reads_outlier | Mean_reads_outlier |
      Median_genes_outlier | Genome_mapping_outlier | Manual_outlier
  )

  write_csv(outlier_tbl, file.path(output_path, paste0("Metric_outlier_", name, ".csv")))
  return (outlier_tbl)
})

# Plot Total Genes Detected per Tissue (Violin plot)
# Assume the first genome is the "interesting" one of the target organism
aggregate_metrics_filtered <- aggregate_metrics %>% filter(!(Sample %in% outliers))

ggplot(aggregate_metrics, aes(
  x = `Tissue`,
  # Take first genome (in case there are multiple ones in the form Total Genes Detected (GenomeX))
  y = .data[[columns$`Total Genes Detected`]],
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
    x = fct_reorder(`Sample`, .data[[columns$`Total Genes Detected`]], .desc = TRUE),
    y = .data[[columns$`Total Genes Detected`]],
    fill = `Tissue`
  )
) +
  geom_col() +
  xlab("Sample") +
  ylab("Total Genes Detected") +
  scale_y_continuous(labels = scales::comma, limits = c(0, NA)) +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  scale_fill_manual(values = palettes$Tissues)
ggsave(file.path(output_path, "TotalGenesDetectedColumn.pdf"), height = 7, width = 18)

# Plot Median Genes per Spot per Sample (Column plot)
ggplot(
  aggregate_metrics,
  aes(
    x = fct_reorder(`Sample`, .data[[columns$`Mean Genes Under Tissue per Bin200`]], .desc = TRUE),
    y = .data[[columns$`Mean Genes Under Tissue per Bin200`]], fill = `Tissue`
  )
) +
  geom_col() +
  theme_classic(base_size = 14) +
  xlab("Sample") +
  ylab("Median Genes Detected (Bin200)") +
  scale_y_continuous(labels = scales::comma, limits = c(0, NA)) +
  scale_fill_manual(values = palettes$Tissues) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
ggsave(file.path(output_path, "MedianGenesPerSpotBar.pdf"), height = 7, width = 18)

ggplot(
  aggregate_metrics_filtered,
  aes(
    x = fct_reorder(`Sample`, .data[[columns$`Mean Genes Under Tissue per Bin200`]], .desc = TRUE),
    y = .data[[columns$`Mean Genes Under Tissue per Bin200`]], fill = `Tissue`
  )
) +
  geom_col() +
  theme_classic(base_size = 16) +
  xlab("Sample") +
  ylab("Median Genes Detected (Bin200)") +
  scale_y_continuous(labels = scales::comma, limits = c(0, NA)) +
  scale_fill_manual(values = palettes$Tissues) +
  scale_x_discrete(guide = guide_axis(angle = 70))
ggsave(file.path(output_path, "MedianGenesPerSpotBar_noOutliers.pdf"), height = 7, width = 20)

ggplot(
  aggregate_metrics,
  aes(
    x = fct_reorder(`Sample`, .data[[columns$`Mean MID`]], .desc = TRUE),
    y = .data[[columns$`Mean MID`]], fill = `Tissue`
  )
) +
  geom_col() +
  theme_classic(base_size = 14) +
  xlab("Sample") +
  ylab("Mean MID per Cellbin") +
  scale_y_continuous(labels = scales::comma, limits = c(0, NA)) +
  scale_fill_manual(values = palettes$Tissues) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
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
