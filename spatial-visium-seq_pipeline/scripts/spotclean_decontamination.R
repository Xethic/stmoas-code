#
#
library(SpotClean)
library(dplyr)
library(magrittr)
library(SummarizedExperiment)
library(S4Vectors)
library(DropletUtils)
library(ggplot2)

# Get parameters from the snakemake pipeline
input_matrix <- snakemake@params[["matrix_path"]]
slide_meta <- snakemake@params[["spatial_path"]]

output_matrix <- snakemake@output[["decontaminated_matrix"]]
output_stats <- snakemake@output[["decontamination_stats"]]

# Main SpotClean function
run_spotclean <- function(matrix, slide, output_matrix, output_stats) {
    # Load 10x Visium data
    matrix_raw <- read10xRaw(input_matrix)
    slide_info <- read10xSlide(
        file.path(slide, "tissue_positions.csv"),
        file.path(slide, "tissue_lowres_image.png"),
        file.path(slide, "scalefactors_json.json")
    )

    # Match barcodes in matrix and slide_info (we have some spots missing (where UMI = 0))
    slide_info$slide <- slide_info$slide %>%
        filter(barcode %in% colnames(matrix_raw)) %>%
        arrange(match(barcode, colnames(matrix_raw)))

    # Visualize raw data
    sample_obj <- createSlide(count_mat = matrix_raw,
                              slide_info = slide_info,
                              gene_cutoff = 0.01,   # Throw away less genes
                              verbose = FALSE)

    # Plot tissue image and spots under tissue
    visualizeSlide(sample_obj)
    ggsave(file.path(output_stats, "Slide.png"))
    visualizeLabel(sample_obj, "tissue")
    ggsave(file.path(output_stats, "Spots_under_Tissue.png"))

    # Plot before decontamination: counts per spot
    metadata(sample_obj)$slide$total_counts <-
        colSums(assays(sample_obj)$raw)
    visualizeHeatmap(sample_obj, "total_counts")
    ggsave(file.path(output_stats, "Counts_per_Spot_before.png"))

    # Decontaminate raw data
    decont_obj <- spotclean(sample_obj)

    # Now supports writing Seurat objects
    # seurat_obj <- convertToSeurat(decont_obj, image_dir = slide)

    write10xCounts(output_matrix,
        assays(decont_obj)$decont, type = "HDF5",
        genome = "mm10", version = "3", chemistry = "Visium V1 Slide - 3'")

    # Plot after decontamination: counts per spot
    metadata(decont_obj)$slide$total_counts <-
        colSums(assays(decont_obj)$decont)
    visualizeHeatmap(decont_obj, "total_counts")
    ggsave(file.path(output_stats, "Counts_per_Spot_after.png"))

    # Print summary of decontamination stats to CSV file
    spotclean_metrics <- data.frame(
        `Bleeding_rate` = metadata(decont_obj)$bleeding_rate,
        `Distal_rate` = metadata(decont_obj)$distal_rate,
        `Contamination_radius` = metadata(decont_obj)$contamination_radius,
        `ARC_score` = metadata(decont_obj)$ARC_score
        )

    write.csv(spotclean_metrics,
        file.path(output_stats, "Spotclean_metrics.csv"),
        quote = FALSE, sep = ",", row.names = FALSE)

    decont_genes <- metadata(decont_obj)$decontaminated_genes
    writeLines(decont_genes,
        file.path(output_stats, "Decontaminated_genes.txt"))

    cont_rates <- data.frame(metadata(decont_obj)$contamination_rate)
    cont_rates <- data.frame(Spot = row.names(cont_rates), cont_rates)
    colnames(cont_rates) <- c("Spot", "Contamination")
    write.csv(cont_rates,
        file.path(output_stats, "Contamination_rate.csv"),
        quote = FALSE, sep = ",", row.names = FALSE)
}

run_spotclean(input_matrix, slide_meta, output_matrix, output_stats)
