library(tidyverse)
library(rjson)
library(fs)


stats_samples <- snakemake@input[["stats_samples"]]
stats_file <- snakemake@output[["stats_file"]]
sample_names <- snakemake@params[["sample_names"]]
print(sample_names)
print(stats_samples)
sample_metrics_json <- stats_samples %>% lapply(function(x) {
    fromJSON(file=x)
}) %>% set_names(sample_names)
print(sample_metrics_json)
# List of relevant entries
# TODO: Complete, the JSON format is a bit messy + undocumented
sample_metrics <- sample_metrics_json %>% imap(function(json, sample) {
    tibble(
        `Sample` = sample,
        `Total Reads` = json$`1.Filter_and_Map`$`1.1.Adapter_Filter` %>% map(function(x) x$total_reads) %>% unlist() %>% as.numeric() %>% sum(),
        `Mean MID per Bin200` = json$`4.TissueCut`$`4.2.TissueCut_Bin_stat`[[5]]$Mean_MID_per_spot %>% as.numeric(),
        `Mean Gene per Bin200` = json$`4.TissueCut`$`4.2.TissueCut_Bin_stat`[[5]]$Mean_gene_type_per_spot %>% as.numeric(),
        `Unique Reads` = json$`2.Alignment`$`2.6.Filter_And_Deduplication`[[1]]$UNIQUE_READS %>% as.numeric(),
        `Clean Reads` = json$`1.Filter_and_Map`$`1.2.Filter_Stat` %>% map(function(x) x$Clean_Reads) %>% unlist() %>% as.numeric() %>% sum(),
        #`Total Q30` = "",
        `DNB Under Tissue` = json$`4.TissueCut`$`4.1.TissueCut_Total_Stat`[[1]]$Contour_area %>% as.numeric(),
        `mRNA-Captured DNBs Under Tissue` = json$`4.TissueCut`$`4.1.TissueCut_Total_Stat`[[1]]$Number_of_DNB_under_tissue %>% as.numeric(),
        `Genes Under Tissue` = json$`4.TissueCut`$`4.1.TissueCut_Total_Stat`[[1]]$Total_gene_type %>% as.numeric(),
        `Number of MID Under Tissue Coverage` = json$`4.TissueCut`$`4.1.TissueCut_Total_Stat`[[1]]$MID_counts %>% as.numeric(),
        `Fraction Reads in Spots Under Tissue` = json$`4.TissueCut`$`4.1.TissueCut_Total_Stat`[[1]]$Fraction_reads_in_spots_under_tissue %>% readr::parse_number(),
        `Mean Gene Type` = json$`5.CellBin`$`5.1.CellBin_Stat`[[1]]$`Mean Gene Type Count` %>% as.numeric(),
        `Mean MID` = json$`5.CellBin`$`5.1.CellBin_Stat`[[1]]$`Mean MID Count` %>% as.numeric()
    )
}) %>% bind_rows()

print(sample_metrics)

write_csv(sample_metrics, file=stats_file)
