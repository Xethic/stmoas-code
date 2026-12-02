devtools::install_github("xzhoulab/SPARK",
    # Speed up installation
    dependencies = c("Depends", "Imports"),
    upgrade = "never",
    build_manual = FALSE,
    build_vignettes = FALSE
)
file.create(snakemake@output[["spark_installed"]]) # Create "installed" flag
