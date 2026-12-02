# Use a commit I know works
# The conda package releases new releases under the same version number each time.
devtools::install_github("immunogenomics/harmony@1cb12d5f53083434857cdc7dccad4c35d0d93e6d",
    # Speed up installation
    dependencies = c("Depends", "Imports"),
    build_manual = FALSE,
    build_vignettes = FALSE,
    upgrade_dependencies = FALSE
)
file.create(snakemake@output[["harmony_installed"]]) # Create "installed" flag
