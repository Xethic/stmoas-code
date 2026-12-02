# Use a commit I know works
# The conda package releases new releases under the same version number each time.

r = getOption("repos")
r["CRAN"] = "http://cran.us.r-project.org"
options(repos = r)
install.packages('devtools')


library(remotes)
library(devtools)

#remotes::install_github("satijalab/seurat", "Seurat", quiet = TRUE, version = package_version('4.4.0'))


devtools::install_github("immunogenomics/harmony@1cb12d5f53083434857cdc7dccad4c35d0d93e6d",
    # Speed up installation
    dependencies = c("Depends", "Imports"),
    build_manual = FALSE,
    build_vignettes = FALSE,
    upgrade_dependencies = FALSE
)

if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("glmGamPoi")

file.create(snakemake@output[["harmony_installed"]]) # Create "installed" flag

