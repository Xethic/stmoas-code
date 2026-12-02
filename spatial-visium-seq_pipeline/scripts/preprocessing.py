"""
TODO: Switched from Scanpy to Seurat, remove or update if required.
"""
from os import makedirs
from os.path import basename, dirname, join

import yaml

from helpers.config import get_parameters
from helpers.preprocessing import load_spatial, perform_qc, perform_filtering,\
    transform_spatial, preprocessing_umap

# In- and output parameters from Snakemake
matrix_dir = dirname(snakemake.input['spatial_sample'])
matrix_h5 = basename(snakemake.input['spatial_sample'])

anndata_out = snakemake.output['preprocessed_anndata']
plots_out = snakemake.output['preprocessing_plots']
makedirs(plots_out)

config_file = snakemake.params['config']
sample = snakemake.params['sample']
tissue = snakemake.params['tissue']
metadata = snakemake.params['metadata']

# Get the parameters for the preprocessing of the sample
# Take into consideration default parameters, tissue and sample parameters
with open(config_file, 'r') as stream:
    config = yaml.safe_load(stream)
parameters = get_parameters(config, tissue, sample)

# Data loading
adata = load_spatial(matrix_dir, matrix_h5)
# Add metadata to the Anndata object
del metadata['Sample']
for meta_name, meta_value in metadata.items():
    adata.obs[meta_name] = meta_value

# QC
perform_qc(adata, plots_out)

# TODO: Filtering (currently no filtering)
perform_filtering(adata, parameters.get('filtering', {}))

# Transformation + HVG
transform_spatial(adata, parameters)

# UMAP + Spatial plots
preprocessing_umap(adata, plots_out)

# Output
adata.write(anndata_out)
