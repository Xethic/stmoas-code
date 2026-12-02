"""
TODO: Switched from Scanpy to Seurat, remove or update if required.
"""

from os import makedirs
from os.path import basename, dirname, join
import shutil
import matplotlib.pyplot as plt
import yaml

import anndata as ad
import scanpy as sc

from harmony import harmonize

from helpers.config import get_parameters
from helpers.preprocessing import load_spatial, perform_qc, perform_filtering,\
    transform_spatial, integration_umap

# In- and output parameters from Snakemake
sample_list = snakemake.input['spatial_samples']

anndata_out = snakemake.output['integrated_anndata']
plots_out = snakemake.output['integrated_plots']
makedirs(plots_out)

config_integration = snakemake.params['config_integration']
tissue = snakemake.wildcards['tissue']

# Get the parameters for the integration (including preprocessing) of the sample
# Take into consideration default parameters and tissue parameters
with open(config_integration, 'r') as stream:
    config_integration = yaml.safe_load(stream)
config_integration = get_parameters(config_integration, tissue)

if len(sample_list) == 1:
    # Don't do integration, as there is only one sample. Output the original sample
    shutil.copyfile(sample_list[0], anndata_out)
    makedirs(plots_out) # Create empty folder so that Snakemake won't complain
else:
    # Prepare the data for the integration (will not be transformed/normalized before integration)
    adata_objects = [sc.read_h5ad(sample) for sample in sample_list]
    adata = adata_objects[0].concatenate(adata_objects[1:], batch_key="sample")
    adata.obs['tissue'] = tissue

    integration_umap(adata, plots_out, state="before")
    # Do integration using Harmony
    Z = harmonize(adata.obsm['X_pca'], adata.obs, batch_key = 'sample',
        **config_integration.get('harmony', {}), random_state=0)
    adata.obsm['X_pca_harmony'] = Z
    # TODO: Rescale? For now: new neighbors, UMAP and clustering
    # The original X is the same, if rescaling is necessary, then on X_pca
    sc.pp.neighbors(adata, use_rep='X_pca_harmony', random_state=0, **config_integration.get('neighbors', {}))
    sc.tl.umap(adata, random_state=0, **config_integration.get('umap', {}))
    sc.tl.leiden(adata, **config_integration.get('leiden', {}), random_state=0)
    integration_umap(adata, plots_out, state="after")
    
    adata.write(anndata_out)

# TODO: Add code to transfer back cluster labels to the individual samples
# TODO: Plot individual spatial plots
