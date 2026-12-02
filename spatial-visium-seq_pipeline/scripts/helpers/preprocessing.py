"""
Methods for QC, filtering, DR and clustering using Squidpy
"""
from anndata import AnnData
from typing import Dict
from os.path import join
import matplotlib.pyplot as plt
import scanpy as sc

def load_spatial(matrix_dir: str, matrix_h5: str) -> AnnData:
    """Load the spatial dataset + make variable names unique"""
    # Only for spatial loading, otherwise the module is not needed
    import squidpy as sq

    adata = sq.read.visium(matrix_dir, counts_file=matrix_h5)
    adata.var_names_make_unique()
    adata.obs['sample'] = list(adata.uns['spatial'].keys())[0]
    return adata

def perform_qc(adata: AnnData, plots_out: str) -> None:
    """Calculate QC metric (including %mito) + plotting"""
    sample = adata.obs['sample'][0]
    adata.var['mt'] = adata.var_names.str.startswith("mt-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True)

    if plots_out:
        # Only plot if required, otherwise just store the metadata in the Anndata object
        fig = plt.figure(figsize=(6, 4))
        ax = fig.gca()
        sc.pl.highest_expr_genes(adata, n_top=20, ax=ax)
        fig.suptitle(f'{sample}')
        plt.savefig(join(plots_out, f'{sample}_Highest_expr_genes.png'))

        fig, axes = plt.subplots(ncols=3, figsize=(12, 4), )
        sc.pl.violin(adata, 'n_genes_by_counts', jitter=0.4, ax=axes[0], show=False)
        sc.pl.violin(adata, 'total_counts', jitter=0.4, ax=axes[1], show=False)
        sc.pl.violin(adata, 'pct_counts_mt', jitter=0.4, ax=axes[2], show=False)
        fig.suptitle(f'{sample}')
        plt.subplots_adjust(wspace=0.4, top=0.85)
        plt.savefig(join(plots_out, f'{sample}_QC_Violin.png'))

def perform_filtering(adata: AnnData, config: object) -> None:
    """Do filtering based on mt, number of genes per spot and min spots with gene"""
    # TODO: Implement this
    pass

def transform_spatial(adata: AnnData, parameters: Dict) -> None:
    """Perform normalization, log, scaling"""
    sc.pp.normalize_total(adata, inplace=True, **parameters.get('normalization', {}))
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, **parameters.get('highly_variable_genes', {}))
    # Normalized + log transformed + scaled (for PCA) -> adata.X, normalized + log transformed: adata.raw.X
    adata.raw = adata
    sc.pp.scale(adata)
    # DR + clustering
    sc.pp.pca(adata, **parameters.get('pca', {}), random_state=0)
    sc.pp.neighbors(adata, **parameters.get('neighbors', {}), random_state=0)
    sc.tl.umap(adata, **parameters.get('umap', {}), random_state=0)
    sc.tl.leiden(adata, **parameters.get('leiden', {}), random_state=0)

def preprocessing_umap(adata: AnnData, plots_out: str) -> None:
    """Plot essential UMAP plots for the preprocessing steps"""
    sample = adata.obs['sample'][0]
    fig, axes = plt.subplots(ncols=4, figsize=(16, 4))
    sc.pl.umap(adata, color="total_counts", ax=axes[0])
    sc.pl.umap(adata, color="n_genes_by_counts", ax=axes[1])
    sc.pl.umap(adata, color="pct_counts_mt", ax=axes[2])
    sc.pl.umap(adata, color="leiden", ax=axes[3])
    fig.suptitle(f'{sample}')
    plt.subplots_adjust(wspace=0.3, top=0.85)
    plt.savefig(join(plots_out, f'{sample}_UMAP.png'))

    fig, axes = plt.subplots(ncols=2, figsize=(10, 4))
    sc.pl.spatial(adata, color="total_counts", ax=axes[0])
    sc.pl.spatial(adata, color="leiden", ax=axes[1])
    fig.suptitle(f'{sample}')
    plt.subplots_adjust(wspace=0.5, top=0.85)
    plt.savefig(join(plots_out, f'{sample}_Spatial.png'))

def integration_umap(adata: AnnData, plots_out: str, state: str = "before") -> None:
    """Plot essential UMAP plots for the integration steps"""
    tissue = adata.obs['tissue'][0]
    fig, axes = plt.subplots(ncols=2, figsize=(10, 4))
    sc.pl.umap(adata, color="leiden", ax=axes[0])
    sc.pl.umap(adata, color="sample", ax=axes[1])
    fig.suptitle(f'{tissue} ({state} integration)')
    plt.subplots_adjust(wspace=0.5, top=0.85)
    plt.savefig(join(plots_out, f'{tissue}_{state}_UMAP.png'))
