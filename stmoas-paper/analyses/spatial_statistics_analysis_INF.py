import pandas as pd
import numpy as np
import scanpy as sc
import squidpy as sq
import matplotlib.pyplot as plt
import scipy as sp
import copy
import os
import argparse
from matplotlib.colors import LinearSegmentedColormap
import scipy.cluster.hierarchy as sch
import seaborn as sns
import pdb

def spatial_statistics_group(adata, group, suffix, out_dir, interval=[0, 5, 10, 15, 20, 25, 30, 35], shifting_factor=4):
    """
    Neighbourhood enrichment and co-occurence analysis for a group of samples by coordinate shifting
    """
    adata_subset = adata[adata.obs["Group"] == group]

    shift_size = np.max(adata_subset.obsm["spatial"][:, 0])
    # Shift x-coordinates, such that samples are not overlapping
 
    sample_names = adata.obs["orig.ident"].unique().tolist()
    for i, sample_name in enumerate(sample_names):
        mask = adata_subset.obs["Sample"] == sample_name
        adata_subset.obsm["spatial"][mask, 0] += i * shifting_factor * shift_size
        
    sq.gr.spatial_neighbors(adata_subset)
    sq.pl.spatial_scatter(
    adata_subset,
    color="Sample",
    connectivity_key="spatial_connectivities",
    edges_color="black",
    shape=None,
    edges_width=1,
    #size=3000,
    )

    
    plt.savefig(f"{out_dir}/spatial_connectivities_sanity_{suffix}.png")

    sq.gr.co_occurrence(adata_subset, cluster_key="cluster_annotation", interval=interval)
    
    cluster_list = list(adata_subset.obs["cluster_annotation"].unique())
    for cluster in cluster_list:
        sq.pl.co_occurrence(adata_subset, cluster_key="cluster_annotation", clusters=cluster, figsize=(8, 5))
        plt.savefig(f"{out_dir}/co_occurence_{cluster.replace(' ', '').replace('/', '')}_{suffix}.png")
        
    sq.gr.nhood_enrichment(adata_subset, cluster_key="cluster_annotation")
    sq.pl.nhood_enrichment(adata_subset, cluster_key="cluster_annotation", figsize=(5, 5), mode="zscore")
    plt.savefig(f"{out_dir}/neighbourhood_enrichment_{suffix}.png", bbox_inches='tight')   

    return adata_subset


parser = argparse.ArgumentParser(description="Process tissue input.")
parser.add_argument('--tissue', type=str, default="Lung",
                    help="Specify the tissue type [default: %(default)s]")
args = parser.parse_args()
tissue = args.tissue

# Create colormap for differential plot
colors = [(0, "darkblue"), (0.5, "white"), (1, "darkred")]
cmap_name = "custom_diverging"
cmap_differential = LinearSegmentedColormap.from_list(cmap_name, colors, N=100)

print(f"Start spatial statistics analysis for tissue {tissue}")

in_dir = "/local/"
out_dir = f"/local/"

if not os.path.isdir(out_dir):
    os.mkdir(out_dir) 

expression_matrix = pd.read_csv(os.path.join(in_dir, f"{tissue}_expression_matrix.csv"), index_col=0).T
spatial_coords = pd.read_csv(os.path.join(in_dir, f"{tissue}_spatial_coords.csv"), index_col=0)
metadata = pd.read_csv(os.path.join(in_dir, f"{tissue}_metadata.csv"), index_col=0)

spatial_coords = spatial_coords[["row", "col"]]

adata = sc.AnnData(X=expression_matrix.values,
                   obs=metadata,
                   obsm={"spatial": spatial_coords.values})

adata.obs['cluster_annotation'] = adata.obs['cluster_annotation'].astype('category')

plt.tight_layout()
control_subset = spatial_statistics_group(adata, group="ctrl", suffix="control", out_dir=out_dir)
infected_subset = spatial_statistics_group(adata, group="day6", suffix="infected", out_dir=out_dir)


# Differential Neighbourhood Analysis between young and old
differential_subset = copy.copy(infected_subset)
differential_subset.uns['cluster_annotation_nhood_enrichment']['zscore'] -= control_subset.uns['cluster_annotation_nhood_enrichment']['zscore']

z_scores = differential_subset.uns['cluster_annotation_nhood_enrichment']['zscore']
v = max(abs(z_scores.min()), abs(z_scores.max()))

sq.pl.nhood_enrichment(differential_subset, cluster_key="cluster_annotation", figsize=(6, 6), mode="zscore", cmap=cmap_differential, vmin=-v, vmax=v)
plt.savefig(f"{out_dir}/differential_neighbourhood_enrichment_control_vs_infected.png", bbox_inches='tight')

sq.pl.nhood_enrichment(differential_subset, cluster_key="cluster_annotation", figsize=(6, 6), mode="zscore", method="single", cmap=cmap_differential, cluster_rows=True, cluster_cols=True, vmin=-v, vmax=v, title="Differential Neighburhood Enrichment Control vs Infected")
plt.savefig(f"{out_dir}/differential_neighbourhood_enrichment_control_vs_infected_clustered.png", bbox_inches='tight')


data = differential_subset.uns['cluster_annotation_nhood_enrichment']['zscore']
clusters = pd.Categorical(adata.obs["cluster_annotation"].cat.categories).tolist()

linkage = sch.linkage(data, method='single')

sns_plot = sns.clustermap(data, row_cluster=True, col_cluster=True, cmap=cmap_differential, figsize=(12 , 12), row_linkage=linkage, col_linkage=linkage, vmin=-v, vmax=v, yticklabels=clusters, xticklabels=clusters)
sns_plot.ax_row_dendrogram.set_visible(False)
sns_plot.ax_heatmap.yaxis.set_label_position('left')
sns_plot.ax_heatmap.yaxis.tick_left()
plt.subplots_adjust(left=0.4, right=0.9, top=0.9, bottom=0.4)

pos_heatmap = sns_plot.ax_heatmap.get_position()
pos_colorbar = [pos_heatmap.x1 + 0.03, pos_heatmap.y0, 0.02, pos_heatmap.height]
sns_plot.cax.set_position(pos_colorbar)
sns_plot.figure.savefig(f"{out_dir}/differential_neighbourhood_enrichment_control_vs_infected_clustered_sns.png")