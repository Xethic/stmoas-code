import stereo as st
import warnings
import yaml
from os import makedirs
from os.path import join
from natsort import natsorted
import pandas as pd
import seaborn as sns
from matplotlib import pyplot as plt

from helpers.config import get_parameters
warnings.filterwarnings('ignore')

# In- and output parameters from Snakemake
gef_input = snakemake.input['spatial_sample']

h5ad_output = snakemake.output['preprocessed_scanpy']
plots_out = snakemake.output['preprocessing_plots']
makedirs(plots_out)

bin_type = "cell_bins" if snakemake.params['bin_size'] == "cell_bins" else "bins"
bin_size = 100 # Default value
if bin_type == "bins":
    bin_size = snakemake.params['bin_size']

# Data loading
data = st.io.read_gef(file_path=gef_input, bin_type=bin_type, bin_size=bin_size)

# Preprocessing
data.tl.cal_qc()
data.tl.filter_cells(
    min_gene=50,
    min_n_genes_by_counts=30,
    pct_counts_mt=5,
    inplace=True
)
# TODO: out_path does not work here, replot manually using matplotlib/seaborn
# data.plt.violin(out_path = join(plots_out, "QC_Violin.png"), out_dpi = 300)
meta = data.cells.__dict__["_obs"]
fig, axes = plt.subplots(1, 3, figsize = (12, 4))
sns.violinplot(data=meta, y="n_genes_by_counts", ax=axes[0])
axes[0].set(xlabel="n_genes_by_counts", ylabel="")
sns.violinplot(data=meta, y="pct_counts_mt", ax=axes[1])
axes[1].set(xlabel="pct_counts_mt", ylabel="")
sns.violinplot(data=meta, y="total_counts", ax=axes[2])
axes[2].set(xlabel="total_counts", ylabel="")
fig.savefig(join(plots_out, "QC_Violin.png"))

data.plt.genes_count(out_path = join(plots_out, "QC_Genes_Count.png"))
data.plt.spatial_scatter(out_path = join(plots_out, "QC_Spatial.png"))

data.tl.raw_checkpoint()

# Normalize
data.tl.sctransform(res_key='sctransform', inplace=True, filter_hvgs=True,
    n_cells=5000, n_genes=2000)

# Store highly variable genes
hvgs = data.tl.result['sctransform'][1]['top_features'][:100]
hvgs_txt = ", ".join(hvgs)
with open(join(plots_out, "hvgs.txt"), 'w') as hvg_file:
    hvg_file.write(hvgs_txt)

# Embedding
data.tl.pca(use_highly_genes=False, hvg_res_key='highly_variable_genes',
    n_pcs=30, res_key='pca', svd_solver='arpack')
data.tl.neighbors(pca_res_key='pca', n_pcs=30, res_key='neighbors', n_jobs=8)
data.tl.spatial_neighbors(
    neighbors_res_key='neighbors',
    res_key='spatial_neighbors'
)
data.tl.umap(pca_res_key='pca', neighbors_res_key='neighbors', res_key='umap',
    init_pos='spectral', spread=2.0)

# Clustering
data.tl.leiden(neighbors_res_key='neighbors', res_key='leiden')

data.plt.cluster_scatter(res_key='leiden', out_path=join(plots_out, "Spatial_Clustering.png"))
data.plt.umap(res_key='umap', cluster_key='leiden', out_path = join(plots_out, "UMAP_Clustering.png"))

st.io.write_h5ad(data, use_raw=True, use_result=True, output=h5ad_output, split_batches=False)
# TODO: Check other option: copy the GEF file to the preprocessing folder first, open it via read_gef, then use update_gef
