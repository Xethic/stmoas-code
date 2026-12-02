import stereo as st
from stereo.core.ms_data import MSData
from stereo.core.ms_pipeline import slice_generator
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
#input_samples = natsorted(snakemake.input['spatial_samples'])
input_samples_file = snakemake.input['sample_csv']
output_integrated = snakemake.output['integrated_stereopy']
plots_out = snakemake.output['integrated_plots']
makedirs(plots_out)

bin_type = "cell_bins" if snakemake.params['bin_size'] == "cell_bins" else "bins"
bin_size = 100 # Default value

if bin_type == "bins":
    bin_size = snakemake.params['bin_size']
    path_key = "GEF_bin"
else:
    path_key = "GEF_cellbin"


input_samples = pd.read_csv(input_samples_file, sep=",", comment="#").set_index("Sample", drop=False)

#input_samples = [st.io.read_gef(file_path=sample, bin_type=bin_type, bin_size=bin_size) for sample in input_samples]

# Read samples into MSData object
ms_data = MSData(_relationship='other', _var_type='intersect')
names, ages, bregmas = [], [], []

for _, sample in input_samples.iterrows():
    ms_data += st.io.read_gef(file_path=sample[path_key], bin_type=bin_type, bin_size=bin_size)
    names.append(sample["Sample"])
    ages.append(sample["Age"])
    bregmas.append(sample["Bregma"])

ms_data.names = names
ms_data.ages = ages
ms_data.bregmas = bregmas

# Quality Control
ms_data.integrate()
ms_data.tl.cal_qc(scope=slice_generator[:], mode='isolated')

all_samples = [ms_data[i].cells.__dict__["_obs"] for i in range(len(ms_data))]
all_samples = pd.concat(all_samples)
all_samples["name"] = all_samples["batch"].apply(lambda b: ms_data.names[int(b)])
fig, axes = plt.subplots(3, 1, figsize = (12, 12))
fig.tight_layout(h_pad=10)

#TODO Add QC plots over all samples
sns.violinplot(data=all_samples, x="name", y="n_genes_by_counts", ax=axes[0])
axes[0].set(ylabel="n_genes_by_counts", xlabel="")
axes[0].set_xticklabels(axes[0].get_xticklabels(), rotation=90)
sns.violinplot(data=all_samples, x="name", y="pct_counts_mt", ax=axes[1])
axes[1].set(ylabel="pct_counts_mt", xlabel="")
axes[1].set_xticklabels(axes[1].get_xticklabels(), rotation=90)
sns.violinplot(data=all_samples, x="name", y="total_counts", ax=axes[2])
axes[2].set(ylabel="total_counts", xlabel="")
axes[2].set_xticklabels(axes[2].get_xticklabels(), rotation=90)
fig.savefig(join(plots_out, "QC_Violin.png"))

# TODO: Use good threshold
# TODO: remove genes Gm42418, AY036118, Cdk8, Malat1, because they largely confound the analysis 
min_gene = 50 if bin_type == "cell_bins" else 2*bin_size
ms_data.tl.filter_cells(min_gene=min_gene, min_n_genes_by_counts=3, pct_counts_mt=5, scope=slice_generator[:], mode='isolated', inplace=True)

# Integration
ms_data.tl.raw_checkpoint()
ms_data.tl.normalize_total(scope=slice_generator[:], mode='integrate')
ms_data.tl.log1p(scope=slice_generator[:], mode='integrate')
ms_data.tl.pca(scope=slice_generator[:], mode='integrate', use_highly_genes=False, n_pcs=50, res_key='pca')
ms_data.tl.batches_integrate(scope=slice_generator[:], mode='integrate', pca_res_key='pca', res_key='pca_integrated', max_iter_harmony=15)

ms_data.tl.neighbors(scope=slice_generator[:], mode='integrate', pca_res_key='pca_integrated', n_pcs=50, res_key='neighbors_integrated')
ms_data.tl.umap(scope=slice_generator[:], mode='integrate', pca_res_key='pca_integrated', neighbors_res_key='neighbors_integrated', res_key='umap_integrated')
ms_data.tl.leiden(scope=slice_generator[:], mode='integrate',neighbors_res_key='neighbors_integrated', res_key='leiden_integrated', resolution=1)

# Plot map and cluster scatter
ms_data.plt.cluster_scatter(scope=slice_generator[:], mode='integrate', res_key='leiden_integrated', reorganize_coordinate=4, out_path=join(plots_out, "Clustering_Spatial.png"))
ms_data.plt.umap(scope=slice_generator[:], mode='integrate', cluster_key='leiden_integrated', res_key='umap_integrated', dot_size=2, out_path=join(plots_out, "Clustering_UMAP.png"))

# Save integrated file, TODO: storing h5ms file does not work, probably best to store each sample seperately.
st.io.write_h5ms(ms_data, output=output_integrated)

#for sample in input_samples:
#    sample.tl.cal_qc()

# TODO: Choose good thresholds
#    sample.tl.filter_cells(min_gene=50,
#        min_n_genes_by_counts=30,
#        pct_counts_mt=5,
#        inplace=True)
#data = st.utils.data_helper.merge(*input_samples)

# Preprocessing
#data.tl.raw_checkpoint()
#TODO: scTransform or normalize_total + log1p?
#data.tl.normalize_total()
#data.tl.log1p()
#data.tl.sctransform(res_key='sctransform', inplace=True, filter_hvgs=True, n_cells=5000, n_genes=2000)
#data.tl.pca(use_highly_genes=False, n_pcs=50, res_key='pca', svd_solver='arpack')

#covariates = ["batch", "age"]
# TODO: vars_use=covariates is hardcoded as "batch" in the Stereopy call of run_harmony
# Manually use Harmony and write DR into the object
#data.tl.batches_integrate(pca_res_key='pca', res_key='pca_integrated')

#data.tl.neighbors(pca_res_key='pca_integrated', n_pcs=50, res_key='neighbors_integrated')
#data.tl.umap(pca_res_key='pca_integrated', neighbors_res_key='neighbors_integrated', res_key='umap_integrated')
#data.tl.leiden(neighbors_res_key='neighbors_integrated', res_key='leiden')

#data.plt.batches_umap(res_key='umap_integrated', out_path=join(plots_out, "UMAP_Batches.png"))
#data.plt.cluster_scatter(res_key='leiden', out_path=join(plots_out, "Clustering_Spatial.png"), reorganize_coordinate=4)
#data.plt.umap(cluster_key='leiden', res_key='umap_integrated',out_path=join(plots_out, "Clustering_UMAP.png"))

# Save integrated output file 
#st.io.write_h5ad(data, use_raw=True, use_result=True, output=output_integrated, split_batches=False)
