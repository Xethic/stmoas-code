import stereo as st
import pandas as pd
import yaml
import os
import json
from stereo.core.ms_data import MSData
from stereo.core.ms_pipeline import slice_generator
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.cluster.hierarchy import dendrogram, linkage
from sklearn.cluster import AgglomerativeClustering
from sklearn.decomposition import PCA
from scipy.spatial.distance import squareform
import numpy as np


config_path = "configs/config.yaml"
with open(config_path) as config_file:
    config = yaml.safe_load(config_file)

samples = pd.read_csv(os.path.join("/local/", config["units"]), sep=",", comment="#").set_index("Sample", drop=False)
meta = pd.read_csv(os.path.join("/local/", config["metadata"]), sep=",", comment="#").set_index("Sample", drop=False)
samples = pd.concat([samples, meta], axis=1, join="inner")
samples = samples.loc[:, ~samples.columns.duplicated()]

bin_type = "bins"
bin_size = 1
print(bin_size)

bregma = -1.70

brain1 = samples[samples["Bregma"] == bregma]

young_sample = st.io.read_gef(file_path=brain1[brain1["Age"] == "Young"]["GEF_bin"].iloc[0], bin_type=bin_type, bin_size=bin_size)
young_sample.tl.normalize_total()
young_sample.tl.log1p()

middle_sample = st.io.read_gef(file_path=brain1[brain1["Age"] == "Middle"]["GEF_bin"].iloc[0], bin_type=bin_type, bin_size=bin_size)
middle_sample.tl.normalize_total()
middle_sample.tl.log1p()

old_sample = st.io.read_gef(file_path=brain1[brain1["Age"] == "Old"]["GEF_bin"].iloc[0], bin_type=bin_type, bin_size=bin_size)
old_sample.tl.normalize_total()
old_sample.tl.log1p()

gene_list = {"C4b", "Ifi27l2a", "C1qa", "Cd74", "Gfap"}
for gene in gene_list:
    young_sample.plt.spatial_scatter_by_gene(gene_name=gene, palette="linear_kry_5_95_c72", color_bar_reverse=False, dot_size = 5)
    plt.savefig(f"/local/{gene}_young_bin{bin_size}.png")
    middle_sample.plt.spatial_scatter_by_gene(gene_name=gene, palette="linear_kry_5_95_c72", color_bar_reverse=False, dot_size = 5)
    plt.savefig(f"/local/{gene}_middle_bin{bin_size}.png")
    old_sample.plt.spatial_scatter_by_gene(gene_name=gene, palette="linear_kry_5_95_c72", color_bar_reverse=False, dot_size = 5)
    plt.savefig(f"/local/{gene}_old_bin{bin_size}.png")