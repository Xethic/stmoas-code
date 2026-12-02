import stereo as st
import warnings
import argparse
import pathlib
warnings.filterwarnings('ignore')

gef_input = snakemake.input['spatial_sample']
h5ad_output = snakemake.output['h5ad_output']

bin_type = "cell_bins" if snakemake.params['bin_size'] == "cell_bins" else "bins"
bin_size = 100 # Default value
if bin_type == "bins":
    bin_size = snakemake.params['bin_size']

# read the GEF file
data = st.io.read_gef(gef_input, bin_type=bin_type, bin_size=bin_size)
data.tl.cal_qc()
data.tl.raw_checkpoint()

# remember to set flavor as seurat
adata = st.io.stereo_to_anndata(data, flavor='seurat', output=h5ad_output)
