"""
Write an R script that loads all of the samples from the sample sheet (RDS files of
preprocessed Seurat objects).
TODO: Not a good script, should be more dynamic and provide all metadata.
"""

# In- and output parameters from Snakemake
seurat_samples = snakemake.input['seurat_samples']

script_out = snakemake.output['loading_script']

samples = snakemake.params['samples']
tissues = snakemake.params['tissues']

# Generate an R script that loads all samples with the info from the sample sheet
el_template = "`{}` = \"{}\""
sample_list_template = """samples <- c(\n\t{})\n""".format(',\n\t'.join(
    el_template.format(name, path) for name, path in zip(samples, seurat_samples)))
samples_loading_template = """samples <- imap(samples, ~ readRDS(.x))\n"""
sample_tissue_mapping_template = """metadata <- data.frame(samples = c(\n\t{s}),
    tissue = c(\n\t{t}))\n\n""".format(s = ',\n\t'.join(f'"{el}"' for el in samples),
        t = ',\n\t'.join(f'"{el}"' for el in tissues))

dependencies = """library(Seurat)\nlibrary(purrr)\n"""

# Sample loading (via mapping to paths)

with open(script_out, 'w') as f_out:
    f_out.writelines([dependencies, sample_list_template, samples_loading_template,
        sample_tissue_mapping_template])
