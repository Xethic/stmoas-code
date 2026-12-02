# # Note: Load env. seurat_v4_stmoas before running this script
library(reticulate)
Sys.unsetenv("RETICULATE_PYTHON")
use_condaenv("seurat_v4_stmoas", required=T)

BASE_PATH <- "Scripts"
source(file.path(BASE_PATH, "helpers/dependencies.R"))
source(file.path(BASE_PATH, "helpers/paths.R"))
source(file.path(BASE_PATH, "helpers/constants.R"))
source(file.path(BASE_PATH, "helpers/colors.R"))
source(file.path(BASE_PATH, "helpers/helpers.R"))

# Load script-specific libraries
library(data.table)
library(ggrepel)

OUTPUT_PATH <- file.path(DATA_PATH, "proteomics_validation")

# Fix seed
set.seed(42)

# Load proteomics expression values
exp.ctx <- read.xlsx(file.path(REFERENCE_PATH, "Cx-proteomics-expression-values.xlsx"), sheet=1, colNames=T, check.names=T)
exp.hip <- read.xlsx(file.path(REFERENCE_PATH, "Hippocampus-proteomics-expression-values.xlsx"), sheet=1, colNames=T, check.names=T)

# Reformat tables
exp.ctx.dt <- melt(as.data.table(exp.ctx[,c(1:18, 32)]), id.vars=c("Gene.name"), variable.name="Sample", value.name="Expression", variable.factor=F)
exp.ctx.dt.ft <- exp.ctx.dt[exp.ctx.dt$Gene.name %in% c("C4b", "Serpina3n"),]
exp.ctx.dt.ft$Age <- factor(unlist(tstrsplit(exp.ctx.dt.ft$Sample, "_", keep = c("2"))), levels=c("3mo", "15mo", "24mo"))

exp.hip.dt <- melt(as.data.table(exp.hip[,c(1:18, 32)]), id.vars=c("Gene.name"), variable.name="Sample", value.name="Expression", variable.factor=F)
exp.hip.dt.ft <- exp.hip.dt[exp.hip.dt$Gene.name %in% c("C4b", "Serpina3n"),]
exp.hip.dt.ft$Age <- factor(unlist(tstrsplit(exp.hip.dt.ft$Sample, "_", keep = c("2"))), levels=c("3mo", "15mo", "24mo"))

# Plot expression by gene
exp.ctx.plot <- ggplot(exp.ctx.dt.ft, aes(Age, Expression, fill=Age)) +
  geom_boxplot() +
  geom_jitter(width=0.1, shape=21) +
  scale_fill_manual(values=unname(palettes$Ages$Brain)) +
  facet_wrap(~Gene.name) +
  labs(title="Aging mouse cortex", y="Protein expression intensity") +
  theme_classic() +
  theme(plot.title = element_text(hjust=0.5), legend.position = "None")

ggsave("C4b_Serpina3n_protein_expression_aging_mouse_brain_cortex.pdf", plot=exp.ctx.plot, device = "pdf", path=OUTPUT_PATH, width = 6, height=6, dpi=300)

exp.hip.plot <- ggplot(exp.hip.dt.ft, aes(Age, Expression, fill=Age)) +
  geom_boxplot() +
  geom_jitter(width=0.1, shape=21) +
  scale_fill_manual(values=unname(palettes$Ages$Brain)) +
  facet_wrap(~Gene.name) +
  labs(title="Aging mouse hippocampus", y="Protein expression intensity") +
  theme_classic() +
  theme(plot.title = element_text(hjust=0.5), legend.position = "None")

ggsave("C4b_Serpina3n_protein_expression_aging_mouse_brain_hippocampus.pdf", plot=exp.hip.plot, device = "pdf", path=OUTPUT_PATH, width = 6, height=6, dpi=300)
