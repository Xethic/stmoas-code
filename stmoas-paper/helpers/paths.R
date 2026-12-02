# Paths
DATA_PATH <- "/local/"
DATA_PATH_INF <- "/local/"
PIPELINE_OUTPUTS <- list(
  preprocessed = file.path(DATA_PATH, "preprocessed"),
  matrices = file.path(DATA_PATH, "samples"),
  reports = file.path(DATA_PATH, "reports"),
  integrated = file.path(DATA_PATH, "integrated_seurat"),
  svg = file.path(DATA_PATH, "svg"),
  stats = file.path(DATA_PATH, "stats")
)
PIPELINE_OUTPUTS_INF <- list(
  preprocessed = file.path(DATA_PATH_INF, "preprocessed"),
  matrices = file.path(DATA_PATH_INF, "samples"),
  reports = file.path(DATA_PATH_INF, "reports"),
  integrated = file.path(DATA_PATH_INF, "integrated_seurat"),
  svg = file.path(DATA_PATH_INF, "svg"),
  stats = file.path(DATA_PATH_INF, "stats")
)
SAMPLE_META_PATH <-
  "spatial-visium-seq_pipeline/data/metadata.local.csv"
UNITS_META_PATH <-
  "spatial-visium-seq_pipeline/data/units.local.csv"

SAMPLE_META_PATH_INF <-
  "spatial-visium-seq_pipeline/data/metadata.local.csv"
UNITS_META_PATH_INF <-
  "spatial-visium-seq_pipeline/data/units.local.csv"
REFERENCE_PATH <- "/local/"
