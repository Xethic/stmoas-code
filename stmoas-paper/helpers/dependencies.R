# Load all dependencies in this central script (keep overview over why they are used)
library(Seurat)         # ST framework (preprocessing, DR, clustering,...)
library(SeuratObject)   # Loading ST data
library(sctransform)    # SCT method for normalization, transformation, scaling
library(MAST)           # DEG analysis
library(RColorBrewer)   # Color palettes
library(pals)           # More color palettes
library(tidyverse)      # Data wrangling, plotting, fs for files
library(pbapply)        # Progress bar for apply
library(fs)             # File/directory handling
library(ggrepel)        # Avoid ggplot label overlap
library(readxl)         # Read excel sheets
library(patchwork)      # Plot alignment (preferred Seurat solution)
library(openxlsx)       # Write Excel files
