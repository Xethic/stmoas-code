# # Note: Load env. spatial-cellchat before running this script
library(reticulate)
Sys.unsetenv("RETICULATE_PYTHON")
use_condaenv("spatial-cellchat", conda="/home/fakern/miniconda3/condabin/conda", required=T)

# Install SpatialCellChat
#BiocManager::install("BiocNeighbors", upgrade="never", force=F)
#devtools::install_github("JEFworks-Lab/MERINGUE", upgrade="never", force=F)
#devtools::install_github("KlugerLab/ALRA", upgrade="never", force=F)
#devtools::install_github("zdebruine/RcppML", upgrade="never", force=F)
#devtools::install_github("jinworks/SpatialCellChat", upgrade="never", force=F)

# Configure script variables
BASE_PATH <- "Scripts"
#source(file.path(BASE_PATH, "helpers/dependencies.R"))
source(file.path(BASE_PATH, "helpers/paths.R"))
source(file.path(BASE_PATH, "helpers/constants.R"))
source(file.path(BASE_PATH, "helpers/colors.R"))
source(file.path(BASE_PATH, "helpers/helpers.R"))
#source(file.path(BASE_PATH, "helpers/plot_spatial.R"))
source(file.path(BASE_PATH, "helpers/gene_sets.R"))

OUTPUT_PATH <- file.path(DATA_PATH, "cell_communication")

# Load script-specific libraries
library(SpatialCellChat)
library(Seurat)
library(Matrix)
library(patchwork)
library(ComplexHeatmap)
library(RColorBrewer)
library(openxlsx)
#library(data.table)
#library(pbapply)
options(stringsAsFactors = F)
options(future.globals.maxSize = 10e9)
plan("sequential")
#plan("multisession", workers=8)
#plan("multicore", workers=8)

# Load samples and prepare for spatial cell communication (LR) analysis:
# Fix seed
set.seed(42)

# Set tissue / organ to analyze
tissue <- "Brain1"

# Load all integrated objects from the aging cohort
integrated_files <- list.files(path=file.path(PIPELINE_OUTPUTS$integrated, "filtered"), pattern = paste0("*", tissue, "_cleaned_annotated_rev2.rds"), full.names = T)
names(integrated_files) <- unlist(data.table::tstrsplit(basename(integrated_files), "_", keep=c(1)))
integrated_objects <- pbapply::pblapply(integrated_files, readRDS, cl=1)

# Select all samples from one tissue / organ
obj <- integrated_objects[[tissue]]
DefaultAssay(obj) <- "Spatial"
obj_list <- SplitObject(obj, split.by = "Sample")

## Step I: Perform full SpatialCellchat analysis for each sample individually
# Run the full analysis for each sample, i.e. seurat object
for(st.sample in names(obj_list)) {
  seu <- obj_list[[st.sample]]
  print(paste("Processing sample", st.sample))
  print(paste("Dimensions:", paste0(dim(seu), collapse=" ")))

  # Remove unused global identity levels are subsetting to single sample
  print("Before droplevels:")
  print(table(seu$cluster_annotation, useNA="always"))
  seu$cluster_annotation <- droplevels(seu$cluster_annotation)
  print("After droplevels:")
  print(table(seu$cluster_annotation, useNA="always"))

  # Prepare spatial transcriptomics information
  spatial.locs <- GetTissueCoordinates(seu, image=st.sample, scale = NULL, cols = c("imagerow", "imagecol"))
  # Adjust the view
  spatial.locs[,2] <- max(spatial.locs[,2])-spatial.locs[,2]
  temp_coordinates <- spatial.locs
  spatial.locs[,1] <- temp_coordinates[,2]
  spatial.locs[,2] <- temp_coordinates[,1]
  spatial.locs[,1] <- max(spatial.locs[,1])-spatial.locs[,1]
  colnames(spatial.locs) <- c("x", "y")
  
  # spatial factors of spatial coordinates
  # For 10X Visium, the conversion factor of converting spatial coordinates from Pixels to Micrometers can be computed as the ratio of the theoretical spot size (i.e., 65um) over the number of pixels that span the diameter of a theoretical spot size in the full-resolution image (i.e., 'spot_diameter_fullres' in pixels in the 'scalefactors_json.json' file).
  # Of note, the 'spot_diameter_fullres' factor is different from the `spot` in Seurat object and thus users still need to get the value from the original json file.
  scalefactors <- jsonlite::fromJSON(txt = file.path(paste0(DATA_PATH, "/samples/", st.sample, "/spatial/scalefactors_json.json")))
  spot.size <- 65 # the theoretical spot size (um) in 10X Visium
  conversion.factor <- spot.size/scalefactors$spot_diameter_fullres
  spatial.factors <- list(ratio = conversion.factor, tol = spot.size/2)
  
  d.spatial <- computeCellDistance(coordinates = spatial.locs, ratio = spatial.factors$ratio, tol = spatial.factors$tol)
  print(min(d.spatial$d.spatial[d.spatial$d.spatial!=0])) # this value should approximately equal 100um for 10X Visium data
  
  chat <- createSpatialCellChat(
    object = seu, # Seurat
    group.by = "cluster_annotation",
    assay = "Spatial", # normalized
    datatype = "spatial",
    coordinates = spatial.locs,
    spatial.factors = spatial.factors
  )
  
  #chat
  
  # check distance
  #spatialCCCDistPlot(chat)
  
  # Select LR database
  CellChatDB <- CellChatDB.mouse # use CellChatDB.human if running on human data
  #showDatabaseCategory(CellChatDB)
  # Show the structure of the database
  #dplyr::glimpse(CellChatDB$interaction)
  
  # use a subset of CellChatDB for cell-cell communication analysis
  CellChatDB.use <- subsetDB(CellChatDB, search = c("Secreted Signaling", "ECM-Receptor", "Cell-Cell Contact"), non_protein = F)
  
  # Only uses the Secreted Signaling from CellChatDB v1
  # CellChatDB.use <- subsetDB(CellChatDB, search = list(c("Secreted Signaling"), c("CellChatDB v1")), key = c("annotation", "version"))
  
  # use all CellChatDB except for "Non-protein Signaling" for cell-cell communication analysis
  # CellChatDB.use <- subsetDB(CellChatDB)
  
  # use all CellChatDB for cell-cell communication analysis
  # CellChatDB.use <- CellChatDB # simply use the default CellChatDB. We do not suggest to use it in this way because CellChatDB v2 includes "Non-protein Signaling" (i.e., metabolic and synaptic signaling) that can be only estimated from gene expression data.
  
  # set the used database in the object
  chat@DB <- CellChatDB.use
  
  # subset the expression data of signaling genes for saving computation cost
  chat <- subsetData(chat) # This step is necessary even if using the whole database
  chat <- preProcessing(chat)
  
  chat <- identifyOverExpressedGenes(
    chat,
    selection.method = "meringue", # method for selecting (spatially) variable features
    do.grid = F # if true, do "grid" operation to speed up computation
  )
  
  chat <- identifyOverExpressedInteractions(
    chat,
    variable.both = F # only require that either ligand or receptor from one pair is over-expressed
  )
  
  # # checkpoint (optional)
  saveRDS(chat, file = paste0(OUTPUT_PATH,"/",st.sample,"_SpatialCellChat_raw.rds"))
  #chat <- readRDS(file = paste0(OUTPUT_PATH,"/",st.sample,"_SpatialCellChat_raw.rds"))
  
  # Slow!
  chat <- computeCommunProb(
    chat,
    distance.use = TRUE, scale.distance = 0.2,
    contact.dependent = TRUE,
    interaction.range = 250, contact.range = 10
  )
  
  # Fast
  chat <- filterProbability(chat)
  # Fast
  chat <- filterCommunication(
    chat, min.cells = NULL,
    min.links = 10,
    min.cells.sr = 10
  )
  
  # # checkpoint (optional)
  saveRDS(chat, file = paste0(OUTPUT_PATH,"/",st.sample,"_SpatialCellChat_filtered.rds"))
  #chat <- readRDS(file = paste0(OUTPUT_PATH,"/",st.sample,"_SpatialCellChat_filtered.rds"))
  
  # Originally for Visium but requires cell type decomposition
  #chat <- computeAvgCommunProb_Visium(
  #  chat,
  #  cell.type.decomposition = as.matrix(cell.type.decomposition),
  #  avg.type = 'avg',
  #  nboot = 20,
  #  do.permutation = T,
  #  seed.use=42,
  #  colocalization.use=F
  #)
  
  # For Visium HD (no celltype decomposition)
  # Rather slow
  chat <- computeAvgCommunProb(
    chat,
    group=NULL, # uses group="cluster_annotation" by default ident
    avg.type = 'avg',
    nboot = 100,
    do.permutation = T,
    seed.use=42,
    colocalization.use=F
  )
  
  # Fast
  chat <- filterCommunication(chat, min.cells = 10, min.links = NULL, min.cells.sr = NULL)
  
  # # checkpoint (optional)
  saveRDS(chat, file = paste0(OUTPUT_PATH,"/",st.sample,"_SpatialCellChat_communication_inferred.rds"))
  #chat <- readRDS(file = paste0(OUTPUT_PATH,"/",st.sample,"_SpatialCellChat_communication_inferred.rds"))
  
  # Return a data frame consisting of all the inferred cell-cell communications at the level of ligands/receptors.
  # Set slot.name = "netP" to access the the inferred communications at the level of signaling pathways
  df.net <- subsetCommunication(chat) # 
  #head(df.net)
  
  # Compute the communication probability on signaling pathway level by summarizing all related ligands/receptors
  # Fast
  chat <- computeCommunProbPathway(chat)
  
  # Calculate the aggregated network by counting the number of links or summarizing the communication probability
  # Fast
  chat <- aggregateNet(chat)
  
  # # checkpoint (optional)
  saveRDS(chat, file = paste0(OUTPUT_PATH,"/",st.sample,"_SpatialCellChat_communication_aggregated.rds"))
  #chat <- readRDS(file = paste0(OUTPUT_PATH,"/",st.sample,"_SpatialCellChat_communication_aggregated.rds"))
  
  # Compute the network centrality scores allowing identification of dominant senders, receivers, mediators and influencers in all inferred communication networks
  # Slow
  chat <- netAnalysis_computeCentrality(
    chat,
    slot.name = "net",
    do.group = F,
    degree.only = T
  )
  
  chat <- netAnalysis_computeCentrality(
    chat,
    slot.name = "net",
    do.group = T,
    degree.only = T
  )
  
  chat <- netAnalysis_computeCentrality(
    chat,
    slot.name = "netP",
    do.group = F,
    degree.only = T
  )
  
  chat <- netAnalysis_computeCentrality(
    chat,
    slot.name = "netP",
    do.group = T,
    degree.only = T
  )
  
  # # checkpoint (optional)
  saveRDS(chat, file = paste0(OUTPUT_PATH,"/",st.sample,"_SpatialCellChat_communication_network_centrality.rds"))
  #chat <- readRDS(file = paste0(OUTPUT_PATH,"/",st.sample,"_SpatialCellChat_communication_network_centrality.rds"))
}
print(paste("Done with all samples from", tissue))
quit(save="no")
stop("Reached end of script!")

# Load all cellchat objects for one tissue
read_chat_objects <- function(tissue) {
  chat_files <- list.files(path=file.path(OUTPUT_PATH), pattern = paste0(tissue, ".*", "SpatialCellChat_communication_network_centrality.rds"), full.names = T)
  names(chat_files) <- unlist(data.table::tstrsplit(basename(chat_files), "_Spatial", keep=c(1)))
  chat_objects <- pbapply::pblapply(chat_files, readRDS, cl=3)
  return(chat_objects)
}

# Load all cellchat objects for each tissue into one list
chat_objects <- list("Brain1"=read_chat_objects("Brain1"),
     "Brain2"=read_chat_objects("Brain2"),
     "Brain3"=read_chat_objects("Brain3"),
     "Brain4"=read_chat_objects("Brain4"),
     "Brain5"=read_chat_objects("Brain5"),
     "Heart"=read_chat_objects("Heart"),
     "Kidney"=read_chat_objects("Kidney"),
     "Liver"=read_chat_objects("Liver"),
     "Lung"=read_chat_objects("Lung"),
     "Spleen"=read_chat_objects("Spleen"))

# Extract all inferred communication LRs
df.net.comb.list <- lapply(chat_objects, function(obj.list) {
  df.net.list <- lapply(obj.list, function(chat.smpl) {
    df.net <- subsetCommunication(chat.smpl, slot.name = "net", thresh=0.01)
    df.net$tissue <- as.character(unique(chat.smpl@meta$Tissue))
    df.net$sample <- as.character(unique(chat.smpl@meta$Sample))
    df.net$age <- as.character(unique(chat.smpl@meta$Age))
    return(df.net)
  })
  df.net.comb <- do.call("rbind", df.net.list)
})
names(df.net.comb.list) <- paste(names(df.net.comb.list), "- LR net")

# Extract all inferred communication pathways
df.netP.comb.list <- lapply(chat_objects, function(obj.list) {
  df.netP.list <- lapply(obj.list, function(chat.smpl) {
    df.netP <- subsetCommunication(chat.smpl, slot.name = "netP", thresh=0.01)
    df.netP$tissue <- as.character(unique(chat.smpl@meta$Tissue))
    df.netP$sample <- as.character(unique(chat.smpl@meta$Sample))
    df.netP$age <- as.character(unique(chat.smpl@meta$Age))
    return(df.netP)
  })
  df.netP.comb <- do.call("rbind", df.netP.list)
})
names(df.netP.comb.list) <- paste(names(df.netP.comb.list), "- Pathway net")

save.xlsx(c(df.net.comb.list, df.netP.comb.list), filename = file.path(OUTPUT_PATH, "filtered", "Aging_spatial_transcriptomics_organs_integrated_samples_cleaned_rev_2_SpatialCellChat_net_results.xlsx"), order_by = "prob", decreasing=T, asTable=T)
saveRDS(c(df.net.comb.list, df.netP.comb.list), file = file.path(OUTPUT_PATH, "filtered", "Aging_spatial_transcriptomics_organs_integrated_samples_cleaned_rev_2_SpatialCellChat_net_results.rds"))

# Chose one sample per age and iterate through all tissues to generate plots for one selected pathway
pathway.show <- "COMPLEMENT"
for(tissue in names(chat_objects)) {
  obj.list <- chat_objects[[tissue]]
  young <- sort(names(obj.list)[grepl("_17_", names(obj.list), fixed=T)])[1]
  chat.young <- obj.list[[young]]
  middle <- sort(names(obj.list)[grepl("_73_", names(obj.list), fixed=T)])[1]
  chat.middle <- obj.list[[middle]]
  old <- sort(names(obj.list)[grepl("_112_", names(obj.list), fixed=T)])[1]
  chat.old <- obj.list[[old]]
  print(paste("Using samples", young, middle, old))

  g1 <- spatialVisual_scoring(chat.young, signaling = pathway.show, do.group = FALSE, merge = TRUE, do.binary = FALSE, point.size = 1) + ggtitle(paste(tissue, "Young (17 weeks)", sep=": "))
  ggsave(paste0(paste("spatial_communication_scores", pathway.show, "pathway", young, sep="_"),".pdf"), g1, device="pdf", path=file.path(OUTPUT_PATH, "plots"), width=5, height=5, dpi=300)
  g2 <- spatialVisual_scoring(chat.middle, signaling = pathway.show, do.group = FALSE, merge = TRUE, do.binary = FALSE, point.size = 1) + ggtitle(paste(tissue, "Middle-aged (73 weeks)", sep=": "))
  ggsave(paste0(paste("spatial_communication_scores", pathway.show, "pathway", middle, sep="_"),".pdf"), g2, device="pdf", path=file.path(OUTPUT_PATH, "plots"), width=5, height=5, dpi=300)
  g3 <- spatialVisual_scoring(chat.old, signaling = pathway.show, do.group = FALSE, merge = TRUE, do.binary = FALSE, point.size = 1) + ggtitle(paste(tissue, "Old (112 weeks)", sep=": "))
  ggsave(paste0(paste("spatial_communication_scores", pathway.show, "pathway", old, sep="_"),".pdf"), g3, device="pdf", path=file.path(OUTPUT_PATH, "plots"), width=5, height=5, dpi=300)

  pdf(file=file.path(OUTPUT_PATH, "plots", paste0(paste("spatial_communication_clusters_circle", pathway.show, "pathway", young, sep="_"),".pdf")), width=9, height=9)
  netVisual_aggregate(chat.young, signaling = pathway.show, layout = "circle")
  dev.off()
  pdf(file=file.path(OUTPUT_PATH, "plots", paste0(paste("spatial_communication_clusters_circle", pathway.show, "pathway", middle, sep="_"),".pdf")), width=9, height=9)
  netVisual_aggregate(chat.middle, signaling = pathway.show, layout = "circle")
  dev.off()
  pdf(file=file.path(OUTPUT_PATH, "plots", paste0(paste("spatial_communication_clusters_circle", pathway.show, "pathway", old, sep="_"),".pdf")), width=9, height=9)
  netVisual_aggregate(chat.old, signaling = pathway.show, layout = "circle")
  dev.off()

  pdf(file=file.path(OUTPUT_PATH, "plots", paste0(paste("spatial_communication_clusters_heatmap", pathway.show, "pathway", young, sep="_"),".pdf")), width=9, height=9)
  netVisual_heatmap(chat.young, slot.name="netP", signaling = pathway.show, color.heatmap = "Reds")
  dev.off()
  pdf(file=file.path(OUTPUT_PATH, "plots", paste0(paste("spatial_communication_clusters_heatmap", pathway.show, "pathway", middle, sep="_"),".pdf")), width=9, height=9)
  netVisual_heatmap(chat.middle, slot.name="netP", signaling = pathway.show, color.heatmap = "Reds")
  dev.off()
  pdf(file=file.path(OUTPUT_PATH, "plots", paste0(paste("spatial_communication_clusters_heatmap", pathway.show, "pathway", old, sep="_"),".pdf")), width=9, height=9)
  netVisual_heatmap(chat.old, slot.name="netP", signaling = pathway.show, color.heatmap = "Reds")
  dev.off()
}

print(paste("Done with all plots."))
quit(save="no")
stop("Reached end of script!")

##
# Select single samples for now
chat <- chat_objects$Brain1$AGE_1_17_Brain1_GEX18_A1
chat2 <- chat_objects$Brain1$AGE_2_73_Brain1_GEX19_A1
chat3 <- chat_objects$Brain1$AGE_6_112_Brain1_GEX24_A1

# Show all inferred communications
df.net <- subsetCommunication(chat, slot.name = "net", thresh=0.01)
df.netP <- subsetCommunication(chat, slot.name = "netP", thresh=0.01)
df.net2 <- subsetCommunication(chat2, slot.name = "net", thresh=0.01)
df.netP2 <- subsetCommunication(chat2, slot.name = "netP", thresh=0.01)
df.net3 <- subsetCommunication(chat3, slot.name = "net", thresh=0.01)
df.netP3 <- subsetCommunication(chat3, slot.name = "netP", thresh=0.01)

## Plot and analyse results
# show the spatial plot clusters
#spatialDimPlot(chat, point.size = 1.5)

pathway.show <- "COMPLEMENT"
# show the expression distributions of genes associated with the specific pathway
#spatialFeaturePlot(chat, signaling = pathway.show, do.group = FALSE, do.binary = FALSE, color.heatmap = "Spectral", point.size = 1.3)
#spatialFeaturePlot(chat2, signaling = pathway.show, do.group = FALSE, do.binary = FALSE, color.heatmap = "Spectral", point.size = 1.3)
#spatialFeaturePlot(chat3, signaling = pathway.show, do.group = FALSE, do.binary = FALSE, color.heatmap = "Spectral", point.size = 1.3)

# show the expression distributions of genes associated with the specific L-R pair
#enrichedLR <- extractEnrichedLR(chat, signaling = pathway.show, do.group = FALSE)
#LR.show <- enrichedLR#[,,drop = FALSE] # only show one ligand-receptor pair
#spatialFeaturePlot(chat, pairLR.use =  LR.show, do.group = FALSE, do.binary = TRUE, cutoff = 0.05, point.size = 1.5)

#gg1 <- spatialVisual_scoring(chat, signaling = pathway.show, slot.name = "netP", do.group = FALSE, measure = c("outdeg"), do.binary = FALSE, color.heatmap = "Blues", point.size = 1)
#gg2 <- spatialVisual_scoring(chat, signaling = pathway.show, slot.name = "netP", do.group = FALSE, measure = c("indeg"), do.binary = FALSE, color.heatmap = "Reds", point.size = 1)
#patchwork::wrap_plots(gg1, gg2, ncol =2)

spatialVisual_scoring(chat, signaling = pathway.show, do.group = FALSE, merge = TRUE, do.binary = FALSE, point.size = 1)

#gg1 <- spatialVisual_scoring(chat2, signaling = pathway.show, slot.name = "netP", do.group = FALSE, measure = c("outdeg"), do.binary = FALSE, color.heatmap = "Blues", point.size = 1)
#gg2 <- spatialVisual_scoring(chat2, signaling = pathway.show, slot.name = "netP", do.group = FALSE, measure = c("indeg"), do.binary = FALSE, color.heatmap = "Reds", point.size = 1)
#patchwork::wrap_plots(gg1, gg2, ncol =2)

spatialVisual_scoring(chat2, signaling = pathway.show, do.group = FALSE, merge = TRUE, do.binary = FALSE, point.size = 1)

#gg1 <- spatialVisual_scoring(chat3, signaling = pathway.show, slot.name = "netP", do.group = FALSE, measure = c("outdeg"), do.binary = FALSE, color.heatmap = "Blues", point.size = 1)
#gg2 <- spatialVisual_scoring(chat3, signaling = pathway.show, slot.name = "netP", do.group = FALSE, measure = c("indeg"), do.binary = FALSE, color.heatmap = "Reds", point.size = 1)
#patchwork::wrap_plots(gg1, gg2, ncol =2)

spatialVisual_scoring(chat3, signaling = pathway.show, do.group = FALSE, merge = TRUE, do.binary = FALSE, point.size = 1)

#LR.show <- chat@net$LR.sig[1]
#gg1 <- spatialVisual_scoring(chat, signaling = LR.show, slot.name = "net", do.group = FALSE, measure = c("outdeg"), do.binary = FALSE, color.heatmap = "Blues", point.size = 1)
#gg2 <- spatialVisual_scoring(chat, signaling = LR.show, slot.name = "net", do.group = FALSE, measure = c("indeg"), do.binary = FALSE, color.heatmap = "Reds", point.size = 1)
#patchwork::wrap_plots(gg1, gg2, ncol =2)

netVisual_aggregate(chat, signaling = pathway.show, layout = "circle")
netVisual_aggregate(chat2, signaling = pathway.show, layout = "circle")
netVisual_aggregate(chat3, signaling = pathway.show, layout = "circle")

#netAnalysis_signalingRole_network(
#  chat, signaling = pathway.show, slot.name = "netP",
#  measure = c("outdeg","indeg"), measure.name = c("Sender","Receiver"),
#  width = 8, height = 3, font.size = 10
#)
#netAnalysis_signalingRole_network(
#  chat2, signaling = pathway.show, slot.name = "netP",
#  measure = c("outdeg","indeg"), measure.name = c("Sender","Receiver"),
#  width = 8, height = 3, font.size = 10
#)
#netAnalysis_signalingRole_network(
#  chat3, signaling = pathway.show, slot.name = "netP",
#  measure = c("outdeg","indeg"), measure.name = c("Sender","Receiver"),
#  width = 8, height = 3, font.size = 10
#)

netVisual_heatmap(chat, slot.name="netP", signaling = pathway.show, color.heatmap = "Reds")
netVisual_heatmap(chat2, slot.name="netP", signaling = pathway.show, color.heatmap = "Reds")
netVisual_heatmap(chat3, slot.name="netP", signaling = pathway.show, color.heatmap = "Reds")

#idx.Paracrine <- which(chat@LR$LRsig$annotation=="Secreted Signaling")
#idx.Juxtracrine <- which(chat@LR$LRsig$annotation=="Cell-Cell Contact")
# incoming scores
#g1 <- spatialGiPlot(chat,return.object = F,plot.title = "Incoming hotspot scores of secreted signaling",slot.name = "net",signaling.name = idx.Paracrine,measure = c("indeg"),measure.name = c("incoming"),point.size = 1)
#g2 <- spatialGiPlot(chat,return.object = F,plot.title = "Incoming hotspot scores of cell-cell contact signaling",slot.name = "net",signaling.name = idx.Juxtracrine,measure = c("indeg"),measure.name = c("incoming"),point.size = 1)
#patchwork::wrap_plots(g1, g2, ncol = 2)


#chat <- spatialGiPlot(chat,plot.title = "Secreted Signaling",slot.name = "net",signaling.name = idx.Paracrine,measure = c("indeg"),measure.name = c("incoming"),show.plot = FALSE)
#chat <- spatialGiPlot(chat,plot.title = "Cell-Cell Contact",slot.name = "net",signaling.name = idx.Juxtracrine,measure = c("indeg"),measure.name = c("incoming"),show.plot = FALSE)
#chat@meta <- chat@meta %>%
#  mutate(SecretedHotspot = Getis.Ord.Gi.Secreted.Signaling*(Getis.Ord.Gi.P.Secreted.Signaling<0.05)) %>%
#  mutate(SecretedHotspot = ifelse(SecretedHotspot > 0, "Hot", ifelse(SecretedHotspot < 0, "Cold", "Other")))
#spatialDimPlot(chat,group.by = "SecretedHotspot",point.size = 1.5, color.use = c("Cold"="#2171b5", "Hot"="#cb181d", "Other"="#E5E5E5"))

#spatialLeePlot(chat,group.by2 = "SecretedHotspot",cutoff.Lee = 0.05, y.levels = c("Hot","Cold","Other"))


#g1 <- rankNet(chat, mode = "single", slot.name = "netP", measure = "weight", signaling.type = "Secreted Signaling",title = "Secreted Signaling")
#g2 <- rankNet(chat, mode = "single", slot.name = "netP", measure = "weight", signaling.type = "ECM-Receptor",title = "ECM-Receptor")
#g3 <- rankNet(chat, mode = "single", slot.name = "netP", measure = "weight", signaling.type = "Cell-Cell Contact",title = "Cell-Cell Contact")
#patchwork::wrap_plots(g1, g2, g3, ncol = 3)

#netAnalysis_contribution(chat, signaling = pathway.show)

#Genes <- extractEnrichedLR(chat, signaling = pathway.show, do.group = FALSE, geneLR.return = TRUE)$geneLR
#mat1 <- t(as.matrix(chat@data[Genes,]))

#indeg <- chat@net$centr.cell['indeg',,]
#LR.pairs <- extractEnrichedLR(chat, signaling = pathway.show, do.group = FALSE)$interaction_name
#mat2 <- indeg[,LR.pairs]

#spatialLeePlot(chat, group.by2 = mat2, group.by1 = mat1, lw.type = "interaction.range")

# choose the rank K first
# chat <- identifyCellTopics(chat,slot.name = "net",pattern = "incoming", nmf.k = seq(8,20,4))
# then perform cell topic analysis
#topic.k = 12
#chat <- identifyCellTopics(chat,slot.name = "net",pattern = "incoming",topic.k = topic.k, verbose=FALSE)
#chat2 <- identifyCellTopics(chat2,slot.name = "net",pattern = "incoming",topic.k = topic.k, verbose=FALSE)
#chat3 <- identifyCellTopics(chat3,slot.name = "net",pattern = "incoming",topic.k = topic.k, verbose=FALSE)

#spatialTopicPlot(
#  chat,
#  pattern = "incoming",
#  color.heatmap = "Reds",
#  show.legend = FALSE,
#  point.size = 1.3,
#  ncol = topic.k/2
#)

#spatialTopicPlot(
#  chat2,
#  pattern = "incoming",
#  color.heatmap = "Reds",
#  show.legend = FALSE,
#  point.size = 1.3,
#  ncol = topic.k/2
#)

#netVisual_TopicComposition(
#  chat,
#  x.group = NULL, # use cell type annotations
#  y.group = "topicIn",
#  cluster.rows = TRUE
#)

#netVisual_TopicComposition(
#  chat2,
#  x.group = NULL, # use cell type annotations
#  y.group = "topicIn",
#  cluster.rows = TRUE
#)

#netVisual_TopicSignaling(
#  chat,
#  pattern = "incoming",
#  ncol = topic.k/2
#)

#netVisual_TopicSignaling(
#  chat2,
#  pattern = "incoming",
#  ncol = topic.k/2
#)

#readr::write_rds(chat,file = "./results/chat_Downstream.rds")
## END of per-sample analysis

## Step III: Perform condition comparison from replicate-grouped analysis
## EXPERIMENTAL

# Merge all young and old objects from the same tissue
object.list <- list(Young=chat_objects$Brain1$AGE_1_17_Brain1_GEX18_A1, Old=chat_objects$Brain1$AGE_15_112_Brain1_GEX32_A1)

# Note: Crashes with >2 samples because only two replicates are expected... implementation bug in SpatialCellChat!
chat.merged <- mergeSpatialCellChat(object.list, add.names = names(object.list))

# Part I: Identify altered interactions and cell populations
gg1 <- compareInteractions(chat.merged, show.legend = F, group = c(1,2))
gg2 <- compareInteractions(chat.merged, show.legend = F, group = c(1,2), measure = "weight")
gg1 + gg2

# (A) Circle plot
par(mfrow = c(1,2), xpd=TRUE)
netVisual_diffInteraction(chat.merged, weight.scale = T)
netVisual_diffInteraction(chat.merged, weight.scale = T, measure = "weight")

# (B) Heatmap
gg1 <- netVisual_heatmap(chat.merged)
gg2 <- netVisual_heatmap(chat.merged, measure = "weight")
gg1 + gg2 # shows an error?!

#cowplot::plot_grid(ComplexHeatmap::draw(gg1),ComplexHeatmap::draw(gg2))

# (C) Circle plot for each data set
weight.max <- getMaxWeight(object.list, attribute = c("idents","count"))
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$count, weight.scale = T, label.edge= F, edge.weight.max = weight.max[2], edge.width.max = 12, title.name = paste0("Number of interactions - ", names(object.list)[i]))
}

# Compare the major sources and targets in a 2D space
# (A) Identify cell populations with significant changes in sending or receiving signals
num.link <- sapply(object.list, function(x) {rowSums(x@net$count) + colSums(x@net$count)-diag(x@net$count)})
weight.MinMax <- c(min(num.link), max(num.link)) # control the dot size in the different datasets
gg <- list()
for (i in 1:length(object.list)) {
  gg[[i]] <- netAnalysis_signalingRole_scatter(object.list[[i]], title = names(object.list)[i], weight.MinMax = weight.MinMax)
}
patchwork::wrap_plots(plots = gg)

# Part II: Identify altered signaling with distinct network architecture and interaction strength
# Identify signaling groups based on their functional similarity
chat.merged <- computeNetSimilarityPairwise(chat.merged, type = "functional")

#
chat.merged <- netEmbedding(chat.merged, type = "functional") # requires python umap-learn!

#
chat.merged <- netClustering(chat.merged, type = "functional")

# Visualization in 2D-space
netVisual_embeddingPairwise(chat.merged, type = "functional", label.size = 3.5)

#
rankSimilarity(chat.merged, type = "functional")

# Identify altered signaling with distinct interaction strength
# (A) Compare the overall information flow of each signaling pathway or ligand-receptor pair
gg1 <- rankNet(chat.merged, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = NULL, stacked = T, do.stat = TRUE)
gg2 <- rankNet(chat.merged, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = NULL, stacked = F, do.stat = TRUE)

gg1 + gg2

# Part III: Identify the up-gulated and down-regulated signaling ligand-receptor pairs
# Identify dysfunctional signaling by comparing the communication probabities
netVisual_bubble(chat.merged, sources.use = 4, targets.use = c(5:11),  comparison = c(1, 2), angle.x = 45) # ??!??!

gg1 <- netVisual_bubble(chat.merged, sources.use = 4, targets.use = c(5:11),  comparison = c(1, 2), max.dataset = 2, title.name = "Increased signaling in LS", angle.x = 45, remove.isolate = T)
gg2 <- netVisual_bubble(chat.merged, sources.use = 4, targets.use = c(5:11),  comparison = c(1, 2), max.dataset = 1, title.name = "Decreased signaling in LS", angle.x = 45, remove.isolate = T)
gg1 + gg2

# Identify dysfunctional signaling by using differential expression analysis

# define a positive dataset, i.e., the dataset with positive fold change against the other dataset
pos.dataset = "Old"
# define a char name used for storing the results of differential expression analysis
features.name = paste0(pos.dataset, ".merged")

# perform differential expression analysis
# Of note, compared to CellChat version < v2, CellChat v2 now performs an ultra-fast Wilcoxon test using the presto package, which gives smaller values of logFC. Thus we here set a smaller value of thresh.fc compared to the original one (thresh.fc = 0.1). Users can also provide a vector and dataframe of customized DEGs by modifying the cellchat@var.features$LS.merged and cellchat@var.features$LS.merged.info. 
chat.merged <- identifyOverExpressedGenes(chat.merged, group.dataset = "datasets", pos.dataset = pos.dataset, features.name = features.name, only.pos = FALSE, thresh.pc = 0.1, thresh.fc = 0.05,thresh.p = 0.05) 

# map the results of differential expression analysis onto the inferred cell-cell communications to easily manage/subset the ligand-receptor pairs of interest
net <- netMappingDEG(chat.merged, features.name = features.name)
# extract the ligand-receptor pairs with upregulated ligands
net.up <- subsetCommunication(chat.merged, net = net, datasets = "Old",ligand.logFC = 0.05, receptor.logFC = NULL)
# extract the ligand-receptor pairs with upregulated ligands and upregulated receptors in the other sample
net.down <- subsetCommunication(chat.merged, net = net, datasets = "Young",ligand.logFC = -0.05, receptor.logFC = NULL)

gene.up <- extractGeneSubsetFromPair(net.up, chat.merged)
gene.down <- extractGeneSubsetFromPair(net.down, chat.merged)

# Visualize the identified up-regulated and down-regulated signaling ligand-receptor pairs

# (C) Wordcloud plot
computeEnrichmentScore(net.down, species = 'human', variable.both = TRUE) # Error: Needs wordcloud package
computeEnrichmentScore(net.up, species = 'human', variable.both = TRUE)

# Part IV: Visually compare cell-cell communication using Hierarchy plot, Circle plot or Chord diagram
# Circle diagrams
pathways.show <- c("COMPLEMENT")
weight.max <- getMaxWeight(object.list, slot.name = c("netP"), attribute = pathways.show) # control the edge weights across different datasets
pdf(file.path(OUTPUT_PATH, "plots", "SpatialCellChat_COMPLEMENT_Pathway_paired_circle_Kidney.pdf"), width = 17, height=8)
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_aggregate(object.list[[i]], signaling = pathways.show, layout = "circle", edge.weight.max = weight.max[1], edge.width.max = 10, signaling.name = paste(pathways.show, names(object.list)[i]))
}
dev.off()

# Heatmaps
pathways.show <- c("COMPLEMENT")
par(mfrow = c(1,2), xpd=TRUE)
ht <- list()
for (i in 1:length(object.list)) {
  ht[[i]] <- netVisual_heatmap(object.list[[i]], signaling = pathways.show, color.heatmap = "Reds",title.name = paste(pathways.show, "signaling ",names(object.list)[i]))
}

ComplexHeatmap::draw(ht[[1]] + ht[[2]], ht_gap = unit(0.5, "cm"))

# Chord diagrams
pathways.show <- c("COMPLEMENT")
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_aggregate(object.list[[i]], signaling = pathways.show, layout = "chord", signaling.name = paste(pathways.show, names(object.list)[i])) # Throws an error: not enough space for cells at track index '1'.
}

# Part V: Compare the signaling gene expression distribution between different datasets
chat.merged@meta$datasets = factor(chat.merged@meta$datasets, levels = c("Old", "Young")) # set factor level
plotGeneExpression(chat.merged, signaling = "COMPLEMENT", split.by = "datasets", colors.ggplot = T, type = "violin")

# Save the final merged CellChat object
#save(chat.merged, file = "merged.rds")
