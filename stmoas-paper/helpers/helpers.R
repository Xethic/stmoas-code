require(pals)
require(Seurat)
require(SeuratObject)
require(ggplot2)
require(patchwork)
require(dplyr)

# Split a group_by tibble into a named list
named_group_split <- function(.tbl, ...) {
  grouped <- group_by(.tbl, ...)
  names <- rlang::inject(paste(!!!group_keys(grouped), sep = " / "))
  
  grouped %>% 
    group_split() %>% 
    rlang::set_names(names)
}

# Numeric age to categorical
recode_age <- function(ages) {
  return(fct_recode(as_factor(ages), Young = "17", Middle = "73", Old = "112"))
}

recode_group <- function(groups) {
  return(fct_recode(as_factor(groups), Controls = "ctrl", `Day 6` = "day6"))
}

# Seurat rotate and flip images
# From https://github.com/satijalab/seurat/issues/2702

# Rotation helper functions
# flip_angle %in% c(0, 90, 180, -90, 270, "Hf", "Vf")
rotimat <- function (foo, rotation) {
  if (!is.matrix(foo)) {
    cat("Input is not a matrix")
    return(foo)
  }
  if (!(rotation %in% c(0, 90, 180, -90, 270, "Hf", "Vf"))) {
    cat("Rotation should be either 90, 180, -90, 270, Hf, Vf\n")
    return(foo)
  }
  if (rotation == "180") {
    foo <- foo %>% 
      .[, dim(.)[2]:1] %>%
      .[dim(.)[1]:1, ]
  }
  if (rotation == "Hf") {
    foo <- foo %>%
      .[, dim(.)[2]:1]
  }
  
  if (rotation == "Vf") {
    foo <- foo %>%
      .[dim(.)[1]:1, ]
  }
  if (rotation %in% c(-90, 270)) {
    foo = t(foo)
    foo <- foo %>%
      .[dim(.)[1]:1, ]
  }
  if (rotation == 90) {
    foo = t(foo)
    foo <- foo %>%
      .[, dim(.)[2]:1]
  }
  return(foo)
}

# Slide: Can be an index or an image name
# TODO: can write slide/rotation to take an array
rotateSeuratImage <- function (spatialSeurat, slide = 1, rotation="Vf") {
  if(!(rotation %in% c(0, 90, 180, -90, 270, "Hf", "Vf"))){
    cat("Rotation should be either 0, 90, 180, -90, 270, Hf, Vf\n")
    return(NULL)
  } else {
    seurat.visium = spatialSeurat
    ori.array = (seurat.visium@images)[[slide]]@image
    img.dim = dim(ori.array)[1:2]/(seurat.visium@images)[[slide]]@scale.factors$lowres
    new.mx <- c()  
    # transform the image array
    for (rgb_idx in 1:3){
      each.mx <- ori.array[,,rgb_idx]
      each.mx.trans <- rotimat(each.mx, rotation)
      new.mx <- c(new.mx, list(each.mx.trans))
    }
    
    # construct new rgb image array
    new.X.dim <- dim(each.mx.trans)[1]
    new.Y.dim <- dim(each.mx.trans)[2]
    new.array <- array(c(new.mx[[1]],
                         new.mx[[2]],
                         new.mx[[3]]), 
                       dim = c(new.X.dim, new.Y.dim, 3))
    
    # swap old image with new image
    seurat.visium@images[[slide]]@image <- new.array
    
    # step4: change the tissue pixel-spot index
    img.index <- (seurat.visium@images)[[slide]]@coordinates
    
    # swap index
    if(rotation == "Hf"){
      seurat.visium@images[[slide]]@coordinates$imagecol <- img.dim[2]-img.index$imagecol
    }
    
    if(rotation == "Vf"){
      seurat.visium@images[[slide]]@coordinates$imagerow <- img.dim[1]-img.index$imagerow
    }
    
    if(rotation == 180){
      seurat.visium@images[[slide]]@coordinates$imagerow <- img.dim[1]-img.index$imagerow
      seurat.visium@images[[slide]]@coordinates$imagecol <- img.dim[2]-img.index$imagecol
    }
    
    if (rotation %in% c(-90, 270)){
      seurat.visium@images[[slide]]@coordinates$imagerow <- img.dim[2]-img.index$imagecol
      seurat.visium@images[[slide]]@coordinates$imagecol <- img.index$imagerow
    }
    
    if (rotation == 90){
      seurat.visium@images[[slide]]@coordinates$imagerow <- img.index$imagecol
      seurat.visium@images[[slide]]@coordinates$imagecol <- img.dim[1]-img.index$imagerow
    }
    
    return(seurat.visium)
  }  
}

# Replace gene names in different slots of a Seurat object. Run this before integration.
# It only changes @counts, @data and @scale.data in the provided assay.
# Better safe than sorry: explicit name mapping
RenameGenesSeurat <- function(obj, assay = "Spatial", name_mapping = NULL) {
  if (is.null(name_mapping)) {
    cat("New names cannot be NULL")
    return(obj)
  }
  print("Run this before integration. It only changes @counts, @data and @scale.data in the provided assay.")
  Assay <- obj@assays[[assay]]
  print(Assay)
  
  if (nrow(Assay) == length(name_mapping)) {
    # SCT or other transformations may reduce the number of genes, map them correctly for scale.data
    
    if (length(Assay@counts)) Assay@counts@Dimnames[[1]]            <- unname(name_mapping)
    if (length(Assay@data)) Assay@data@Dimnames[[1]]                <- unname(name_mapping)
    if (length(Assay@scale.data)) rownames(Assay@scale.data)        <- name_mapping[rownames(Assay@scale.data)] %>% unname()
  } else {"Unequal gene sets: nrow(Assay) != nrow(newnames)"}
  obj@assays[[assay]] <- Assay
  return(obj)
}

# Function to purge huge command strings from a Seurat object
# See also: https://github.com/satijalab/seurat/issues/5343
ClearSeuratCommands <- function(seuratObj, maxSize = 500000) {
  for (commandName in names(seuratObj@commands)) {
    val <- object.size(x = slot(seuratObj@commands[[commandName]], 'call.string'))
    if (val > maxSize) {
      print(paste0('Clearing call.string for: ', commandName, '. size: ', format(val, units = 'auto')))
      slot(seuratObj@commands[[commandName]], 'call.string') <- ''
    }
  }
  return(seuratObj)
}

# Save a list of data.frames into a target excel sheet, applying common data formatting operations
save.xlsx <- function(dflst, filename, order_by=NULL, decreasing=F, textstyle=openxlsx::createStyle(numFmt = "@"), textcols=1, ...) {
  if(!is.null(order_by)){
    to_write <- lapply(dflst, function(df) {
      return(df[order(df[,order_by], decreasing=decreasing),])
    })
  }
  else {
    to_write <- dflst
  }
  names(to_write) <- gsub("/", "-", names(to_write), fixed=T) # Replace unusual characters, otherwise Excel will complain about corrupt data sheets.
  wb <- write.xlsx(to_write, filename, ...)
  # Modify workbook to format selected names as TEXT to prevent automatic conversion by Excel!
  for(sheet in names(to_write)){
    openxlsx::addStyle(wb = wb, sheet = sheet,
                       rows = 1:(nrow(to_write[[sheet]])+1), cols = textcols,
                       gridExpand = T,
                       style = textstyle)
  }
  # Overwrite previously saved workbook
  openxlsx::saveWorkbook(wb, filename, overwrite = T)
}

FindMarkersAll <- function(sds, return.thresh = 0.05, ...) {
  sds.degs <- lapply(levels(sds), function(ct) {
    degs <- try(FindMarkers(sds, subset.ident = ct, ...), silent=F)
    if(inherits(degs, "try-error")) {
      return(NULL)
    }
    if(!is.null(degs) && nrow(degs) > 0){
      degs$diff_pct <- degs$pct.1 - degs$pct.2
      degs$gene <- rownames(degs)
      degs <- degs[degs$p_val_adj < return.thresh,]
    }
    return(degs)
  })
  names(sds.degs) <- levels(sds)
  return(sds.degs)
}

FindMarkersAllSubset <- function(sds, iterate_subset, filter_by_adj_pvalue=NULL, ...) {
  sds.degs <- pblapply(levels(sds), function(ct) {
    sds.ct <- subset(sds, idents = ct)
    Idents(sds.ct) <- iterate_subset
    sds.ct.degs <- pblapply(levels(sds.ct), function(ct.sub) {
      degs <- FindMarkers(sds.ct, subset.ident = ct.sub, ...)
      if(is.numeric(filter_by_adj_pvalue)) {
        degs <- degs[degs$p_val_adj < filter_by_adj_pvalue,]
      }
      degs$diff_pct <- degs$pct.1 - degs$pct.2
      degs$gene <- rownames(degs)
      if(nrow(degs) == 0) {
        degs$subset.ident <- character(0)
      }
      else {
        degs$subset.ident <- ct.sub
      }
      return(degs)
    }, cl=1)
    names(sds.ct.degs) <- levels(sds.ct)
    return(sds.ct.degs)
  }, cl=1)
  names(sds.degs) <- levels(sds)
  return(sds.degs)
}
