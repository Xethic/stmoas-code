#
#
library(Seurat)
library(tidyverse)
library(patchwork)
library(yaml)
library(SPARK)

# Monkey-patching this (not a real fix, but ignoring projection kernel if there is an error)
sparkx <- function(count_in,locus_in,X_in=NULL,numCores=1,option="mixture",verbose=TRUE){
  if(is(count_in,"matrix")){
    raw_count_mat 	<- as(as.matrix(count_in), "sparseMatrix")
  }else if(is(count_in,"vector")){
    raw_count_mat 	<- as(t(as.matrix(count_in)), "sparseMatrix")
  }else if(is(count_in,"sparseMatrix")){
    raw_count_mat 	<- count_in
  }else{
    stop("counts has to be of following forms: vector,matrix or sparseMatrix")
  }
  rm(count_in)
  
  locus_in 		<- as.matrix(locus_in)
  
  totalcount 		<- as.vector(sp_sums_Rcpp(raw_count_mat))
  keep_cell_idx 	<- which(totalcount!=0)
  
  count_mat 		<- raw_count_mat[,keep_cell_idx]
  fil_loc 		<- locus_in[keep_cell_idx,]
  
  if(!is.null(X_in)){
    X_in <- X_in[keep_cell_idx,]
  }
  rm(raw_count_mat)
  
  keep_gene_idx   <- which(as.vector(sp_sums_Rcpp(count_mat,rowSums=TRUE))!=0)
  count_mat 		<- count_mat[keep_gene_idx,]
  
  numGene 		<- nrow(count_mat)
  numCell			<- ncol(count_mat)
  
  cat(paste("## ===== SPARK-X INPUT INFORMATION ==== \n"))
  cat(paste("## number of total samples:", numCell,"\n"))
  cat(paste("## number of total genes:", numGene,"\n"))
  if(numCores>1){
    cat(paste("## Running with",numCores,"cores \n"))
  }else{
    cat(paste("## Running with single core, may take some time \n"))
  }
  
  GeneNames 			<- rownames(count_mat)
  if(sum(is.na(GeneNames))>0){GeneNames[is.na(GeneNames)]<- "NAgene"}
  
  sparkx_list <- list()
  icount 	= 0
  if(option=="mixture"){
    cat(paste0("## Testing With Projection Kernel\n"))
    final_location 			<- fil_loc
    res <- sparkx.sk(count_mat,final_location,X_mat=X_in,mc_cores=numCores,verbose= verbose)
    # Bug: seems to something like that? http://blog.phytools.org/2013/07/complex-numbers-in-r-and-new-version-of.html
    if (!is.numeric(res$pval)) {
      cat("Ran into this weird case of getting an error instead of p-vals!\n")
    } else {
      icount = icount + 1
      sparkx_list[[icount]] 	<- res
    }
    rm(final_location)
    
    for(iker in 1:5){
      icount = icount + 1
      cat(paste0("## Testing With Gaussian Kernel ",iker,"\n"))
      final_location 			<- apply(fil_loc,2,transloc_func,lker=iker,transfunc="gaussian")
      sparkx_list[[icount]] 	<- sparkx.sk(count_mat,final_location,X_mat=X_in,mc_cores=numCores,verbose= verbose)
      rm(final_location)
    }
    
    for(iker in 1:5){
      icount = icount + 1
      cat(paste0("## Testing With Cosine Kernel ",iker,"\n"))
      final_location 			<- apply(fil_loc,2,transloc_func,lker=iker,transfunc="cosine")
      sparkx_list[[icount]] 	<- sparkx.sk(count_mat,final_location,X_mat=X_in,mc_cores=numCores,verbose= verbose)
      rm(final_location)
    }
    if (length(sparkx_list) == 10) {
      names(sparkx_list) <- c(paste0("gaus",1:5),paste0("cos",1:5))
    } else {
      names(sparkx_list) <- c("projection",paste0("gaus",1:5),paste0("cos",1:5))
    }

  }else if(option=="single"){
    cat(paste0("## Testing With Projection Kernel\n"))
    icount = icount + 1
    # scaled_location 	<- apply(fil_loc,2,scale)
    final_location 	<- fil_loc
    
    sparkx_list[[icount]] 	<- sparkx.sk(count_mat,final_location,X_mat=X_in,mc_cores=numCores,verbose= verbose)
    rm(final_location)
    names(sparkx_list) <- c("projection")
  }else{
    stop("option should be one of following: single or mixture")
  }
  
  
  allstat 	<- sapply(sparkx_list,function(x){x$stat})
  allpvals 	<- sapply(sparkx_list,function(x){x$pval})
  
  rownames(allstat) <- rownames(allpvals) <- GeneNames
  comb_pval 	<- apply(allpvals,1,ACAT)
  pBY 		<- p.adjust(comb_pval,method="BY")
  
  joint_pval 	<- cbind.data.frame(combinedPval=comb_pval,adjustedPval=pBY)
  
  final_res 	<- list(stats=allstat,res_stest=allpvals,res_mtest=joint_pval)
  return(final_res)
}



set.seed(1)

if (exists("snakemake")) {
  # In- and output parameters from Snakemake
  sample_path <- snakemake@input[["spatial_sample"]]

  svg_outpath <- snakemake@output[["svg_path"]]
} else {
  # Quick & dirty reuse of the script outside of the Snakemake pipeline
  args <- commandArgs(trailingOnly = TRUE)
  sample_path <- args[1]

  svg_outpath <- args[2]
}

if (!file.exists(svg_outpath)) {
  dir.create(svg_outpath, recursive = TRUE)
}

sample <- readRDS(sample_path)

DefaultAssay(sample) <- "SCT" # Spatial has more genes (but many lowly expressed)
raw_counts <- GetAssayData(sample, slot = "counts", assay = "SCT")

# Assume it's a single sample, so take the first image
tissue_coords <- sample@images[[1]]@coordinates[colnames(raw_counts),]
location <- tibble(x = tissue_coords$col,
                y = tissue_coords$row,
                total_counts = sample$nCount_Spatial) %>%
    as.matrix()
rownames(location) <- colnames(raw_counts)

sparkX <- sparkx(raw_counts, location, numCores=10, option="mixture")
saveRDS(sparkX, file.path(svg_outpath, "sparkX_results.Rds"))
write_csv(sparkX$res_mtest %>% rownames_to_column(var = "gene_symbol"), file.path(svg_outpath, "sparkX_pvals.csv"))

svg_top10 <- sparkX$res_mtest %>% slice_min(adjustedPval, n = 10, with_ties = FALSE)
p <- SpatialFeaturePlot(sample, features = rownames(svg_top10), ncol = 5, image.alpha = 0, crop = FALSE)
ggsave(file.path(svg_outpath, "sparkX_top10.png"), plot = p, width = 10, height = 6)
