#
# Helpers for getting the most specific configurations in a YAML config
get_parameters <- function(config, tissue, sample = NULL) {
  # Get the most specific configuration values (default < tissue < sample)
  new_config <- config$default
  # A bit hacky but works for now
  config_tissue <- tryCatch(config$tissue[lapply(config$tissue, function(x) {x$name == tissue}) %>%
                                    unlist()][[1]]$parameters, error = function(e) list())

  print(config_tissue)
  new_config <- modifyList(config$default, config_tissue)
  if (!is.null(sample)) {
    config_sample <- tryCatch(config$sample[lapply(config$sample, function(x) {x$name == sample}) %>%
                                     unlist()][[1]]$parameters, error = function(e) list())
    new_config <- modifyList(new_config, config_sample)
  }
  return(new_config)
}

get_resolution <- function(config, tissue_name, bin_size_value) {
  for (tissue in config$tissue) {
    if (tissue$name == tissue_name) {
      for (bin in tissue$bin_sizes) {
        if (toString(bin$bin_size) == toString(bin_size_value)) {
          return(bin$parameters$clustering$resolution)
        }
      }
      stop(paste("bin_size", bin_size_value, "not found for tissue", tissue_name))
    }
  }
  stop(paste("Tissue", tissue_name, "not found"))
}

get_filtering_paramters <- function(config, tissue_name, bin_size_value) {
  for (tissue in config$tissue) {
    if (tissue$name == tissue_name) {
      for (bin in tissue$bin_sizes) {
        if (toString(bin$bin_size) == toString(bin_size_value)) {
          return(bin$parameters$filtering)
        }
      }
      stop(paste("bin_size", bin_size_value, "not found for tissue", tissue_name))
    }
  }
  stop(paste("Tissue", tissue_name, "not found"))
}