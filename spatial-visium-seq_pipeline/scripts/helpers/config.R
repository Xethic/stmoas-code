## Helpers for getting the most specific configurations in a YAML config
## sample > tissue > default
get_parameters <- function(config, tissue, sample = NULL) {
  # Get the most specific configuration values (default < tissue < sample)
  new_config <- config$default
  # TODO: For now, for Brain1-5, remove the number at the end to map it to Brain
  tissue <- gsub("\\d+$", "", tissue)
  # A bit hacky but works for now
  config_tissue <- tryCatch(config$tissue[lapply(config$tissue, function(x) {x$name == tissue}) %>%
                                    unlist()][[1]]$parameters, error = function(e) list())
  new_config <- modifyList(config$default, config_tissue)
  if (!is.null(sample)) {
    config_sample <- tryCatch(config$sample[lapply(config$sample, function(x) {x$name == sample}) %>%
                                     unlist()][[1]]$parameters, error = function(e) list())
    new_config <- modifyList(new_config, config_sample)
  }
  return(new_config)
}
