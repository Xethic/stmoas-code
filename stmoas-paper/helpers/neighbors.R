# Get the neighbors at the distance n for a given set of starter spots
# Adds a "Ring" column with the distance to the starting spots
get_neighbors <- function(starting_spots, seurat_obj, image_name, max_distance=1) {
  ROW_MIN = 0
  ROW_MAX = 77
  # For even rows: cols from 0 - 126 (even numbers), for uneven rows: 1-127 (odd numbers)
  COL_MIN = 0
  COL_MAX = 127
  
  # Name to coordinate mapping
  coord_map <- seurat_obj@images[[image_name]]@coordinates %>%
    rownames_to_column(var = "cell_id") %>% select(cell_id, tissue, row, col)
  
  neighbor_ring <- function(current_spots, remaining_rings, already_found_spots) {
    current_spots <- coord_map %>% filter(cell_id %in% current_spots)
    
    neighbor_spots <- bind_rows(
      tibble(row = current_spots$row-1, col = current_spots$col-1, tissue = current_spots$tissue),
      tibble(row = current_spots$row-1, col = current_spots$col+1, tissue = current_spots$tissue),
      tibble(row = current_spots$row, col = current_spots$col-2, tissue = current_spots$tissue),
      tibble(row = current_spots$row, col = current_spots$col+2, tissue = current_spots$tissue),
      tibble(row = current_spots$row+1, col = current_spots$col-1, tissue = current_spots$tissue),
      tibble(row = current_spots$row+1, col = current_spots$col+1, tissue = current_spots$tissue)
    ) %>%
      # Count neighbors only once (when common neighbors of starting points)
      distinct(row, col) %>%
      # Filter out spots outside of the assay and tissue (automatic for filtered Seurat)
      filter(ROW_MIN <= row, row <= ROW_MAX, COL_MIN <= col, col < COL_MAX) %>%
      # Transform back to cell names
      left_join(coord_map) %>%
      # Remove starting points
      filter(!is.na(cell_id), !(cell_id %in% already_found_spots)) %>%
      pull(cell_id)
  }
  
  current_spots <- starting_spots
  already_found_spots <- starting_spots
  
  # Level == 0: original spots
  results <- list(`0` = starting_spots, `all` = starting_spots)
  current_ring <- 1
  if (!("Ring" %in% colnames(seurat_obj@meta.data))) {
    print("Ring not found")
    seurat_obj$Ring <- NA
  }
  seurat_obj$Ring <- ifelse(colnames(seurat_obj) %in% starting_spots, 0, seurat_obj$Ring)
  
  while (max_distance > 0) {
    results[[as.character(current_ring)]] <- neighbor_ring(current_spots,
                  remaining_rings = max_distance,
                  already_found_spots = already_found_spots)
    results$all <- c(results$all, results[[as.character(current_ring)]]) %>% unique()
    # Prepare next iteration
    current_spots <- results[[as.character(current_ring)]]
    already_found_spots <- results$all
    seurat_obj$Ring <- ifelse(colnames(seurat_obj) %in% results[[as.character(current_ring)]], current_ring, seurat_obj$Ring)
    current_ring <- current_ring + 1
    max_distance <- max_distance - 1
  }
  
  # Add a column of the "ring" to the Seurat object
  
  
  return(seurat_obj)
}
