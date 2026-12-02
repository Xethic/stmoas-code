#"""
#Plot the expression of a single gene (in a common plot and optionally individually)
#
# Plot a single gene in an integrated sample
plot_single_gene_integrated <- function(integrated_seurat,
                                        ncol = 5,
                                        group_var = NULL,
                                        gene = "C4b",
                                        image_alpha = 0, alpha = c(1, 1),
                                        tissue_name = "Tissue",
                                        plot_individual = FALSE) {
  # Count groups, number per groups
  groups <- tibble(
    Sample = integrated_seurat$orig.ident %>% unique(),
    Group = word(Sample, start = 4, end = 4, sep = "_"))
  group_names <- groups$Group %>% unique()
  max_samples_per_group <- groups %>% dplyr::count(Group) %>% pull(n) %>% max()
  max_expr <- ceiling(max(integrated_seurat@assays$SCT@data[gene,]))
  
  # Put only ncol many plots side by side in a figure, otherwise create multiple figures
  for (plot_index in 1:ceiling(max_samples_per_group / ncol)) {
    # One wrap_plots per line: consists of label + SpatialDimPlot per sample
    print(paste0("Plot index: ", plot_index))
    group_range <- groups %>% pull(Group) %>% unique() %>% length() %>% 1:.
    current_plots <- vector('list', length(group_range))
    for (group_index in group_range) {
      current_plots[[group_index]] <- local({
        group_index <- group_index
        # Pre-fill plots with dummy placeholders and replace by reals if they exist
        plots <- vector('list', ncol)
        for (i in 1:ncol) {
          plots[[i]] <- local({
            p <- ggplot() + geom_blank()
            print(p)
          })
        }
        start_sample_index <- ncol * (plot_index - 1)
        for (sample_index in 1:ncol) {
          plots[[start_sample_index + sample_index]] <- local({
            group_index <- group_index
            sample_index <- start_sample_index + sample_index
            sample_name <- as.character((groups %>%
                                           filter(Group == group_names[group_index]))$Sample[sample_index])
            p <- SpatialFeaturePlot(integrated_seurat,
                                    features = c(gene),
                                    images = sample_name, crop = FALSE,
                                    ncol = 1, image.alpha = image_alpha, alpha = alpha) +
              labs(caption = word(sample_name, start=1, end=4, sep="_"))
            if (plot_individual) {
              ggsave(file.path(OUTPUT_PATH, "gene", gene,
                               paste0(tissue_name, "_INF_", word(sample_name, start=2, end=2, sep="_"), "_",
                                      as.character(group_names[group_index]), "_3mo_", gene, ".png")),
                     plot = p +
                       scale_fill_viridis_c(limits = c(0.0, max_expr), breaks = c(0.0, max_expr/2, max_expr),
                                            option = "mako", direction=-1) +
                       theme(legend.key.size = unit(0.3, 'cm'), legend.text = element_text(size=5)),
                     width = 5, height = 5)
            }
            print(p)
          })
        }
        # Iterate over plots (samples)
        print(wrap_plots(
          textGrob((groups$Group %>% unique())[group_index], rot = 90),
          wrap_plots(plots, ncol = ncol)) + plot_layout(widths = c(.1,1.5)))
      })
    }
    p_total <- wrap_plots(current_plots, ncol = 1) &
      scale_fill_viridis_c(limits = c(0.0, max_expr), breaks = c(0.0, max_expr/2, max_expr),
                           option = "mako", direction=-1) &
      theme(legend.key.size = unit(0.3, 'cm'), legend.text = element_text(size=5))
    ggsave(file.path(OUTPUT_PATH, paste0(tissue_name, "_", gene, "_", plot_index, ".png")), plot = p_total)
  }
}

plot_SpatialDimPlot_clean <- function(obj, title=waiver(), cols=NULL,  ncol=1, text.size=10, stroke=0.25, plot_titles=list(), ...) {
  pltlst <- SpatialDimPlot(obj, cols=cols, ncol=ncol, stroke=stroke, ..., combine=F)
  pltlst <- lapply(pltlst, function(plt) {
    plt$layers[[1]]$show.legend=T
    return(plt)
  })
  return((wrap_plots(pltlst, ncol=ncol) &
            scale_fill_manual(values = cols, drop=F) &
            ggtitle("") &
            theme(plot.title = element_text(size=text.size), legend.text = element_text(size=text.size), plot.tag.position = "topleft") &
            guides(fill = guide_legend(title=title, override.aes = list(size = 3, stroke=stroke)))) + plot_layout(guides="collect") + plot_annotation(tag_levels=list(paste(plot_titles[[1]], plot_titles[[2]]))))
}

plot_SpatialFeaturePlot_clean <- function(obj, title=waiver(),  ncol=1, text.size=10, stroke=0.25, plot_titles=list(), direction="vertical", keep_legend=NULL, ...) {
  pltlst <- SpatialFeaturePlot(obj, ncol=ncol, stroke=stroke, ..., combine=F)
  pltlst <- lapply(pltlst, function(plt) {
    plt$layers[[1]]$show.legend=T
    return(plt)
  })
  plt <- wrap_plots(pltlst, ncol=ncol) &
            ggtitle("") &
            theme(plot.title = element_text(size=text.size), legend.text = element_text(size=text.size), plot.tag.position = "topleft") &
            #scale_fill_distiller(palette="GnBu", direction=1) &
            guides(fill = guide_colorbar(title=title, direction=direction))
  if(!is.null(keep_legend)) {
    for(i in 1:length(plt)) {
      if(!(i %in% keep_legend)) {
        plt[[i]] <- plt[[i]] + theme(legend.position = "none")
      }
    }
  }
  return(plt + plot_layout(guides="collect") + plot_annotation(tag_levels=list(paste(plot_titles[[1]], plot_titles[[2]]))))
}
