# Faceted loading panels shared by the pancreas and 1000 Genomes analyses.
# Rows of L and entries of group are in the same sample order.
ica_loading_panels <- function(L, labels, group, sample_order, palette,
                               legend_title, title, panel_order = seq_len(ncol(L)),
                               max_panels = 25L, point_size = 0.5, legend_point_size = 3,
                               posterior_mean = NULL) {
  stopifnot(length(labels) == ncol(L), length(group) == nrow(L),
            length(sample_order) == nrow(L), max_panels >= 1L)
  labels <- make.unique(labels)
  ordered_labels <- labels[panel_order]
  df <- data.frame(
    rank = rep(seq_len(nrow(L)), ncol(L)),
    group = rep(group[sample_order], ncol(L)),
    loading = as.vector(L[sample_order, , drop = FALSE]),
    component = factor(rep(labels, each = nrow(L)), levels = ordered_labels)
  )
  if (!is.null(posterior_mean)) {
    stopifnot(identical(dim(posterior_mean), dim(L)))
    df$posterior_mean <- as.vector(posterior_mean[sample_order, , drop = FALSE])
  }
  pages   <- split(ordered_labels, ceiling(seq_along(ordered_labels) / max_panels))
  n_pages <- length(pages)
  make_one_plot <- function(pg_labels, pg_title) {
    df_pg <- df[df$component %in% pg_labels, ]
    df_pg$component <- factor(as.character(df_pg$component), levels = pg_labels)
    plot <- ggplot(df_pg, aes(x = rank, y = loading, color = group)) +
      geom_point(size = point_size, alpha = 0.7) +
      geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
      facet_wrap(~ component, ncol = 5, scales = "free_y") +
      scale_color_manual(values = palette) +
      labs(x = NULL, y = "Loading", color = legend_title, title = pg_title) +
      theme_bw(base_size = 10) +
      theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
            strip.text = element_text(size = 7, margin = margin(2, 0, 2, 0)),
            strip.background = element_rect(fill = "grey90", color = NA),
            legend.position = "bottom") +
      guides(color = guide_legend(override.aes = list(size = legend_point_size, alpha = 1)))
    if (!is.null(posterior_mean)) {
      plot <- plot +
        geom_point(aes(y = posterior_mean, shape = "Posterior mean"),
                   color = "grey15", size = point_size + 0.3, stroke = 0.35, alpha = 0.65) +
        scale_shape_manual(name = NULL, values = c("Posterior mean" = 1)) +
        guides(shape = guide_legend(override.aes = list(size = legend_point_size, alpha = 1)))
    }
    plot
  }
  lapply(seq_along(pages), function(i) {
    pg_title <- if (n_pages > 1) paste0(title, " (", i, "/", n_pages, ")") else title
    make_one_plot(pages[[i]], pg_title)
  })
}
