library(dplyr)
library(edgeR)
library(stringr)
library(rhdf5)
library(circlize)
library(cluster)
library(RColorBrewer)
library(tidyr)
library(tibble)
library(ggplot2)
library(ggrepel)
library(grid)

plot_hierarchical_cluster_trajectories <- function(
    z_matrix,
    clusters,
    time_values,
    genes_of_interest = NULL,
    cluster_plot_genes = NULL,
    gene_labels = NULL,
    cluster_colors = NULL,
    gene_colors = NULL,
    cluster_order = NULL,
    cluster_y_limits = NULL,
    ncol_clusters = 3,
    ncol_genes = 3,
    label_genes = TRUE,
    label_cluster_plot_genes = TRUE,
    big_plot_scales = "fixed"
) {
  
  #-----------------------------
  # Inputs
  #-----------------------------
  
  z_matrix <- as.matrix(z_matrix)
  storage.mode(z_matrix) <- "double"
  
  if (is.null(rownames(z_matrix))) {
    stop("z_matrix must have gene IDs as row names.")
  }
  if (is.null(colnames(z_matrix))) {
    stop("z_matrix must have timepoints as column names.")
  }
  if (is.null(names(clusters))) {
    stop("clusters must be a named vector.")
  }
  if (length(time_values) != ncol(z_matrix)) {
    stop("length(time_values) must equal ncol(z_matrix).")
  }
  if (!big_plot_scales %in% c("fixed", "free_y")) {
    stop("big_plot_scales must be 'fixed' or 'free_y'.")
  }
  
  matrix_genes <- rownames(z_matrix)
  matrix_timepoints <- colnames(z_matrix)
  
  cluster_assignments <- as.character(
    clusters[matrix_genes]
  )
  names(cluster_assignments) <- matrix_genes
  
  if (anyNA(cluster_assignments)) {
    stop(
      sum(is.na(cluster_assignments)),
      " genes in z_matrix do not have a cluster assignment."
    )
  }
  
  time_values <- as.character(time_values)
  names(time_values) <- matrix_timepoints
  
  
  #-----------------------------
  # Cluster order
  #-----------------------------
  
  clean_cluster_id <- function(x) {
    sub("^Cluster\\s+", "", as.character(x))
  }
  
  observed_clusters <- unique(cluster_assignments)
  
  if (is.null(cluster_order)) {
    
    numeric_clusters <- suppressWarnings(
      as.numeric(observed_clusters)
    )
    
    cluster_ids <- if (all(!is.na(numeric_clusters))) {
      as.character(sort(numeric_clusters))
    } else {
      sort(observed_clusters)
    }
    
  } else {
    
    cluster_ids <- clean_cluster_id(cluster_order)
    
    if (anyDuplicated(cluster_ids)) {
      stop("cluster_order contains duplicate cluster IDs.")
    }
    
    missing_clusters <- setdiff(
      observed_clusters,
      cluster_ids
    )
    
    extra_clusters <- setdiff(
      cluster_ids,
      observed_clusters
    )
    
    if (length(missing_clusters)) {
      stop(
        "cluster_order is missing: ",
        paste(missing_clusters, collapse = ", ")
      )
    }
    
    if (length(extra_clusters)) {
      stop(
        "cluster_order contains unknown clusters: ",
        paste(extra_clusters, collapse = ", ")
      )
    }
  }
  
  cluster_names <- paste0(
    "Cluster ",
    cluster_ids
  )
  
  #-----------------------------
  # Cluster-specific y-axis limits
  #-----------------------------
  
  if (!is.null(cluster_y_limits)) {
    
    if (!is.list(cluster_y_limits) || is.null(names(cluster_y_limits))) {
      stop(
        "cluster_y_limits must be a named list, e.g. ",
        "list('2' = c(-2, 3), 'Cluster 6' = c(-1, 2))."
      )
    }
    
    names(cluster_y_limits) <- paste0(
      "Cluster ",
      clean_cluster_id(names(cluster_y_limits))
    )
    
    unknown_clusters <- setdiff(
      names(cluster_y_limits),
      cluster_names
    )
    
    if (length(unknown_clusters)) {
      stop(
        "cluster_y_limits contains unknown cluster(s): ",
        paste(unknown_clusters, collapse = ", ")
      )
    }
    
    invalid_limits <- vapply(
      cluster_y_limits,
      function(x) {
        length(x) != 2 ||
          any(!is.finite(x)) ||
          x[1] >= x[2]
      },
      logical(1)
    )
    
    if (any(invalid_limits)) {
      stop(
        "Each element of cluster_y_limits must be ",
        "c(lower, upper), with lower < upper."
      )
    }
  }
  
  #-----------------------------
  # Cluster colours
  #-----------------------------
  
  auto_cluster_colors <- stats::setNames(
    grDevices::hcl.colors(
      length(cluster_names),
      palette = "Dark 3"
    ),
    cluster_names
  )
  
  if (is.null(cluster_colors)) {
    
    cluster_colors <- auto_cluster_colors
    
  } else if (is.null(names(cluster_colors))) {
    
    if (length(cluster_colors) != length(cluster_names)) {
      stop(
        "Unnamed cluster_colors must contain one colour per cluster."
      )
    }
    
    names(cluster_colors) <- cluster_names
    
  } else {
    
    supplied_cluster_colors <- cluster_colors
    
    names(supplied_cluster_colors) <- paste0(
      "Cluster ",
      clean_cluster_id(names(supplied_cluster_colors))
    )
    
    cluster_colors <- auto_cluster_colors
    
    matched <- intersect(
      names(supplied_cluster_colors),
      cluster_names
    )
    
    cluster_colors[matched] <- supplied_cluster_colors[matched]
  }
  
  
  #-----------------------------
  # Genes
  #-----------------------------
  
  genes_of_interest <- if (is.null(genes_of_interest)) {
    character(0)
  } else {
    unique(as.character(genes_of_interest))
  }
  
  # Default: use genes_of_interest on cluster plots too
  if (is.null(cluster_plot_genes)) {
    cluster_plot_genes <- genes_of_interest
  } else {
    cluster_plot_genes <- unique(
      as.character(cluster_plot_genes)
    )
  }
  
  all_requested_genes <- unique(
    c(
      genes_of_interest,
      cluster_plot_genes
    )
  )
  
  present_genes <- all_requested_genes[
    all_requested_genes %in% matrix_genes
  ]
  
  missing_genes <- setdiff(
    all_requested_genes,
    matrix_genes
  )
  
  individual_genes <- genes_of_interest[
    genes_of_interest %in% matrix_genes
  ]
  
  cluster_plot_genes <- cluster_plot_genes[
    cluster_plot_genes %in% matrix_genes
  ]
  
  if (length(missing_genes)) {
    warning(
      "Genes not found in z_matrix: ",
      paste(missing_genes, collapse = ", ")
    )
  }
  
  
  #-----------------------------
  # Gene labels
  #-----------------------------
  
  if (length(present_genes)) {
    
    if (is.null(gene_labels)) {
      
      display_labels <- stats::setNames(
        present_genes,
        present_genes
      )
      
    } else {
      
      if (is.null(names(gene_labels))) {
        stop(
          "gene_labels must be named: gene IDs -> display labels."
        )
      }
      
      display_labels <- as.character(
        gene_labels[present_genes]
      )
      names(display_labels) <- present_genes
      
      missing_labels <- is.na(display_labels) |
        display_labels == ""
      
      display_labels[missing_labels] <-
        present_genes[missing_labels]
    }
    
    duplicated_labels <- duplicated(display_labels) |
      duplicated(display_labels, fromLast = TRUE)
    
    display_labels[duplicated_labels] <- paste0(
      display_labels[duplicated_labels],
      " (",
      names(display_labels)[duplicated_labels],
      ")"
    )
    
  } else {
    
    display_labels <- character(0)
  }
  
  
  #-----------------------------
  # Gene colours
  #-----------------------------
  
  if (length(present_genes)) {
    
    auto_gene_colors <- stats::setNames(
      grDevices::hcl.colors(
        length(present_genes),
        palette = "Dark 3"
      ),
      present_genes
    )
    
    resolved_gene_colors <- auto_gene_colors
    
    if (!is.null(gene_colors)) {
      
      if (is.null(names(gene_colors))) {
        
        if (length(gene_colors) != length(present_genes)) {
          stop(
            "Unnamed gene_colors must contain one colour per requested gene."
          )
        }
        
        resolved_gene_colors <- stats::setNames(
          gene_colors,
          present_genes
        )
        
      } else {
        
        for (gene in present_genes) {
          
          label <- display_labels[[gene]]
          
          if (gene %in% names(gene_colors)) {
            
            resolved_gene_colors[[gene]] <-
              gene_colors[[gene]]
            
          } else if (label %in% names(gene_colors)) {
            
            resolved_gene_colors[[gene]] <-
              gene_colors[[label]]
          }
        }
      }
    }
    
    gene_label_colors <- stats::setNames(
      resolved_gene_colors,
      display_labels[present_genes]
    )
    
  } else {
    
    resolved_gene_colors <- character(0)
    gene_label_colors <- character(0)
  }
  
  
  #-----------------------------
  # Long-format data
  #-----------------------------
  
  trajectory_df <- as.data.frame(z_matrix) |>
    tibble::rownames_to_column("gene") |>
    dplyr::mutate(
      cluster_id = cluster_assignments[gene],
      cluster = factor(
        paste0("Cluster ", cluster_id),
        levels = cluster_names
      )
    ) |>
    tidyr::pivot_longer(
      cols = tidyselect::all_of(matrix_timepoints),
      names_to = "time_label",
      values_to = "z_expression"
    ) |>
    dplyr::mutate(
      time = factor(
        unname(time_values[time_label]),
        levels = unname(time_values)
      ),
      time_index = match(
        time_label,
        matrix_timepoints
      )
    )
  
  
  #-----------------------------
  # Cluster summaries
  #-----------------------------
  
  trajectory_summary <- trajectory_df |>
    dplyr::group_by(
      cluster_id,
      cluster,
      time,
      time_index
    ) |>
    dplyr::summarise(
      mean_expression = mean(
        z_expression,
        na.rm = TRUE
      ),
      median_expression = stats::median(
        z_expression,
        na.rm = TRUE
      ),
      q25 = stats::quantile(
        z_expression,
        0.25,
        na.rm = TRUE
      ),
      q75 = stats::quantile(
        z_expression,
        0.75,
        na.rm = TRUE
      ),
      n_genes = dplyr::n_distinct(gene),
      .groups = "drop"
    )
  
  cluster_labels <- trajectory_summary |>
    dplyr::distinct(
      cluster,
      n_genes
    ) |>
    dplyr::mutate(
      cluster = as.character(cluster),
      label = paste0(
        cluster,
        "\nn = ",
        n_genes
      )
    )
  
  cluster_labeller <- stats::setNames(
    cluster_labels$label,
    cluster_labels$cluster
  )
  
  
  #-----------------------------
  # Highlighted gene data
  #-----------------------------
  
  if (length(present_genes)) {
    
    highlighted_trajectory_df <- trajectory_df |>
      dplyr::filter(
        gene %in% present_genes
      ) |>
      dplyr::mutate(
        gene_label = unname(
          display_labels[gene]
        )
      )
    
    membership_output <- highlighted_trajectory_df |>
      dplyr::distinct(
        gene,
        gene_label,
        cluster_id,
        cluster
      ) |>
      dplyr::transmute(
        gene_id = gene,
        gene_symbol = gene_label,
        cluster_id,
        cluster = as.character(cluster)
      )
    
  } else {
    
    highlighted_trajectory_df <- NULL
    
    membership_output <- tibble::tibble(
      gene_id = character(),
      gene_symbol = character(),
      cluster_id = character(),
      cluster = character()
    )
  }
  
  
  #-----------------------------
  # Plot helpers
  #-----------------------------
  
  x_scale <- function(
    upper = length(time_values)
  ) {
    ggplot2::scale_x_continuous(
      breaks = seq_along(time_values),
      labels = unname(time_values),
      limits = c(1, upper)
    )
  }
  
  common_theme <- ggplot2::theme_classic() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        angle = 45,
        hjust = 1,
        vjust = 1,
        size = 10
      )
    )
  
  get_cluster_ylim <- function(cl) {
    
    if (
      is.null(cluster_y_limits) ||
      !cl %in% names(cluster_y_limits)
    ) {
      return(NULL)
    }
    
    as.numeric(cluster_y_limits[[cl]])
  }
  
  #-----------------------------
  # Big cluster plot
  #-----------------------------
  
  p_clusters <- ggplot2::ggplot() +
    
    # All genes
    ggplot2::geom_line(
      data = trajectory_df,
      ggplot2::aes(
        time_index,
        z_expression,
        group = gene
      ),
      colour = "grey70",
      alpha = 0.05,
      linewidth = 0.3
    ) +
    
    # Cluster IQR
    ggplot2::geom_ribbon(
      data = trajectory_summary,
      ggplot2::aes(
        time_index,
        ymin = q25,
        ymax = q75,
        fill = cluster,
        group = cluster
      ),
      alpha = 0.20,
      colour = NA,
      show.legend = FALSE
    ) +
    
    ggplot2::scale_fill_manual(
      values = cluster_colors,
      drop = FALSE
    )
  
  
  # Cluster means
  for (cl in cluster_names) {
    
    dat <- trajectory_summary |>
      dplyr::filter(
        as.character(cluster) == cl
      )
    
    p_clusters <- p_clusters +
      
      ggplot2::geom_line(
        data = dat,
        ggplot2::aes(
          time_index,
          mean_expression
        ),
        colour = cluster_colors[[cl]],
        # linetype = "dashed",
        linewidth = 1.3
      )
  }
  
  
  # Highlight specified genes
  if (length(cluster_plot_genes)) {
    
    cluster_highlight_df <- highlighted_trajectory_df |>
      dplyr::filter(
        gene %in% cluster_plot_genes
      )
    
    cluster_gene_labels <- cluster_highlight_df |>
      dplyr::filter(
        !is.na(z_expression)
      ) |>
      dplyr::group_by(
        gene,
        gene_label,
        cluster
      ) |>
      dplyr::slice_max(
        time_index,
        n = 1,
        with_ties = FALSE
      ) |>
      dplyr::ungroup()
    
    p_clusters <- p_clusters +
      
      ggplot2::geom_line(
        data = cluster_highlight_df,
        ggplot2::aes(
          time_index,
          z_expression,
          group = gene,
          colour = gene_label
        ),
        linewidth = 1.2
      ) +
      
      ggplot2::scale_colour_manual(
        values = gene_label_colors[
          display_labels[cluster_plot_genes]
        ],
        drop = FALSE
      )
    
    if (label_cluster_plot_genes) {
      
      p_clusters <- p_clusters +
        
        ggrepel::geom_text_repel(
          data = cluster_gene_labels,
          ggplot2::aes(
            time_index,
            z_expression,
            label = gene_label,
            colour = gene_label
          ),
          nudge_x = 0.35,
          direction = "y",
          hjust = 0,
          box.padding = 0.25,
          point.padding = 0.15,
          min.segment.length = 0,
          max.overlaps = Inf,
          seed = 1,
          show.legend = FALSE
        )
    }
  }
  
  x_upper <- length(time_values) +
    ifelse(
      length(cluster_plot_genes) &&
        label_cluster_plot_genes,
      0.8,
      0
    )
  
  p_clusters <- p_clusters +
    ggplot2::facet_wrap(
      ~cluster,
      ncol = ncol_clusters,
      scales = big_plot_scales,
      labeller = ggplot2::as_labeller(
        cluster_labeller
      )
    ) +
    x_scale(x_upper) +
    ggplot2::labs(
      x = "Timepoint",
      y = "Baseline-adjusted, scaled logCPM",
      colour = "Gene"
    ) +
    ggplot2::coord_cartesian(
      clip = "off"
    ) +
    common_theme +
    ggplot2::theme(
      strip.text = ggplot2::element_text(
        face = "bold"
      ),
      panel.spacing = grid::unit(
        1,
        "lines"
      ),
      legend.position = "none",
      plot.margin = ggplot2::margin(
        5.5,
        35,
        5.5,
        5.5
      )
    )
  
  
  #-----------------------------
  # Individual cluster plots
  #-----------------------------
  
  make_cluster_plot <- function(cl) {
    
    traj <- trajectory_df |>
      dplyr::filter(
        as.character(cluster) == cl
      )
    
    summ <- trajectory_summary |>
      dplyr::filter(
        as.character(cluster) == cl
      )
    
    cl_highlight <- if (
      length(cluster_plot_genes)
    ) {
      
      highlighted_trajectory_df |>
        dplyr::filter(
          as.character(cluster) == cl,
          gene %in% cluster_plot_genes
        )
      
    } else {
      
      NULL
    }
    
    has_highlight <- !is.null(cl_highlight) &&
      nrow(cl_highlight) > 0
    
    cl_gene_labels <- if (has_highlight) {
      
      cl_highlight |>
        dplyr::filter(
          !is.na(z_expression)
        ) |>
        dplyr::group_by(
          gene,
          gene_label
        ) |>
        dplyr::slice_max(
          time_index,
          n = 1,
          with_ties = FALSE
        ) |>
        dplyr::ungroup()
      
    } else {
      
      NULL
    }
    
    x_upper <- length(time_values) +
      ifelse(
        has_highlight &&
          label_cluster_plot_genes,
        0.8,
        0
      )
    
    
    # Base plot
    p <- ggplot2::ggplot() +
      
      ggplot2::geom_hline(
        yintercept = 0,
        linetype = "dotted",
        colour = "grey60",
        linewidth = 0.4
      ) +
      
      # All genes
      ggplot2::geom_line(
        data = traj,
        ggplot2::aes(
          time_index,
          z_expression,
          group = gene
        ),
        colour = "grey70",
        alpha = 0.05,
        linewidth = 0.3
      ) +
      
      # Cluster IQR
      ggplot2::geom_ribbon(
        data = summ,
        ggplot2::aes(
          time_index,
          ymin = q25,
          ymax = q75
        ),
        fill = cluster_colors[[cl]],
        alpha = 0.10,
        colour = NA
      ) +
      
      # Cluster mean
      ggplot2::geom_line(
        data = summ,
        ggplot2::aes(
          time_index,
          mean_expression
        ),
        colour = cluster_colors[[cl]],
        linetype = "dashed",
        linewidth = 1.3
      )
    
    # Highlight selected genes
    if (has_highlight) {
      
      highlight_labels <- unique(
        as.character(
          cl_highlight$gene_label
        )
      )
      
      p <- p +
        
        ggplot2::geom_line(
          data = cl_highlight,
          ggplot2::aes(
            time_index,
            z_expression,
            group = gene,
            colour = gene_label
          ),
          linewidth = 1.2
        ) +
        
        ggplot2::scale_colour_manual(
          values = gene_label_colors[
            highlight_labels
          ],
          drop = FALSE
        )
      
      if (label_cluster_plot_genes) {
        
        p <- p +
          
          ggrepel::geom_text_repel(
            data = cl_gene_labels,
            ggplot2::aes(
              time_index,
              z_expression,
              label = gene_label,
              colour = gene_label
            ),
            nudge_x = 0.35,
            direction = "y",
            hjust = 0,
            box.padding = 0.25,
            point.padding = 0.15,
            min.segment.length = 0,
            max.overlaps = Inf,
            seed = 1,
            show.legend = FALSE
          )
      }
    }
    
    
    y_limits <- get_cluster_ylim(cl)
    
    p +
      x_scale(x_upper) +
      ggplot2::scale_y_continuous(
        expand = ggplot2::expansion(
          mult = c(0.08, 0.12)
        )
      ) +
      ggplot2::labs(
        title = cluster_labeller[[cl]],
        x = "Timepoint",
        y = "Baseline-adjusted, scaled logCPM",
        colour = "Gene"
      ) +
      ggplot2::coord_cartesian(
        ylim = y_limits,
        clip = "off"
      ) +
      common_theme +
      ggplot2::theme(
        plot.title = ggplot2::element_text(
          face = "bold"
        ),
        legend.position = "none",
        plot.margin = ggplot2::margin(
          5.5,
          35,
          5.5,
          5.5
        )
      )
  }
  
  cluster_plots <- stats::setNames(
    lapply(
      cluster_names,
      make_cluster_plot
    ),
    cluster_names
  )
  
  
  #-----------------------------
  # Individual gene + cluster plots
  #-----------------------------
  
  make_gene_plot <- function(gene) {
    
    gene_cluster <- paste0(
      "Cluster ",
      cluster_assignments[[gene]]
    )
    
    y_limits <- get_cluster_ylim(gene_cluster)
    
    traj <- trajectory_df |>
      dplyr::filter(
        as.character(cluster) == gene_cluster
      )
    
    summ <- trajectory_summary |>
      dplyr::filter(
        as.character(cluster) == gene_cluster
      )
    
    gene_dat <- trajectory_df |>
      dplyr::filter(
        .data$gene == .env$gene
      )
    
    ggplot2::ggplot() +
      
      ggplot2::geom_hline(
        yintercept = 0,
        linetype = "dotted",
        colour = "grey60",
        linewidth = 0.4
      ) +
      
      # Other genes in cluster
      ggplot2::geom_line(
        data = traj,
        ggplot2::aes(
          time_index,
          z_expression,
          group = gene
        ),
        colour = "grey70",
        alpha = 0.05,
        linewidth = 0.3
      ) +
      
      # Cluster IQR
      ggplot2::geom_ribbon(
        data = summ,
        ggplot2::aes(
          time_index,
          ymin = q25,
          ymax = q75
        ),
        fill = cluster_colors[[gene_cluster]],
        alpha = 0.10,
        colour = NA
      ) +
      
      # Cluster mean
      ggplot2::geom_line(
        data = summ,
        ggplot2::aes(
          time_index,
          mean_expression
        ),
        colour = cluster_colors[[gene_cluster]],
        linetype = "dashed",
        linewidth = 1.1
      ) +
      
      # Gene
      ggplot2::geom_line(
        data = gene_dat,
        ggplot2::aes(
          time_index,
          z_expression
        ),
        colour = resolved_gene_colors[[gene]],
        linewidth = 1.4
      ) +
      
      ggplot2::geom_point(
        data = gene_dat,
        ggplot2::aes(
          time_index,
          z_expression
        ),
        colour = resolved_gene_colors[[gene]],
        size = 2.7
      ) +
      
      x_scale() +
      
      ggplot2::scale_y_continuous(
        expand = ggplot2::expansion(
          mult = c(0.08, 0.12)
        )
      ) +
      
      ggplot2::coord_cartesian(
        ylim = y_limits,
        clip = "off"
      ) +
      
      ggplot2::labs(
        title = paste0(
          display_labels[[gene]],
          " — ",
          gene_cluster
        ),
        x = "Timepoint",
        y = "Baseline-adjusted, scaled logCPM"
      ) +
      
      common_theme +
      
      ggplot2::theme(
        plot.title = ggplot2::element_text(
          face = "bold"
        )
      )
  }
  
  if (length(individual_genes)) {
    
    gene_plots <- stats::setNames(
      lapply(
        individual_genes,
        make_gene_plot
      ),
      display_labels[individual_genes]
    )
    
  } else {
    
    gene_plots <- list()
  }
  
  
  #-----------------------------
  # Faceted gene plot
  #-----------------------------
  
  if (length(individual_genes)) {
    
    individual_gene_df <- highlighted_trajectory_df |>
      dplyr::filter(
        gene %in% individual_genes
      ) |>
      dplyr::mutate(
        gene_cluster = paste0(
          gene_label,
          " — ",
          cluster
        ),
        gene_cluster = factor(
          gene_cluster,
          levels = paste0(
            display_labels[individual_genes],
            " — Cluster ",
            cluster_assignments[individual_genes]
          )
        )
      )
    
    highlighted_cluster_summary <- individual_gene_df |>
      dplyr::distinct(
        gene,
        cluster,
        gene_cluster
      ) |>
      dplyr::left_join(
        trajectory_summary,
        by = "cluster",
        relationship = "many-to-many"
      )
    
    
    
    p_genes <- ggplot2::ggplot() +
      
      ggplot2::geom_hline(
        yintercept = 0,
        linetype = "dotted",
        colour = "grey70",
        linewidth = 0.4
      ) +
      
      ggplot2::geom_ribbon(
        data = highlighted_cluster_summary,
        ggplot2::aes(
          time_index,
          ymin = q25,
          ymax = q75,
          group = gene_cluster
        ),
        fill = "grey80",
        alpha = 0.25
      ) +
      
      ggplot2::geom_line(
        data = highlighted_cluster_summary,
        ggplot2::aes(
          time_index,
          mean_expression,
          group = gene_cluster
        ),
        colour = "grey35",
        linetype = "dashed",
        linewidth = 0.9
      ) +
      
      ggplot2::geom_line(
        data = individual_gene_df,
        ggplot2::aes(
          time_index,
          z_expression,
          group = gene,
          colour = gene_label
        ),
        linewidth = 1.3
      ) +
      
      ggplot2::scale_colour_manual(
        values = gene_label_colors[
          display_labels[individual_genes]
        ],
        drop = FALSE
      ) +
      
      ggplot2::facet_wrap(
        ~gene_cluster,
        ncol = ncol_genes,
        scales = "free_y"
      ) +
      
      x_scale() +
      
      ggplot2::labs(
        x = "Timepoint",
        y = "Baseline-adjusted, scaled logCPM"
      ) +
      
      common_theme +
      
      ggplot2::theme(
        strip.text = ggplot2::element_text(
          face = "bold"
        ),
        panel.spacing = grid::unit(
          1,
          "lines"
        ),
        legend.position = "none"
      )
    
  } else {
    
    p_genes <- NULL
  }
  
  
  #-----------------------------
  # Return
  #-----------------------------
  
  list(
    cluster_plot = p_clusters,
    cluster_plots = cluster_plots,
    gene_plot = p_genes,
    gene_plots = gene_plots,
    membership = membership_output,
    missing_genes = missing_genes,
    trajectory_data = trajectory_df,
    highlighted_trajectory_data = highlighted_trajectory_df,
    cluster_summary = trajectory_summary,
    cluster_order = cluster_ids,
    cluster_colors = cluster_colors,
    gene_colors = resolved_gene_colors
  )
}


data_directory <- "/Users/axelalmet/Documents/Data/Omics/Veerus_RNASeq/Mammary/"
figure_directory <- "/Users/axelalmet/Documents/PublicationSubmissions/Papers/InProgress/Veerus_BreastMilkUrea/Figures/"
results_directory <- "/Users/axelalmet/Documents/PublicationSubmissions/Papers/InProgress/Veerus_BreastMilkUrea/Results/"

# Load the saved edgeR object
y.female <- readRDS(file=paste0(results_directory, "lactating_mammary_rnaseq_females_edgeR.rds"))
fit.female <- readRDS(file=paste0(results_directory, "lactating_mammary_rnaseq_females_edgeR_fit.rds"))

# Load the data
meta_female <- read.csv(paste0(data_directory, "/metadata_mammary_females.csv"))
degs_shared_candidate <- read.csv(file=paste0(results_directory, "conserved_stage_dependent_genes_lactating_mammary_rnaseq.csv"))$x

########################################################################################################
#                         Clustering of DEGs in females over lactation (conventional and GF)
########################################################################################################

# Preserve groups in their order of appearance in the metadata
conv_order <- c("Baseline_Conventional", "LatePregnancy_Conventional", "EarlyLactation_Conventional", "PeakLactation_Conventional", "LateLactation_Conventional")
gf_order <- c("Baseline_GF", "LatePregnancy_GF", "EarlyLactation_GF", "PeakLactation_GF", "LateLactation_GF")
group_order <- c(conv_order, gf_order)

ordered_female_samples <- meta_female[order(match(meta_female$Group, group_order)), ]$Azenta_ID
meta_female <- meta_female[
  match(ordered_female_samples, meta_female$Azenta_ID),
  ,
  drop = FALSE
]

# We will use the fitted data for clustering,  
logcpm.fit.female <- cpm(fit.female, log=TRUE)
colnames(logcpm.fit.female) <- rownames(fit.female$samples)
logcpm.fit.female <- logcpm.fit.female[, ordered_female_samples]

# We will use the fitted data for clustering,  
logcpm.fit.fem.conv <- logcpm.fit.female[, meta_female$Treatment == "Conventional"]
logcpm.fit.fem.gf <- logcpm.fit.female[, meta_female$Treatment == "GF"]

# Cluster conventional
meta_female_conv <- meta_female[meta_female$Treatment == "Conventional", ]
meta_female_gf <- meta_female[meta_female$Treatment == "GF", ]

tt.conv <- meta_female_conv$TimepointCombined
logcpm.fit.fem.conv.time <- aggregate(
  t(logcpm.fit.fem.conv),
  by = list(Timepoint = tt.conv),
  FUN = mean
)
rownames(logcpm.fit.fem.conv.time) <- logcpm.fit.fem.conv.time$Timepoint
logcpm.fit.fem.conv.time$Timepoint <- NULL
logcpm.fit.fem.conv.time <- logcpm.fit.fem.conv.time[unique(meta_female_conv$TimepointCombined), ] # Re-order because the levels are wrong for TimepointCombined
logcpm.fit.fem.conv.time <- t(as.matrix(logcpm.fit.fem.conv.time))

tt.gf <- meta_female_gf$TimepointCombined
logcpm.fit.fem.gf.time <- aggregate(
  t(logcpm.fit.fem.gf),
  by = list(Timepoint = tt.gf),
  FUN = mean
)
rownames(logcpm.fit.fem.gf.time) <- logcpm.fit.fem.gf.time$Timepoint
logcpm.fit.fem.gf.time$Timepoint <- NULL
logcpm.fit.fem.gf.time <- logcpm.fit.fem.gf.time[unique(meta_female_gf$TimepointCombined), ] # Re-order because the levels are wrong for TimepointCombined
logcpm.fit.fem.gf.time <- t(as.matrix(logcpm.fit.fem.gf.time))

# We want genes that are 1) DE with respect to baseline across lactation stage, and 
# 2) are conserved across conventional and GF mice. Therefore, we want to take the set of DEGs thatchange across timepoint (wrt baseline) in conventional
# and EXCLUDE the set of DEGs that change between conventional and GF mice (with respect to baseline).
logcpm.fit.degs.fem.conv.time <- logcpm.fit.fem.conv.time[degs_shared_candidate, , drop = FALSE]
logcpm.fit.degs.fem.gf.time <- logcpm.fit.fem.gf.time[degs_shared_candidate, ,drop = FALSE]

baseline_col <- "Baseline"

delta.degs.fem.conv.time <- sweep(
  logcpm.fit.degs.fem.conv.time,
  MARGIN = 1,
  STATS = logcpm.fit.degs.fem.conv.time[, baseline_col],
  FUN = "-"
)

head(delta.degs.fem.conv.time)

gene_sd <- apply(
  delta.degs.fem.conv.time,
  1,
  sd,
  na.rm = TRUE
)

keep <- is.finite(gene_sd) & gene_sd > 0

scaled.delta.degs.fem.conv.time <- sweep(
  delta.degs.fem.conv.time[keep, , drop = FALSE],
  1,
  gene_sd[keep],
  FUN = "/"
)

delta.degs.fem.gf.time <- sweep(
  logcpm.fit.degs.fem.gf.time,
  MARGIN = 1,
  STATS = logcpm.fit.degs.fem.gf.time[, baseline_col],
  FUN = "-"
)

head(delta.degs.fem.gf.time)

gene_sd <- apply(
  delta.degs.fem.gf.time,
  1,
  sd,
  na.rm = TRUE
)

keep <- is.finite(gene_sd) & gene_sd > 0

scaled.delta.degs.fem.gf.time <- sweep(
  delta.degs.fem.gf.time[keep, , drop = FALSE],
  1,
  gene_sd[keep],
  FUN = "/"
)

# Save these scaled, baseline-adjusted gene expression matrices for future use
write.csv(scaled.delta.degs.fem.conv.time, file=paste0(results_directory, "baseline_adjusted_scaled_timepoint_averaged_expression_conventional_lactating_mammary_rnaseq.csv"))
write.csv(scaled.delta.degs.fem.gf.time, file=paste0(results_directory, "baseline_adjusted_scaled_timepoint_averaged_expression_gf_lactating_mammary_rnaseq.csv"))
scaled.delta.degs.fem.conv.time <- read.csv(paste0(results_directory, "baseline_adjusted_scaled_timepoint_averaged_expression_conventional_lactating_mammary_rnaseq.csv"), row.names=1)
scaled.delta.degs.fem.gf.time <- read.csv(paste0(results_directory, "baseline_adjusted_scaled_timepoint_averaged_expression_gf_lactating_mammary_rnaseq.csv"), row.names=1)

cluster.matrix.conv <- scaled.delta.degs.fem.conv.time[,
                                                       colnames(scaled.delta.degs.fem.conv.time) != baseline_col,
                                                       drop = FALSE
]

cluster.matrix.gf <- scaled.delta.degs.fem.gf.time[,
                                                   colnames(scaled.delta.degs.fem.gf.time) != baseline_col,
                                                   drop = FALSE
]


distance_fem_conv <- dist(cluster.matrix.conv, method = "euclidean")
distance_fem_gf <- dist(cluster.matrix.gf, method = "euclidean")

k_grid <- 2:10

hc_fem_conv <- hclust(
  distance_fem_conv,
  method = "ward.D2"
)

##### We will cluster the conventional expression only and use GF as "validation"
hc_clusters_fem_conv <- setNames(
  lapply(
    k_grid,
    function(k) {
      cutree(
        hc_fem_conv,
        k = k
      )
    }
  ),
  paste0("k", k_grid)
)

ward_cluster_fast <- function(x, k) {
  hierarchy <- fastcluster::hclust.vector(
    as.matrix(x),
    method = "ward.D2",
    metric = "euclidean"
  )
  
  list(
    cluster = stats::cutree(
      hierarchy,
      k = k
    )
  )
}

k_grid <- 2:10
gap_hc_fem_conv <- clusGap(
  # delta.degs.fem.conv.time,
  scaled.delta.degs.fem.conv.time,
  FUNcluster = ward_cluster_fast,
  K.max = max(k_grid),
  B = 100,
  d.power = 2,
  verbose = FALSE
)

gap_hc_fem_conv_results <- data.frame(
  k = seq_len(nrow(gap_hc_fem_conv$Tab)),
  gap = gap_hc_fem_conv$Tab[, "gap"],
  SE = gap_hc_fem_conv$Tab[, "SE.sim"]
)

gap_hc_fem_conv_results

write.csv(gap_hc_fem_conv_results, file=paste0(results_directory, "cluster_ward_D2_gap_statistics_stage_dependent_genes_lactating_mammary_rnaseq.csv"))
gap_hc_fem_conv_results <- read.csv(file=paste0(results_directory, "cluster_ward_D2_gap_statistics_stage_dependent_genes_lactating_mammary_rnaseq.csv"))

plot(
  gap_hc_fem_conv,
  main = "Gap statistic: Ward hierarchical clustering"
)

best_k_gap_hc_fem_conv <- maxSE(
  f = gap_hc_fem_conv_results$gap,
  SE.f = gap_hc_fem_conv$Tab[, "SE.sim"],
  method = "firstSEmax"
  
)

best_k_gap_hc_fem_conv <- 9 # It's 9 if it hasn't been set

clusters <- hc_clusters_fem_conv[[paste0('k', best_k_gap_hc_fem_conv)]]

time_values <- unique(meta_female_conv$TimepointCombined)

stopifnot(
  length(time_values) == ncol(scaled.delta.degs.fem.conv.time)
)

# Map matrix column names to desired display labels
names(time_values) <- colnames(scaled.delta.degs.fem.conv.time)

# Long-format trajectory dataframe
trajectory_df <- as.data.frame(scaled.delta.degs.fem.conv.time) |>
  rownames_to_column("gene") |>
  mutate(
    cluster = factor(
      clusters[gene],
      levels = sort(unique(clusters)),
      labels = paste0("Cluster ", sort(unique(clusters)))
    )
  ) |>
  pivot_longer(
    cols = all_of(colnames(scaled.delta.degs.fem.conv.time)),
    names_to = "time_label",
    values_to = "scaled_baseline_adjusted_expression"
  ) |>
  mutate(
    time = factor(
      unname(time_values[time_label]),
      levels = time_values
    ),
    time_index = as.numeric(time)
  )

# Summarize trajectories by cluster and timepoint
trajectory_summary <- trajectory_df |>
  group_by(cluster, time, time_index) |>
  summarize(
    mean_expression = mean(scaled_baseline_adjusted_expression, na.rm = TRUE),
    median_expression = median(scaled_baseline_adjusted_expression, na.rm = TRUE),
    q25 = quantile(scaled_baseline_adjusted_expression, 0.25, na.rm = TRUE),
    q75 = quantile(scaled_baseline_adjusted_expression, 0.75, na.rm = TRUE),
    n_genes = n_distinct(gene),
    .groups = "drop"
  )

# Cluster labels with n genes
cluster_labels <- trajectory_summary |>
  distinct(cluster, n_genes) |>
  mutate(
    label = paste0(cluster, "\n", "n = ", n_genes)
  )

cluster_labeller <- setNames(
  cluster_labels$label,
  cluster_labels$cluster
)

genes_of_interest <- c("Lalba", "B4galt1", "Aqp3", "Aqp7", "Aqp9", "Slc14a1", "Nags", "Cps1", "Otc", "Ass1", "Asl", "Arg1", "Arg2", "Oat", "Aqp4", "Aqp8", "Aqp1", "Aqp5", "Aqp11")
gene_lookup <- tibble::tibble(
  gene_id = rownames(y.female$genes),
  SYMBOL = y.female$genes$SYMBOL
) |>
  dplyr::filter(SYMBOL %in% genes_of_interest) |>
  dplyr::mutate(
    in_z_matrix = gene_id %in% rownames(scaled.delta.degs.fem.conv.time),
    cluster_id = unname(clusters[gene_id])
  ) |>
  dplyr::select(
    gene_id,
    SYMBOL,
    in_z_matrix,
    cluster_id
  )

gene_lookup


gene_ids_of_interest <- gene_lookup |>
  dplyr::filter(
    in_z_matrix,
    !is.na(cluster_id)
  ) |>
  dplyr::pull(gene_id)

gene_annotation <- tibble::tibble(
  gene_id = rownames(y.female$genes),
  SYMBOL = y.female$genes$SYMBOL
) |>
  dplyr::filter(
    SYMBOL %in% genes_of_interest,
    gene_id %in% rownames(delta.degs.fem.conv.time)
  ) |>
  dplyr::mutate(
    symbol_order = match(SYMBOL, genes_of_interest)
  ) |>
  dplyr::arrange(symbol_order)

gene_annotation

gene_ids_of_interest <- gene_annotation$gene_id

gene_labels <- setNames(
  gene_annotation$SYMBOL,
  gene_annotation$gene_id
)

gene_annotation

Lalba_id <- gene_annotation[gene_annotation$SYMBOL == "Lalba", ]$gene_id
B4galt1_id <- gene_annotation[gene_annotation$SYMBOL == "B4galt1", ]$gene_id
Aqp3_id <- gene_annotation[gene_annotation$SYMBOL == "Aqp3", ]$gene_id
Asl_id <- gene_annotation[gene_annotation$SYMBOL == "Asl", ]$gene_id

cluster_gene_ids <- c(Lalba_id, B4galt1_id, Aqp3_id, Asl_id)

cluster_colors <- c("1" = "#000000",
                    "2" = "#000000",
                    "3" = "#000000",
                    "4" = "#000000",
                    "5" = "#000000",
                    "6" = "#000000",
                    "7" = "#000000",
                    "8" = "#000000",
                    "9" = "#000000")

gene_cluster_colours <- list("1" = c(),
                             "2" = c("Lalba" = "#DD0000",
                                     "B4galt1" = "#4D6CA8",
                                     "Aqp3" = "#4dbbd5",
                                     "Asl" = "#FFC410"),
                             "3" = c(),
                             "4" = c("Slc14a1" = "#DD0000"),
                             "5" = c("Nags" = "#DD0000",
                                     "Otc" = "#4D6CA8",
                                     "Ass1" = "#FFC410"),
                             "6" = c("Oat" = "#DD0000"),
                             "7" = c("Aqp7" = "#DD0000"),
                             "8" = c("Arg2" = "#DD0000",
                                     "Aqp9" = "#4D6CA8"),
                             "9" = c()
)
genes_per_cluster <- list("1" = c(),
                          "2" = c(gene_annotation[gene_annotation$SYMBOL == "Lalba", ]$gene_id,
                                  gene_annotation[gene_annotation$SYMBOL == "B4galt1", ]$gene_id,
                                  gene_annotation[gene_annotation$SYMBOL == "Aqp3", ]$gene_id,
                                  gene_annotation[gene_annotation$SYMBOL == "Asl", ]$gene_id),
                          "3" = c(),
                          "4" = c(gene_annotation[gene_annotation$SYMBOL == "Slc14a1", ]$gene_id),
                          "5" = c(gene_annotation[gene_annotation$SYMBOL == "Nags", ]$gene_id,
                                  gene_annotation[gene_annotation$SYMBOL == "Otc", ]$gene_id,
                                  gene_annotation[gene_annotation$SYMBOL == "Ass1", ]$gene_id),
                          "6" = c(gene_annotation[gene_annotation$SYMBOL == "Oat", ]$gene_id),
                          "7" = c(gene_annotation[gene_annotation$SYMBOL == "Aqp7", ]$gene_id),
                          "8" = c(gene_annotation[gene_annotation$SYMBOL == "Arg2", ]$gene_id,
                                  gene_annotation[gene_annotation$SYMBOL == "Aqp9", ]$gene_id),
                          "9" = c()
)

for (i in 1:length(names(gene_cluster_colours)))
{
  gene_cluster_name <- names(gene_cluster_colours)[i]
  
  # Generate the conventional clusters
  trajectory_results_conv <- plot_hierarchical_cluster_trajectories(
    z_matrix = scaled.delta.degs.fem.conv.time,
    clusters = clusters,
    time_values = time_values,
    genes_of_interest = genes_per_cluster[[gene_cluster_name]],
    cluster_plot_genes = genes_per_cluster[[gene_cluster_name]],
    gene_labels = gene_labels,
    cluster_colors = cluster_colors,
    gene_colors = gene_cluster_colours[[gene_cluster_name]],
    label_cluster_plot_genes = FALSE,
    # cluster_order = c(
    #   4, 7, 1,
    #   9, 3, 5,
    #   2, 6, 8
    # ),
    cluster_y_limits = list("1" = c(-2.5, 3),
                            "2" = c(-2.5, 3),
                            "3" = c(-2.5, 3),
                            "4" = c(-2.5, 3),
                            "5" = c(-2.5, 3),
                            "6" = c(-2.5, 3),
                            "7" = c(-2.5, 3),
                            "8" = c(-2.5, 3),
                            "9" = c(-2.5, 3))
  )
  
  # Generate the GF clusters
  trajectory_results_gf <- plot_hierarchical_cluster_trajectories(
    z_matrix = scaled.delta.degs.fem.gf.time,
    clusters = clusters,
    time_values = time_values,
    genes_of_interest = genes_per_cluster[[gene_cluster_name]],
    cluster_plot_genes = genes_per_cluster[[gene_cluster_name]],
    gene_labels = gene_labels,
    cluster_colors = cluster_colors,
    gene_colors = gene_cluster_colours[[gene_cluster_name]],
    label_cluster_plot_genes = FALSE,
    # cluster_order = c(
    #   4, 7, 1,
    #   9, 3, 5,
      #   2, 6, 8
    # ),
    cluster_y_limits = list("1" = c(-2.5, 3),
                            "2" = c(-2.5, 3),
                            "3" = c(-2.5, 3),
                            "4" = c(-2.5, 3),
                            "5" = c(-2.5, 3),
                            "6" = c(-2.5, 3),
                            "7" = c(-2.5, 3),
                            "8" = c(-2.5, 3),
                            "9" = c(-2.5, 3))
  )
  
  cluster_names <- names(trajectory_results_conv$cluster_plots) 
  
  cluster_plot_label  <- cluster_names[i]
  
  cluster_plot_label_formatted <- gsub(" ", "-", cluster_plot_label)
  
  ggsave(
    filename =  paste0(figure_directory, cluster_plot_label_formatted, "_Conventional.pdf"),
    plot = trajectory_results_conv$cluster_plots[[cluster_plot_label]],
    width = 4,
    height = 4,
    units = "in"
  )
  
  ggsave(
    filename =  paste0(figure_directory, cluster_plot_label_formatted, "_GermFree.pdf"),
    plot = trajectory_results_gf$cluster_plots[[cluster_plot_label]],
    width = 4,
    height = 4,
    units = "in"
  )
}
