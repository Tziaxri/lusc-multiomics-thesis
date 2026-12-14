# LEGACY (code v7): Not the thesis MOFA2 fit. Ported from Tziaxri/tcga-lusc-multiomics; uses ARD-only weights (spikeslab_weights = FALSE) and no factor dropping, whereas the thesis factors come from Tziaxri/msc_thesis@a2ca82ca pipeline/node03a_mofa_fit.py (mofapy2, spike-and-slab + ARD, dropR2 = 0.01, scale_views = TRUE, 10 seeds; copy in legacy/upstream_msc_thesis_a2ca82ca/). Kept for provenance only; not run by run_v12.sh.
# MOFA+ model fitting, validation, convergence, R2, and loadings.

analysis_signature <- function(
    input_paths, clinical_archive, processed_views, processed_views_file, patients) {
  checksum_paths <- c(unname(input_paths), clinical_archive)
  checksum_paths <- unique(checksum_paths[file.exists(checksum_paths)])
  module_paths <- sort(list.files(
    file.path(PROJECT_ROOT, "R"), pattern = "[.]R$", full.names = TRUE
  ))
  code_paths <- c(script_path, module_paths, file.path(PROJECT_ROOT, "config", "analysis.yml"))
  code_paths <- unique(code_paths[!is.na(code_paths) & file.exists(code_paths)])
  list(
    input_md5 = as.list(tools::md5sum(checksum_paths)),
    processed_views_md5 = unname(tools::md5sum(processed_views_file)),
    code_md5 = as.list(tools::md5sum(code_paths)),
    patients = patients,
    selected_features = lapply(processed_views, rownames),
    full_configuration = CONFIG,
    software = list(
      R = R.version.string,
      MOFA2 = as.character(utils::packageVersion("MOFA2"))
    )
  )
}

validate_mofa_model <- function(model, views) {
  if (!identical(as.character(model@status), "trained")) {
    stop("MOFA2 object does not have status `trained`.", call. = FALSE)
  }
  model_weights <- MOFA2::get_weights(model, views = "all", factors = "all", as.data.frame = FALSE)
  if (!setequal(names(model_weights), names(views))) {
    stop("MOFA2 model views do not match the currently processed omics views.")
  }
  for (view_name in names(views)) {
    if (!identical(rownames(model_weights[[view_name]]), rownames(views[[view_name]]))) {
      stop("MOFA2 model feature order differs from current view: ", view_name)
    }
  }
  model_scores <- do.call(rbind, MOFA2::get_factors(
    model, groups = "all", factors = "all", as.data.frame = FALSE
  ))
  if (!identical(rownames(model_scores), colnames(views[[1L]]))) {
    stop("MOFA2 model patient order differs from the current matched cohort.")
  }
  invisible(TRUE)
}

fit_or_load_mofa <- function(views, signature) {
  model_hdf5 <- file.path(MODEL_DIR, "lusc_mofa2_model.hdf5")
  model_rds <- file.path(MODEL_DIR, "lusc_mofa2_model.rds")
  signature_rds <- file.path(MODEL_DIR, "lusc_mofa2_model_signature.rds")

  reusable <- !FORCE_RETRAIN && file.exists(model_hdf5) && file.exists(signature_rds) &&
    identical(readRDS(signature_rds), signature)
  if (reusable) {
    message("Loading input-matched existing MOFA2 model: ", model_hdf5)
    model <- MOFA2::load_model(model_hdf5)
    validate_mofa_model(model, views)
    return(model)
  }

  message("Creating MOFA2 object from three feature-by-patient matrices ...")
  object <- MOFA2::create_mofa(views)
  data_options <- MOFA2::get_default_data_options(object)
  data_options$center_groups <- TRUE
  data_options$scale_groups <- FALSE
  # Every feature was explicitly z-scored within its own omic block above.
  data_options$scale_views <- FALSE

  model_options <- MOFA2::get_default_model_options(object)
  model_options$num_factors <- CONFIG$mofa_num_factors
  model_options$likelihoods[] <- "gaussian"
  model_options$ard_weights <- TRUE
  model_options$ard_factors <- FALSE
  # Continuous weights give a complete, stable signed ranking for downstream GSEA.
  model_options$spikeslab_weights <- FALSE
  model_options$spikeslab_factors <- FALSE

  training_options <- MOFA2::get_default_training_options(object)
  training_options$seed <- CONFIG$random_seed
  training_options$maxiter <- CONFIG$mofa_max_iterations
  training_options$convergence_mode <- CONFIG$mofa_convergence_mode
  training_options$drop_factor_threshold <- -1
  training_options$weight_views <- CONFIG$mofa_weight_views
  training_options$outfile <- model_hdf5
  training_options$verbose <- TRUE

  object <- MOFA2::prepare_mofa(
    object,
    data_options = data_options,
    model_options = model_options,
    training_options = training_options
  )
  model <- tryCatch(
    MOFA2::run_mofa(
      object,
      outfile = model_hdf5,
      save_data = TRUE,
      use_basilisk = CONFIG$mofa_use_basilisk
    ),
    error = function(error) {
      stop(
        "MOFA2 training failed: ", conditionMessage(error), "\n",
        "If this is the first run, allow MOFA2/Basilisk to provision mofapy2, or install a ",
        "compatible mofapy2 backend and rerun.", call. = FALSE
      )
    }
  )
  validate_mofa_model(model, views)
  saveRDS(signature, signature_rds)
  saveRDS(model, model_rds)
  model
}

audit_mofa_training <- function(model) {
  stats <- model@training_stats
  if (is.null(stats$elbo) || is.null(stats$time)) {
    stop("Trained MOFA2 model lacks ELBO/time training statistics.")
  }
  iterations <- seq_along(stats$elbo) - 1L
  finite <- is.finite(stats$elbo)
  elbo_table <- data.frame(
    iteration = iterations[finite],
    elbo = as.numeric(stats$elbo[finite]),
    stringsAsFactors = FALSE
  )
  if (nrow(elbo_table) < 2L) {
    stop("Fewer than two finite MOFA2 ELBO evaluations were recorded.")
  }
  write_csv(elbo_table, file.path(TABLE_DIR, "mofa_training_elbo_trace.csv"))

  elbo_change <- diff(elbo_table$elbo)
  tolerance <- pmax(abs(head(elbo_table$elbo, -1L)) * 1e-8, 1e-6)
  monotonicity_violations <- sum(elbo_change < -tolerance)
  completed_iterations <- length(stats$time) - 1L
  configured_maxiter <- if (!is.null(model@training_options$maxiter)) {
    as.integer(model@training_options$maxiter)
  } else {
    CONFIG$mofa_max_iterations
  }
  reached_iteration_cap <- completed_iterations >= configured_maxiter
  final_relative_change <- abs(tail(elbo_change, 1L)) /
    max(abs(tail(elbo_table$elbo, 1L)), .Machine$double.eps)
  training_summary <- data.frame(
    model_status = as.character(model@status),
    completed_iterations = completed_iterations,
    configured_max_iterations = configured_maxiter,
    finite_elbo_evaluations = nrow(elbo_table),
    monotonicity_violations = monotonicity_violations,
    final_relative_elbo_change = final_relative_change,
    reached_iteration_cap = reached_iteration_cap,
    stringsAsFactors = FALSE
  )
  write_csv(training_summary, file.path(TABLE_DIR, "mofa_training_summary.csv"))
  if (monotonicity_violations > 0L) {
    warning("MOFA2 ELBO trace contains ", monotonicity_violations, " material decrease(s).")
  }
  if (reached_iteration_cap) {
    warning(
      "MOFA2 reached the configured iteration cap; treat convergence as unconfirmed and ",
      "increase CONFIG$mofa_max_iterations before publication."
    )
  }

  elbo_plot <- ggplot2::ggplot(elbo_table, ggplot2::aes(x = iteration, y = elbo)) +
    ggplot2::geom_line(linewidth = 0.7, colour = "#2F5D8C") +
    ggplot2::geom_point(size = 1.1, colour = "#B23A48") +
    ggplot2::labs(
      x = "Training iteration",
      y = "Evidence lower bound (ELBO)",
      title = "MOFA+ variational-training convergence trace",
      subtitle = if (reached_iteration_cap) {
        "Iteration cap reached; convergence requires review"
      } else {
        "Training stopped before the configured iteration cap"
      }
    ) +
    ggplot2::theme_classic(base_size = 12)
  save_ggplot(elbo_plot, "00_mofa_elbo_convergence", width = 8, height = 6)
  invisible(training_summary)
}

summarise_variance_explained <- function(model) {
  variance_list <- MOFA2::get_variance_explained(model, as.data.frame = TRUE)
  r2 <- as.data.frame(variance_list$r2_per_factor)
  r2$factor <- as.character(r2$factor)
  r2$view <- as.character(r2$view)
  # MOFA2 returns percentages already. Averaging gives equal weight to each view.
  ranking <- stats::aggregate(value ~ factor, r2, mean)
  colnames(ranking) <- c("factor", "mean_r2_percent_across_views")
  ranking <- ranking[order(-ranking$mean_r2_percent_across_views, ranking$factor), , drop = FALSE]
  ranking$variance_rank <- seq_len(nrow(ranking))
  ranking <- ranking[, c("variance_rank", "factor", "mean_r2_percent_across_views")]
  rownames(ranking) <- NULL

  total <- as.data.frame(variance_list$r2_total)
  write_csv(r2, file.path(TABLE_DIR, "mofa_variance_explained_by_factor_and_view.csv"))
  write_csv(total, file.path(TABLE_DIR, "mofa_total_variance_explained_by_view.csv"))
  write_csv(ranking, file.path(TABLE_DIR, "mofa_factor_variance_ranking.csv"))

  r2$factor <- factor(r2$factor, levels = ranking$factor)
  r2$view <- factor(r2$view, levels = c("mRNA", "DNA_methylation", "miRNA"))
  plot <- ggplot2::ggplot(r2, ggplot2::aes(x = factor, y = view, fill = value)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.5) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f", value)), size = 3.1) +
    ggplot2::scale_fill_gradient(low = "#F7FBFF", high = "#08519C") +
    ggplot2::labs(
      x = "Latent factor (ranked by equal-view mean variance)",
      y = "Omics layer",
      fill = expression(R^2~"(%)"),
      title = "MOFA+ variance explained by latent factor and omics layer"
    ) +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      panel.grid = ggplot2::element_blank()
    )
  save_ggplot(plot, "01_mofa_variance_explained", width = 10, height = 6)
  list(r2 = r2, total = total, ranking = ranking)
}

extract_and_plot_top_loadings <- function(model, top_factors) {
  weights <- MOFA2::get_weights(
    model,
    views = "all",
    factors = top_factors,
    abs = FALSE,
    scale = FALSE,
    as.data.frame = TRUE
  )
  weights <- as.data.frame(weights)
  weights$factor <- as.character(weights$factor)
  weights$view <- as.character(weights$view)
  weights$absolute_weight <- abs(weights$value)
  split_weights <- split(
    weights,
    interaction(weights$factor, weights$view, drop = TRUE, lex.order = TRUE)
  )
  top <- do.call(rbind, lapply(split_weights, function(block) {
    block <- block[order(-block$absolute_weight, block$feature), , drop = FALSE]
    utils::head(block, CONFIG$top_features_per_view_factor)
  }))
  rownames(top) <- NULL
  top$direction <- ifelse(top$value >= 0, "Positive", "Negative")
  write_csv(top, file.path(TABLE_DIR, "top20_loadings_top3_variance_factors.csv"))
  write_csv(weights, file.path(TABLE_DIR, "all_loadings_top3_variance_factors.csv"))

  for (factor_name in top_factors) {
    plot_data <- top[top$factor == factor_name, , drop = FALSE]
    plot_data <- do.call(rbind, lapply(split(plot_data, plot_data$view), function(block) {
      block[order(block$value), , drop = FALSE]
    }))
    plot_data$feature_key <- paste(plot_data$view, plot_data$feature, sep = "___")
    plot_data$feature_key <- factor(plot_data$feature_key, levels = unique(plot_data$feature_key))
    loading_plot <- ggplot2::ggplot(
      plot_data,
      ggplot2::aes(x = value, y = feature_key, fill = direction)
    ) +
      ggplot2::geom_col(width = 0.75) +
      # Both axes are view-specific because raw loading magnitudes should only
      # be compared within a factor-view combination.
      ggplot2::facet_wrap(~view, scales = "free", ncol = 3) +
      ggplot2::scale_y_discrete(labels = function(x) sub("^.*___", "", x)) +
      ggplot2::scale_fill_manual(values = c(Negative = "#3B6FB6", Positive = "#B23A48")) +
      ggplot2::labs(
        x = "Signed MOFA+ weight",
        y = NULL,
        fill = "Loading sign",
        title = paste("Top 20 absolute feature loadings for", factor_name),
        subtitle = "Weights are ranked within each omics layer; factor orientation is arbitrary"
      ) +
      ggplot2::theme_classic(base_size = 10) +
      ggplot2::theme(
        strip.text = ggplot2::element_text(face = "bold"),
        axis.text.y = ggplot2::element_text(size = 6.5),
        legend.position = "bottom"
      )
    save_ggplot(
      loading_plot,
      paste0("02_top_feature_loadings_", factor_name),
      width = 10,
      height = 8
    )
  }
  list(all = weights, top = top)
}
