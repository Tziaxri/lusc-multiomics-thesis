# LEGACY (code v7): Not used for the thesis. Seed/K/masking sensitivity harness ported from Tziaxri/tcga-lusc-multiomics for thesis_mofa2.R. The thesis seed stability comes from msc_thesis node03 (data/frozen/msc_thesis_a2ca82ca/outputs/node03/mofa_stability_union.tsv); the code-v7 sensitivity checks are workflow/robustness/prep_mofa.py + fit_mofa.py. Not run by run_v12.sh.
# Survival-blind MOFA latent-dimensionality sensitivity analysis.
#
# This module contains definitions only.  It deliberately has no survival
# argument: neither the number of factors nor the biological-interpretability
# ranking may depend on an outcome.  The entry point is
# `run_mofa_factor_sensitivity()`.

sensitivity_with_seed <- function(seed, code) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(as.integer(seed))
  force(code)
}

validate_sensitivity_views <- function(views, allow_missing = TRUE) {
  if (!is.list(views) || length(views) < 2L || is.null(names(views)) ||
      any(!nzchar(names(views))) || anyDuplicated(names(views))) {
    stop("`views` must be a uniquely named list containing at least two matrices.", call. = FALSE)
  }
  is_matrix <- vapply(views, is.matrix, logical(1))
  if (!all(is_matrix)) stop("Every sensitivity view must be a matrix.", call. = FALSE)
  if (any(vapply(views, function(x) is.null(rownames(x)) || is.null(colnames(x)), logical(1)))) {
    stop("Every sensitivity view must have feature and sample names.", call. = FALSE)
  }
  reference_samples <- colnames(views[[1L]])
  if (anyDuplicated(reference_samples) || any(!nzchar(reference_samples))) {
    stop("Sensitivity sample identifiers must be non-empty and unique.", call. = FALSE)
  }
  if (!all(vapply(views, function(x) identical(colnames(x), reference_samples), logical(1)))) {
    stop("Sensitivity views must have identical sample order.", call. = FALSE)
  }
  if (any(vapply(views, function(x) anyDuplicated(rownames(x)) > 0L, logical(1)))) {
    stop("Feature identifiers must be unique within each view.", call. = FALSE)
  }
  valid_values <- vapply(views, function(x) {
    values <- as.numeric(x)
    all(is.finite(values) | (allow_missing & is.na(values)))
  }, logical(1))
  if (!all(valid_values)) stop("Sensitivity views contain non-finite values.", call. = FALSE)
  invisible(TRUE)
}

# Construct deterministic, feature-stratified entry masks.  Each feature keeps
# at least `min_training_entries` observed values.  The local RNG state is
# restored, so this helper is pure from the caller's perspective.
make_mofa_entry_masks <- function(views, fraction = 0.05, seed = 1L,
                                  min_training_entries = 2L) {
  validate_sensitivity_views(views, allow_missing = TRUE)
  if (!is.numeric(fraction) || length(fraction) != 1L || !is.finite(fraction) ||
      fraction <= 0 || fraction >= 0.5) {
    stop("`fraction` must be a finite scalar in (0, 0.5).", call. = FALSE)
  }
  min_training_entries <- as.integer(min_training_entries)
  if (min_training_entries < 1L) stop("`min_training_entries` must be positive.", call. = FALSE)

  sensitivity_with_seed(seed, lapply(views, function(view) {
    mask <- matrix(FALSE, nrow(view), ncol(view), dimnames = dimnames(view))
    for (feature_index in seq_len(nrow(view))) {
      observed <- which(is.finite(view[feature_index, ]))
      maximum_masked <- length(observed) - min_training_entries
      if (maximum_masked < 1L) next
      requested <- max(1L, as.integer(round(length(observed) * fraction)))
      number_masked <- min(requested, maximum_masked)
      mask[feature_index, sample(observed, number_masked, replace = FALSE)] <- TRUE
    }
    mask
  }))
}

apply_mofa_entry_masks <- function(views, masks) {
  validate_sensitivity_views(views, allow_missing = TRUE)
  if (!is.list(masks) || !identical(names(masks), names(views)) ||
      length(masks) != length(views)) {
    stop("Masks must be a list with the same names and order as `views`.", call. = FALSE)
  }
  Map(function(view, mask) {
    if (!is.matrix(mask) || !identical(dim(mask), dim(view)) ||
        !identical(dimnames(mask), dimnames(view)) || anyNA(mask)) {
      stop("Every mask must be a non-missing logical matrix matching its view.", call. = FALSE)
    }
    masked <- view
    masked[as.logical(mask)] <- NA_real_
    masked
  }, views, masks)
}

# Q2 uses a feature-specific training mean as the null prediction.  Views are
# combined with equal weight so that mRNA/CpG feature counts do not dominate.
score_mofa_masked_predictions <- function(
    truth, predictions, masks, require_all_views = TRUE) {
  validate_sensitivity_views(truth, allow_missing = TRUE)
  if (!is.list(predictions) || !identical(names(predictions), names(truth)) ||
      !is.list(masks) || !identical(names(masks), names(truth))) {
    stop("Truth, predictions, and masks must have identical view names.", call. = FALSE)
  }
  rows <- lapply(names(truth), function(view_name) {
    observed <- truth[[view_name]]
    predicted <- predictions[[view_name]]
    mask <- masks[[view_name]]
    if (!is.matrix(predicted) || !identical(dim(predicted), dim(observed)) ||
        !identical(dimnames(predicted), dimnames(observed)) ||
        !is.matrix(mask) || !identical(dim(mask), dim(observed)) ||
        !identical(dimnames(mask), dimnames(observed))) {
      stop(
        "Prediction and mask dimensions/dimnames must match truth for view ",
        view_name, "."
      )
    }
    use <- as.logical(mask) & is.finite(observed) & is.finite(predicted)
    if (!any(use)) {
      return(data.frame(
        view = view_name, masked_entries = 0L, sse = NA_real_, sst = NA_real_,
        rmse = NA_real_, q2 = NA_real_, stringsAsFactors = FALSE
      ))
    }
    training <- observed
    training[as.logical(mask)] <- NA_real_
    feature_means <- rowMeans(training, na.rm = TRUE)
    feature_means[!is.finite(feature_means)] <- NA_real_
    indices <- arrayInd(which(use), dim(observed))
    baseline <- feature_means[indices[, 1L]]
    keep <- is.finite(baseline)
    actual <- observed[use][keep]
    fitted <- predicted[use][keep]
    baseline <- baseline[keep]
    sse <- sum((actual - fitted)^2)
    sst <- sum((actual - baseline)^2)
    data.frame(
      view = view_name,
      masked_entries = length(actual),
      sse = sse,
      sst = sst,
      rmse = sqrt(mean((actual - fitted)^2)),
      q2 = if (is.finite(sst) && sst > .Machine$double.eps) 1 - sse / sst else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  by_view <- do.call(rbind, rows)
  rownames(by_view) <- NULL
  finite_q2 <- is.finite(by_view$q2)
  finite_rmse <- is.finite(by_view$rmse)
  all_views_scorable <- all(finite_q2 & finite_rmse)
  list(
    by_view = by_view,
    equal_view_q2 = if (isTRUE(require_all_views) && !all_views_scorable) {
      NA_real_
    } else mean(by_view$q2[finite_q2]),
    equal_view_rmse = if (isTRUE(require_all_views) && !all_views_scorable) {
      NA_real_
    } else mean(by_view$rmse[finite_rmse]),
    all_views_scorable = all_views_scorable
  )
}

sensitivity_model_id <- function(number_factors, seed, mask_id = "full") {
  mask_id <- gsub("[^A-Za-z0-9_.-]", "_", as.character(mask_id))
  sprintf("K%02d_seed%d_%s", as.integer(number_factors), as.integer(seed), mask_id)
}

sensitivity_model_paths <- function(model_dir, number_factors, seed, mask_id = "full") {
  id <- sensitivity_model_id(number_factors, seed, mask_id)
  directory <- file.path(model_dir, sprintf("K%02d", as.integer(number_factors)), id)
  list(
    id = id,
    directory = directory,
    hdf5 = file.path(directory, paste0(id, ".hdf5")),
    rds = file.path(directory, paste0(id, ".rds")),
    signature = file.path(directory, paste0(id, "_signature.rds"))
  )
}

sensitivity_object_digest <- function(object) {
  if (!requireNamespace("digest", quietly = TRUE)) {
    stop("Package `digest` is required for collision-resistant sensitivity caches.", call. = FALSE)
  }
  digest::digest(object, algo = "xxhash64", serialize = TRUE)
}

mofapy2_backend_version <- function() {
  tryCatch(
    as.character(get(".mofapy2_version", envir = getNamespace("MOFA2"))),
    error = function(error) NA_character_
  )
}

sensitivity_candidate_signature <- function(views, number_factors, seed, mask_id, config) {
  model_fields <- c(
    "mofa_max_iterations", "mofa_convergence_mode", "mofa_use_basilisk",
    "mofa_weight_views"
  )
  list(
    schema_version = 1L,
    model_id = sensitivity_model_id(number_factors, seed, mask_id),
    number_factors = as.integer(number_factors),
    seed = as.integer(seed),
    mask_id = as.character(mask_id),
    view_digest = sensitivity_object_digest(views),
    dimensions = lapply(views, dim),
    sample_ids = colnames(views[[1L]]),
    feature_ids = lapply(views, rownames),
    model_configuration = config[intersect(model_fields, names(config))],
    fixed_model_options = list(
      likelihood = "gaussian",
      ard_weights = TRUE,
      ard_factors = FALSE,
      spikeslab_weights = FALSE,
      spikeslab_factors = FALSE,
      drop_factor_threshold = -1,
      center_groups = TRUE,
      scale_groups = FALSE,
      scale_views = FALSE
    ),
    MOFA2_version = as.character(utils::packageVersion("MOFA2")),
    mofapy2_version = mofapy2_backend_version()
  )
}

validate_sensitivity_mofa_model <- function(model, views, number_factors = NULL) {
  if (!methods::is(model, "MOFA") || !identical(as.character(model@status), "trained")) {
    stop("Sensitivity cache does not contain a trained MOFA model.", call. = FALSE)
  }
  weights <- MOFA2::get_weights(model, views = "all", factors = "all", as.data.frame = FALSE)
  if (!setequal(names(weights), names(views))) {
    stop("Sensitivity model views differ from current processed views.", call. = FALSE)
  }
  for (view_name in names(views)) {
    if (!identical(rownames(weights[[view_name]]), rownames(views[[view_name]]))) {
      stop("Sensitivity model feature order differs for view ", view_name, ".", call. = FALSE)
    }
  }
  scores <- do.call(rbind, MOFA2::get_factors(
    model, groups = "all", factors = "all", as.data.frame = FALSE
  ))
  if (!identical(rownames(scores), colnames(views[[1L]]))) {
    stop("Sensitivity model sample order differs from processed views.", call. = FALSE)
  }
  if (!is.null(number_factors) && ncol(scores) != as.integer(number_factors)) {
    stop("Sensitivity model has ", ncol(scores), " factors; expected ", number_factors, ".")
  }
  invisible(TRUE)
}

fit_mofa_sensitivity_candidate <- function(
    views, number_factors, seed, model_dir, mask_id = "full", config = CONFIG,
    force_retrain = FALSE, verbose = FALSE) {
  validate_sensitivity_views(views, allow_missing = TRUE)
  if (!requireNamespace("MOFA2", quietly = TRUE)) {
    stop("Package `MOFA2` is required for factor sensitivity analysis.", call. = FALSE)
  }
  number_factors <- as.integer(number_factors)
  seed <- as.integer(seed)
  if (number_factors < 1L || number_factors >= ncol(views[[1L]])) {
    stop("Candidate factor count must be positive and smaller than the sample count.", call. = FALSE)
  }
  paths <- sensitivity_model_paths(model_dir, number_factors, seed, mask_id)
  dir.create(paths$directory, recursive = TRUE, showWarnings = FALSE)
  signature <- sensitivity_candidate_signature(views, number_factors, seed, mask_id, config)

  reusable <- !isTRUE(force_retrain) && file.exists(paths$hdf5) && file.exists(paths$signature) &&
    identical(readRDS(paths$signature), signature)
  if (reusable) {
    model <- MOFA2::load_model(paths$hdf5)
    validate_sensitivity_mofa_model(model, views, number_factors)
    return(list(model = model, paths = paths, signature = signature, cached = TRUE))
  }

  object <- MOFA2::create_mofa(views)
  data_options <- MOFA2::get_default_data_options(object)
  data_options$center_groups <- TRUE
  data_options$scale_groups <- FALSE
  data_options$scale_views <- FALSE

  model_options <- MOFA2::get_default_model_options(object)
  model_options$num_factors <- number_factors
  model_options$likelihoods[] <- "gaussian"
  model_options$ard_weights <- TRUE
  model_options$ard_factors <- FALSE
  model_options$spikeslab_weights <- FALSE
  model_options$spikeslab_factors <- FALSE

  training_options <- MOFA2::get_default_training_options(object)
  training_options$seed <- seed
  training_options$maxiter <- as.integer(config$mofa_max_iterations)
  training_options$convergence_mode <- as.character(config$mofa_convergence_mode)
  # Fixed dimensionality is essential for comparing candidate K values.
  training_options$drop_factor_threshold <- -1
  training_options$weight_views <- isTRUE(config$mofa_weight_views)
  training_options$outfile <- paths$hdf5
  training_options$verbose <- isTRUE(verbose)

  prepared <- MOFA2::prepare_mofa(
    object,
    data_options = data_options,
    model_options = model_options,
    training_options = training_options
  )
  model <- MOFA2::run_mofa(
    prepared,
    outfile = paths$hdf5,
    save_data = TRUE,
    use_basilisk = isTRUE(config$mofa_use_basilisk)
  )
  validate_sensitivity_mofa_model(model, views, number_factors)
  saveRDS(signature, paths$signature)
  saveRDS(model, paths$rds)
  list(model = model, paths = paths, signature = signature, cached = FALSE)
}

mofa_candidate_training_metrics <- function(model) {
  stats <- model@training_stats
  elbo <- as.numeric(stats$elbo)
  finite <- is.finite(elbo)
  finite_elbo <- elbo[finite]
  changes <- diff(finite_elbo)
  tolerance <- if (length(finite_elbo) > 1L) {
    pmax(abs(head(finite_elbo, -1L)) * 1e-8, 1e-6)
  } else numeric()
  max_iterations <- if (!is.null(model@training_options$maxiter)) {
    as.integer(model@training_options$maxiter)
  } else NA_integer_
  recorded_time_points <- if (!is.null(stats$time)) length(stats$time) else NA_integer_
  completed <- if (is.finite(recorded_time_points)) recorded_time_points - 1L else NA_integer_
  reached_cap <- is.finite(recorded_time_points) && is.finite(max_iterations) &&
    recorded_time_points >= max_iterations + 1L
  final_relative_change <- if (length(changes)) {
    abs(tail(changes, 1L)) / max(abs(tail(finite_elbo, 1L)), .Machine$double.eps)
  } else NA_real_
  data.frame(
    model_status = as.character(model@status),
    completed_iterations = completed,
    configured_max_iterations = max_iterations,
    freq_elbo = as.integer(model@training_options$freqELBO %||% NA_integer_),
    finite_elbo_evaluations = length(finite_elbo),
    monotonicity_violations = if (length(changes)) sum(changes < -tolerance) else NA_integer_,
    final_relative_elbo_change = final_relative_change,
    reached_iteration_cap = reached_cap,
    termination_reason = if (isTRUE(reached_cap)) {
      "iteration_cap"
    } else if (identical(as.character(model@status), "trained")) {
      "early_convergence"
    } else {
      "backend_not_trained"
    },
    converged = identical(as.character(model@status), "trained") && !isTRUE(reached_cap) &&
      length(finite_elbo) >= 2L,
    final_elbo = if (length(finite_elbo)) tail(finite_elbo, 1L) else NA_real_,
    MOFA2_version = as.character(utils::packageVersion("MOFA2")),
    mofapy2_version = mofapy2_backend_version(),
    stringsAsFactors = FALSE
  )
}

extract_mofa_sensitivity_snapshot <- function(model, include_weights = FALSE) {
  scores <- do.call(rbind, MOFA2::get_factors(
    model, groups = "all", factors = "all", scale = FALSE, as.data.frame = FALSE
  ))
  r2 <- as.data.frame(MOFA2::get_variance_explained(model, as.data.frame = TRUE)$r2_per_factor)
  r2$factor <- as.character(r2$factor)
  r2$view <- as.character(r2$view)
  result <- list(scores = scores, r2 = r2)
  if (isTRUE(include_weights)) {
    result$weights <- MOFA2::get_weights(
      model, views = "all", factors = "all", scale = FALSE, as.data.frame = FALSE
    )
  }
  result
}

extract_mofa_predictions <- function(model) {
  prediction <- MOFA2::predict(model, views = "all", groups = "all", factors = "all")
  lapply(prediction, function(view_prediction) {
    if (is.matrix(view_prediction)) view_prediction else view_prediction[[1L]]
  })
}

mofa_score_subspace_overlap <- function(reference_scores, target_scores) {
  common <- intersect(rownames(reference_scores), rownames(target_scores))
  if (length(common) < 3L) return(NA_real_)
  x <- reference_scores[common, , drop = FALSE]
  y <- target_scores[common, , drop = FALSE]
  x <- x[, vapply(seq_len(ncol(x)), function(j) {
    stats::sd(x[, j], na.rm = TRUE) > 0
  }, logical(1)), drop = FALSE]
  y <- y[, vapply(seq_len(ncol(y)), function(j) {
    stats::sd(y[, j], na.rm = TRUE) > 0
  }, logical(1)), drop = FALSE]
  complete <- stats::complete.cases(x) & stats::complete.cases(y)
  x <- x[complete, , drop = FALSE]
  y <- y[complete, , drop = FALSE]
  if (nrow(x) < 3L || ncol(x) < 1L || ncol(y) < 1L) return(NA_real_)
  x <- scale(x, center = TRUE, scale = FALSE)
  y <- scale(y, center = TRUE, scale = FALSE)
  qx <- qr.Q(qr(x))[, seq_len(min(qr(x)$rank, ncol(x))), drop = FALSE]
  qy <- qr.Q(qr(y))[, seq_len(min(qr(y)$rank, ncol(y))), drop = FALSE]
  if (ncol(qx) < 1L || ncol(qy) < 1L) return(NA_real_)
  singular_values <- svd(crossprod(qx, qy), nu = 0L, nv = 0L)$d
  mean(pmin(1, singular_values)^2)
}

# One-to-one assignment is performed on absolute score correlations.  Dummy
# rows/columns preserve explicit unmatched factors for rectangular or
# zero-variance inputs.  The sign is used to align both Z and W downstream.
match_mofa_factors <- function(reference_scores, target_scores,
                               minimum_correlation = 0) {
  if (!is.matrix(reference_scores) || !is.matrix(target_scores) ||
      is.null(rownames(reference_scores)) || is.null(rownames(target_scores)) ||
      is.null(colnames(reference_scores)) || is.null(colnames(target_scores))) {
    stop("Factor matching requires named sample-by-factor matrices.", call. = FALSE)
  }
  if (!requireNamespace("clue", quietly = TRUE)) {
    stop("Package `clue` is required for Hungarian factor matching.", call. = FALSE)
  }
  common <- intersect(rownames(reference_scores), rownames(target_scores))
  if (length(common) < 3L) stop("Fewer than three shared samples for factor matching.", call. = FALSE)
  reference <- reference_scores[common, , drop = FALSE]
  target <- target_scores[common, , drop = FALSE]
  reference_sd <- vapply(seq_len(ncol(reference)), function(j) {
    stats::sd(reference[, j], na.rm = TRUE)
  }, numeric(1))
  target_sd <- vapply(seq_len(ncol(target)), function(j) {
    stats::sd(target[, j], na.rm = TRUE)
  }, numeric(1))
  valid_reference <- which(is.finite(reference_sd) & reference_sd > 0)
  valid_target <- which(is.finite(target_sd) & target_sd > 0)

  result <- list()
  used_targets <- integer()
  if (length(valid_reference) && length(valid_target)) {
    correlations <- stats::cor(
      reference[, valid_reference, drop = FALSE],
      target[, valid_target, drop = FALSE],
      use = "pairwise.complete.obs"
    )
    correlations <- as.matrix(correlations)
    similarity <- abs(correlations)
    similarity[!is.finite(similarity)] <- 0
    square_size <- max(nrow(similarity), ncol(similarity))
    padded <- matrix(0, square_size, square_size)
    padded[seq_len(nrow(similarity)), seq_len(ncol(similarity))] <- similarity
    assignment <- as.integer(clue::solve_LSAP(padded, maximum = TRUE))
    for (row_index in seq_along(valid_reference)) {
      reference_index <- valid_reference[row_index]
      assigned_column <- assignment[row_index]
      if (assigned_column <= length(valid_target)) {
        target_index <- valid_target[assigned_column]
        correlation <- correlations[row_index, assigned_column]
        used_targets <- c(used_targets, target_index)
        result[[length(result) + 1L]] <- data.frame(
          reference_factor = colnames(reference)[reference_index],
          target_factor = colnames(target)[target_index],
          reference_index = reference_index,
          target_index = target_index,
          correlation = correlation,
          absolute_correlation = abs(correlation),
          sign = if (is.finite(correlation) && correlation < 0) -1 else 1,
          status = if (is.finite(correlation) && abs(correlation) >= minimum_correlation) {
            "matched"
          } else "below_threshold",
          accepted = is.finite(correlation) && abs(correlation) >= minimum_correlation,
          stringsAsFactors = FALSE
        )
      } else {
        result[[length(result) + 1L]] <- data.frame(
          reference_factor = colnames(reference)[reference_index], target_factor = NA_character_,
          reference_index = reference_index, target_index = NA_integer_, correlation = NA_real_,
          absolute_correlation = NA_real_, sign = NA_real_, status = "unmatched_reference",
          accepted = FALSE, stringsAsFactors = FALSE
        )
      }
    }
  }
  invalid_reference <- setdiff(seq_len(ncol(reference)), valid_reference)
  for (reference_index in invalid_reference) {
    result[[length(result) + 1L]] <- data.frame(
      reference_factor = colnames(reference)[reference_index], target_factor = NA_character_,
      reference_index = reference_index, target_index = NA_integer_, correlation = NA_real_,
      absolute_correlation = NA_real_, sign = NA_real_, status = "zero_variance_reference",
      accepted = FALSE, stringsAsFactors = FALSE
    )
  }
  unmatched_targets <- setdiff(seq_len(ncol(target)), used_targets)
  for (target_index in unmatched_targets) {
    result[[length(result) + 1L]] <- data.frame(
      reference_factor = NA_character_, target_factor = colnames(target)[target_index],
      reference_index = NA_integer_, target_index = target_index, correlation = NA_real_,
      absolute_correlation = NA_real_, sign = NA_real_,
      status = if (target_index %in% valid_target) "unmatched_target" else "zero_variance_target",
      accepted = FALSE, stringsAsFactors = FALSE
    )
  }
  if (!length(result)) {
    return(data.frame(
      reference_factor = character(), target_factor = character(), reference_index = integer(),
      target_index = integer(), correlation = numeric(), absolute_correlation = numeric(),
      sign = numeric(), status = character(), accepted = logical(), stringsAsFactors = FALSE
    ))
  }
  output <- do.call(rbind, result)
  rownames(output) <- NULL
  output
}

align_mofa_factors <- function(target_scores, target_weights = NULL, matches) {
  matched <- matches[
    !is.na(matches$reference_factor) & !is.na(matches$target_factor) & matches$accepted,
    , drop = FALSE
  ]
  reference_names <- unique(matches$reference_factor[!is.na(matches$reference_factor)])
  aligned_scores <- matrix(
    NA_real_, nrow(target_scores), length(reference_names),
    dimnames = list(rownames(target_scores), reference_names)
  )
  aligned_weights <- if (is.null(target_weights)) NULL else lapply(target_weights, function(weight) {
    matrix(NA_real_, nrow(weight), length(reference_names),
           dimnames = list(rownames(weight), reference_names))
  })
  for (row_index in seq_len(nrow(matched))) {
    reference_factor <- matched$reference_factor[row_index]
    target_factor <- matched$target_factor[row_index]
    sign <- matched$sign[row_index]
    aligned_scores[, reference_factor] <- target_scores[, target_factor] * sign
    if (!is.null(target_weights)) {
      for (view_name in names(target_weights)) {
        aligned_weights[[view_name]][, reference_factor] <-
          target_weights[[view_name]][, target_factor] * sign
      }
    }
  }
  list(scores = aligned_scores, weights = aligned_weights, matches = matches)
}

mofa_loading_match_metrics <- function(reference_weights, target_weights, matches, top_n = 100L) {
  if (is.null(reference_weights) || is.null(target_weights)) return(data.frame())
  matched <- matches[
    matches$accepted & !is.na(matches$reference_factor) & !is.na(matches$target_factor),
    , drop = FALSE
  ]
  rows <- list()
  for (match_index in seq_len(nrow(matched))) {
    for (view_name in intersect(names(reference_weights), names(target_weights))) {
      reference <- reference_weights[[view_name]]
      target <- target_weights[[view_name]]
      features <- intersect(rownames(reference), rownames(target))
      if (length(features) < 3L) next
      reference_values <- reference[features, matched$reference_factor[match_index]]
      target_values <- target[features, matched$target_factor[match_index]] * matched$sign[match_index]
      finite <- is.finite(reference_values) & is.finite(target_values)
      rho <- if (sum(finite) >= 3L) {
        suppressWarnings(stats::cor(reference_values[finite], target_values[finite], method = "spearman"))
      } else NA_real_
      number_top <- min(as.integer(top_n), sum(finite))
      if (number_top > 0L) {
        finite_features <- features[finite]
        top_reference <- finite_features[order(-abs(reference_values[finite]), finite_features)][seq_len(number_top)]
        top_target <- finite_features[order(-abs(target_values[finite]), finite_features)][seq_len(number_top)]
        jaccard <- length(intersect(top_reference, top_target)) /
          length(union(top_reference, top_target))
      } else jaccard <- NA_real_
      rows[[length(rows) + 1L]] <- data.frame(
        reference_factor = matched$reference_factor[match_index],
        target_factor = matched$target_factor[match_index],
        view = view_name,
        loading_spearman = rho,
        top_loading_jaccard = jaccard,
        compared_features = sum(finite),
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(rows)) do.call(rbind, rows) else data.frame()
}

assess_mofa_factor_stability <- function(snapshots, correlation_threshold = 0.85,
                                         top_n = 100L) {
  if (!is.list(snapshots) || length(snapshots) < 1L || is.null(names(snapshots))) {
    stop("`snapshots` must be a named non-empty list.", call. = FALSE)
  }
  run_names <- names(snapshots)
  number_runs <- length(run_names)
  pair_rows <- list()
  similarity_matrix <- matrix(NA_real_, number_runs, number_runs,
                              dimnames = list(run_names, run_names))
  diag(similarity_matrix) <- 1
  for (i in seq_len(number_runs)) {
    if (i == number_runs) next
    for (j in seq.int(i + 1L, number_runs)) {
      matches <- match_mofa_factors(snapshots[[i]]$scores, snapshots[[j]]$scores)
      values <- matches$absolute_correlation[matches$accepted]
      mean_similarity <- if (length(values)) mean(values, na.rm = TRUE) else NA_real_
      similarity_matrix[i, j] <- similarity_matrix[j, i] <- mean_similarity
      pair_rows[[length(pair_rows) + 1L]] <- data.frame(
        run_a = run_names[i], run_b = run_names[j],
        mean_matched_absolute_correlation = mean_similarity,
        subspace_overlap = mofa_score_subspace_overlap(
          snapshots[[i]]$scores, snapshots[[j]]$scores
        ),
        stringsAsFactors = FALSE
      )
    }
  }
  if (number_runs == 1L) {
    medoid_index <- 1L
  } else {
    medoid_score <- rowMeans(similarity_matrix, na.rm = TRUE)
    medoid_score[!is.finite(medoid_score)] <- -Inf
    medoid_index <- which.max(medoid_score)
  }
  reference_name <- run_names[medoid_index]
  reference <- snapshots[[reference_name]]

  match_rows <- list()
  loading_rows <- list()
  for (target_name in run_names) {
    if (identical(target_name, reference_name)) {
      matches <- data.frame(
        reference_factor = colnames(reference$scores),
        target_factor = colnames(reference$scores),
        reference_index = seq_len(ncol(reference$scores)),
        target_index = seq_len(ncol(reference$scores)),
        correlation = 1, absolute_correlation = 1, sign = 1,
        status = "reference", accepted = TRUE, stringsAsFactors = FALSE
      )
    } else {
      matches <- match_mofa_factors(reference$scores, snapshots[[target_name]]$scores)
    }
    matches$reference_run <- reference_name
    matches$target_run <- target_name
    match_rows[[length(match_rows) + 1L]] <- matches
    if (!identical(target_name, reference_name) &&
        !is.null(reference$weights) && !is.null(snapshots[[target_name]]$weights)) {
      loading <- mofa_loading_match_metrics(
        reference$weights, snapshots[[target_name]]$weights, matches, top_n
      )
      if (nrow(loading)) {
        loading$reference_run <- reference_name
        loading$target_run <- target_name
        loading_rows[[length(loading_rows) + 1L]] <- loading
      }
    }
  }
  matches <- do.call(rbind, match_rows)
  rownames(matches) <- NULL
  loading_metrics <- if (length(loading_rows)) do.call(rbind, loading_rows) else data.frame()

  factors <- colnames(reference$scores)
  factor_rows <- lapply(factors, function(factor_name) {
    block <- matches[
      matches$reference_factor == factor_name & matches$target_run != reference_name,
      , drop = FALSE
    ]
    correlations <- block$absolute_correlation[is.finite(block$absolute_correlation)]
    loading_block <- if (nrow(loading_metrics)) {
      loading_metrics[loading_metrics$reference_factor == factor_name, , drop = FALSE]
    } else data.frame()
    data.frame(
      factor = factor_name,
      score_stability = if (length(correlations)) stats::median(correlations) else NA_real_,
      score_stability_min = if (length(correlations)) min(correlations) else NA_real_,
      recurrence = if (number_runs > 1L) {
        sum(block$absolute_correlation >= correlation_threshold, na.rm = TRUE) / (number_runs - 1L)
      } else NA_real_,
      matched_runs = length(correlations),
      loading_stability = if (nrow(loading_block)) {
        stats::median(loading_block$loading_spearman, na.rm = TRUE)
      } else NA_real_,
      top_loading_jaccard = if (nrow(loading_block)) {
        stats::median(loading_block$top_loading_jaccard, na.rm = TRUE)
      } else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  factor_summary <- do.call(rbind, factor_rows)
  factor_summary$reference_run <- reference_name
  list(
    reference_name = reference_name,
    reference_snapshot = reference,
    pairwise_models = if (length(pair_rows)) do.call(rbind, pair_rows) else data.frame(),
    matches = matches,
    loading_metrics = loading_metrics,
    factor_summary = factor_summary
  )
}

compute_mofa_factor_sharedness <- function(r2, active_view_threshold = 1.0) {
  required <- c("factor", "view", "value")
  if (!all(required %in% colnames(r2))) {
    stop("R2 table must contain factor, view, and value columns.", call. = FALSE)
  }
  r2 <- stats::aggregate(value ~ factor + view, data = r2, FUN = mean)
  factor_rows <- lapply(split(r2, r2$factor), function(block) {
    values <- pmax(0, block$value)
    total <- sum(values)
    proportions <- if (total > 0) values / total else rep(0, length(values))
    positive <- proportions > 0
    entropy <- if (sum(positive) > 1L) {
      -sum(proportions[positive] * log(proportions[positive])) / log(length(values))
    } else 0
    unnormalised_entropy <- if (sum(positive)) {
      -sum(proportions[positive] * log(proportions[positive]))
    } else 0
    data.frame(
      factor = as.character(block$factor[1L]),
      mean_r2_percent = mean(values),
      total_r2_percent = total,
      sharedness_entropy = entropy,
      effective_views = if (total > 0) exp(unnormalised_entropy) else 0,
      active_views = sum(values >= active_view_threshold),
      dominant_view = if (total > 0) as.character(block$view[which.max(values)]) else NA_character_,
      dominant_view_fraction = if (total > 0) max(proportions) else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  output <- do.call(rbind, factor_rows)
  rownames(output) <- NULL
  output
}

orient_mofa_snapshot <- function(snapshot, anchor_view = "mRNA") {
  if (is.null(snapshot$weights) || !anchor_view %in% names(snapshot$weights)) return(snapshot)
  signs <- setNames(rep(1, ncol(snapshot$scores)), colnames(snapshot$scores))
  anchor <- snapshot$weights[[anchor_view]]
  for (factor_name in intersect(colnames(anchor), names(signs))) {
    values <- anchor[, factor_name]
    finite <- which(is.finite(values))
    if (!length(finite)) next
    index <- finite[which.max(abs(values[finite]))]
    if (values[index] < 0) signs[factor_name] <- -1
  }
  snapshot$scores <- sweep(snapshot$scores, 2L, signs[colnames(snapshot$scores)], `*`)
  snapshot$weights <- lapply(snapshot$weights, function(weight) {
    sweep(weight, 2L, signs[colnames(weight)], `*`)
  })
  snapshot$orientation_sign <- signs
  snapshot
}

factor_similarity_edges <- function(reference_scores, target_scores, threshold = 0.60) {
  common <- intersect(rownames(reference_scores), rownames(target_scores))
  correlation <- stats::cor(
    reference_scores[common, , drop = FALSE],
    target_scores[common, , drop = FALSE],
    use = "pairwise.complete.obs"
  )
  indices <- which(is.finite(correlation) & abs(correlation) >= threshold, arr.ind = TRUE)
  if (!nrow(indices)) return(data.frame())
  assignment <- match_mofa_factors(reference_scores, target_scores)
  assigned_keys <- paste(
    assignment$reference_factor[assignment$accepted],
    assignment$target_factor[assignment$accepted], sep = "\r"
  )
  output <- data.frame(
    reference_factor = rownames(correlation)[indices[, 1L]],
    target_factor = colnames(correlation)[indices[, 2L]],
    correlation = correlation[indices],
    absolute_correlation = abs(correlation[indices]),
    stringsAsFactors = FALSE
  )
  output$hungarian_assignment <- paste(output$reference_factor, output$target_factor, sep = "\r") %in%
    assigned_keys
  output
}

summarise_mofa_k_candidates <- function(candidate_runs, stability_by_k,
                                        stability_threshold = 0.85,
                                        recurrence_threshold = 0.80,
                                        active_view_threshold = 1.0) {
  if (!all(c("number_factors", "seed", "fit_succeeded", "converged", "equal_view_q2") %in%
           colnames(candidate_runs))) {
    stop("Candidate run table lacks fields required for K summarisation.", call. = FALSE)
  }
  rows <- lapply(sort(unique(candidate_runs$number_factors)), function(number_factors) {
    block <- candidate_runs[candidate_runs$number_factors == number_factors, , drop = FALSE]
    successful <- block$fit_succeeded %in% TRUE
    usable <- successful & block$converged %in% TRUE
    q2 <- block$equal_view_q2[usable & is.finite(block$equal_view_q2)]
    convergence_rate <- mean(block$converged %in% TRUE)
    total_r2 <- block$equal_view_total_r2[usable & is.finite(block$equal_view_total_r2)]
    stability <- stability_by_k[[as.character(number_factors)]]
    if (!is.null(stability)) {
      sharedness <- compute_mofa_factor_sharedness(
        stability$reference_snapshot$r2, active_view_threshold
      )
      factor_metrics <- merge(stability$factor_summary, sharedness, by = "factor", all = TRUE)
      stable <- is.finite(factor_metrics$score_stability) &
        factor_metrics$score_stability >= stability_threshold &
        is.finite(factor_metrics$recurrence) & factor_metrics$recurrence >= recurrence_threshold
      stable_variance_fraction <- if (sum(factor_metrics$mean_r2_percent, na.rm = TRUE) > 0) {
        sum(factor_metrics$mean_r2_percent[stable], na.rm = TRUE) /
          sum(factor_metrics$mean_r2_percent, na.rm = TRUE)
      } else NA_real_
      median_stability <- if (any(is.finite(factor_metrics$score_stability))) {
        stats::median(factor_metrics$score_stability, na.rm = TRUE)
      } else NA_real_
      stable_factors <- sum(stable, na.rm = TRUE)
      informative_factors <- sum(
        is.finite(factor_metrics$mean_r2_percent) &
          factor_metrics$mean_r2_percent >= active_view_threshold
      )
      reference_run <- stability$reference_name
    } else {
      stable_variance_fraction <- median_stability <- NA_real_
      stable_factors <- informative_factors <- 0L
      reference_run <- NA_character_
    }
    data.frame(
      number_factors = as.integer(number_factors),
      attempted_runs = nrow(block),
      successful_runs = sum(successful),
      converged_runs = sum(block$converged %in% TRUE),
      convergence_rate = convergence_rate,
      mean_equal_view_q2 = if (length(q2)) mean(q2) else NA_real_,
      sd_equal_view_q2 = if (length(q2) > 1L) stats::sd(q2) else NA_real_,
      se_equal_view_q2 = if (length(q2) > 1L) stats::sd(q2) / sqrt(length(q2)) else 0,
      mean_equal_view_total_r2 = if (length(total_r2)) mean(total_r2) else NA_real_,
      median_factor_stability = median_stability,
      stable_factor_count = stable_factors,
      informative_factor_count = informative_factors,
      stable_variance_fraction = stable_variance_fraction,
      reference_run = reference_run,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

# Classic one-standard-error rule, followed only by outcome-free technical
# gates.  If no K passes the stability gates, a deterministic relaxed result is
# returned and explicitly labelled rather than silently changing thresholds.
select_mofa_k_one_se <- function(k_summary, minimum_convergence_rate = 0.80,
                                 minimum_median_stability = 0.85,
                                 minimum_stable_variance_fraction = 0.95,
                                 allow_relaxed = TRUE) {
  required <- c(
    "number_factors", "mean_equal_view_q2", "se_equal_view_q2",
    "convergence_rate", "median_factor_stability", "stable_variance_fraction"
  )
  if (!all(required %in% colnames(k_summary))) {
    stop("K summary lacks columns needed by the one-SE rule.", call. = FALSE)
  }
  output <- k_summary[order(k_summary$number_factors), , drop = FALSE]
  technically_trainable <- is.finite(output$mean_equal_view_q2) &
    is.finite(output$convergence_rate) & output$convergence_rate >= minimum_convergence_rate
  if (!any(technically_trainable)) {
    stop("No candidate K has finite Q2 and the required convergence rate.", call. = FALSE)
  }
  candidate_indices <- which(technically_trainable)
  best_index <- candidate_indices[which.max(output$mean_equal_view_q2[candidate_indices])]
  best_se <- output$se_equal_view_q2[best_index]
  if (!is.finite(best_se) || best_se < 0) best_se <- 0
  cutoff <- output$mean_equal_view_q2[best_index] - best_se
  output$within_one_se <- technically_trainable & output$mean_equal_view_q2 >= cutoff
  output$passes_stability <- is.finite(output$median_factor_stability) &
    output$median_factor_stability >= minimum_median_stability
  output$passes_stable_variance <- is.finite(output$stable_variance_fraction) &
    output$stable_variance_fraction >= minimum_stable_variance_fraction
  output$strictly_eligible <- output$within_one_se & output$passes_stability &
    output$passes_stable_variance
  strict <- which(output$strictly_eligible)
  if (length(strict)) {
    selected_index <- strict[which.min(output$number_factors[strict])]
    tier <- "one_se_with_convergence_stability_and_stable_variance"
  } else {
    if (!isTRUE(allow_relaxed)) {
      stop(
        "No candidate K passed the prespecified one-SE, stability, and stable-variance gates. ",
        "Inspect the audit tables or explicitly enable relaxed selection.",
        call. = FALSE
      )
    }
    relaxed <- which(output$within_one_se)
    selected_index <- relaxed[which.min(output$number_factors[relaxed])]
    tier <- "one_se_relaxed_stability_flagged"
  }
  output$selected <- FALSE
  output$selected[selected_index] <- TRUE
  output$one_se_cutoff <- cutoff
  output$selection_tier <- tier
  output$best_predictive_k <- output$number_factors[best_index]
  list(
    table = output,
    selected_k = output$number_factors[selected_index],
    best_predictive_k = output$number_factors[best_index],
    one_se_cutoff = cutoff,
    selection_tier = tier
  )
}

normalise_hallmark_pathways <- function(term2gene) {
  if (is.list(term2gene) && !is.data.frame(term2gene)) {
    pathways <- lapply(term2gene, unique)
  } else if (is.data.frame(term2gene)) {
    term_column <- intersect(c("term", "gs_name", "pathway"), colnames(term2gene))
    gene_column <- intersect(c("gene", "ncbi_gene", "entrez_gene"), colnames(term2gene))
    if (!length(term_column) || !length(gene_column)) {
      stop("TERM2GENE needs a pathway/term and gene/Entrez column.", call. = FALSE)
    }
    terms <- as.character(term2gene[[term_column[1L]]])
    genes <- as.character(term2gene[[gene_column[1L]]])
    keep <- !is.na(terms) & nzchar(terms) & !is.na(genes) & nzchar(genes)
    pathways <- split(genes[keep], terms[keep])
    pathways <- lapply(pathways, unique)
  } else {
    stop("Hallmark pathways must be a named list or TERM2GENE data frame.", call. = FALSE)
  }
  pathways[nzchar(names(pathways)) & lengths(pathways) > 0L]
}

sensitivity_extract_entrez <- function(feature_ids) {
  suffix <- sub("^.*[|]", "", as.character(feature_ids))
  suffix[!grepl("^[0-9]+$", suffix)] <- NA_character_
  suffix
}

prepare_mofa_factor_gene_ranking <- function(weight_matrix, factor_name) {
  values <- weight_matrix[, factor_name]
  table <- data.frame(
    feature = rownames(weight_matrix),
    entrez_id = sensitivity_extract_entrez(rownames(weight_matrix)),
    value = as.numeric(values),
    stringsAsFactors = FALSE
  )
  table <- table[!is.na(table$entrez_id) & is.finite(table$value), , drop = FALSE]
  table <- table[order(table$entrez_id, -abs(table$value), table$feature), , drop = FALSE]
  table <- table[!duplicated(table$entrez_id), , drop = FALSE]
  ranking <- table$value
  names(ranking) <- table$entrez_id
  sort(ranking, decreasing = TRUE)
}

# Hallmark inference is performed for every factor in the selected model.
# `q_global` controls BH FDR across every factor-by-pathway test, avoiding the
# common error of selecting a factor after separate per-factor corrections.
annotate_all_mofa_factors_hallmark <- function(
    weights, term2gene, min_size = 10L, max_size = 500L, seed = 1L,
    database_version = NA_character_) {
  if (!requireNamespace("fgsea", quietly = TRUE)) {
    stop("Package `fgsea` is required for all-factor Hallmark annotation.", call. = FALSE)
  }
  if (!requireNamespace("BiocParallel", quietly = TRUE)) {
    stop("Package `BiocParallel` is required for deterministic serial GSEA.", call. = FALSE)
  }
  mrna_view <- if ("mRNA" %in% names(weights)) "mRNA" else {
    candidates <- names(weights)[grepl("mrna|gene|rna", names(weights), ignore.case = TRUE)]
    if (length(candidates)) candidates[1L] else NA_character_
  }
  if (is.na(mrna_view)) stop("Could not identify the mRNA view for Hallmark GSEA.", call. = FALSE)
  weight_matrix <- weights[[mrna_view]]
  pathways <- normalise_hallmark_pathways(term2gene)
  if (!length(pathways)) stop("No non-empty Hallmark pathways were supplied.", call. = FALSE)

  result_rows <- list()
  audit_rows <- list()
  factors <- colnames(weight_matrix)
  for (factor_index in seq_along(factors)) {
    factor_name <- factors[factor_index]
    ranking <- prepare_mofa_factor_gene_ranking(weight_matrix, factor_name)
    overlap <- intersect(names(ranking), unique(unlist(pathways, use.names = FALSE)))
    audit_rows[[factor_index]] <- data.frame(
      factor = factor_name,
      ranked_genes = length(ranking),
      hallmark_overlap = length(overlap),
      stringsAsFactors = FALSE
    )
    if (length(ranking) < 100L || length(overlap) < 100L) next
    result <- sensitivity_with_seed(seed + factor_index - 1L, fgsea::fgseaMultilevel(
      pathways = pathways,
      stats = ranking,
      minSize = as.integer(min_size),
      maxSize = as.integer(max_size),
      eps = 0,
      scoreType = "std",
      gseaParam = 1,
      BPPARAM = BiocParallel::SerialParam(
        progressbar = FALSE, RNGseed = as.integer(seed + factor_index - 1L)
      )
    ))
    result <- as.data.frame(result)
    if (!nrow(result)) next
    if ("leadingEdge" %in% colnames(result)) {
      result$leadingEdge <- vapply(result$leadingEdge, paste, collapse = ";", character(1))
    }
    result$factor <- factor_name
    result_rows[[length(result_rows) + 1L]] <- result
  }
  audit <- do.call(rbind, audit_rows)
  if (!length(result_rows)) return(list(results = data.frame(), audit = audit))
  results <- do.call(rbind, result_rows)
  rownames(results) <- NULL
  results$q_within_factor <- results$padj
  results$q_global <- stats::p.adjust(results$pval, method = "BH")
  results$global_fdr_significant_0_05 <- is.finite(results$q_global) & results$q_global < 0.05
  results$database_version <- database_version
  results$orientation_note <- paste(
    "Signs are relative to deterministic largest-absolute-mRNA-loading orientation;",
    "MOFA factor orientation is otherwise non-identifiable."
  )
  list(results = results, audit = audit)
}

align_full_mofa_snapshots <- function(full_snapshots, stability, oriented_reference) {
  reference_run <- stability$reference_name
  orientation_sign <- oriented_reference$orientation_sign
  if (is.null(orientation_sign)) {
    orientation_sign <- setNames(
      rep(1, ncol(oriented_reference$scores)), colnames(oriented_reference$scores)
    )
  }
  aligned <- setNames(vector("list", length(full_snapshots)), names(full_snapshots))
  for (run_name in names(full_snapshots)) {
    if (identical(run_name, reference_run)) {
      aligned[[run_name]] <- oriented_reference
      next
    }
    matches <- stability$matches[
      stability$matches$target_run == run_name, , drop = FALSE
    ]
    current <- align_mofa_factors(
      full_snapshots[[run_name]]$scores,
      full_snapshots[[run_name]]$weights,
      matches
    )
    current$scores <- sweep(
      current$scores,
      2L,
      orientation_sign[colnames(current$scores)],
      `*`
    )
    current$weights <- lapply(current$weights, function(weight) {
      sweep(weight, 2L, orientation_sign[colnames(weight)], `*`)
    })
    aligned[[run_name]] <- list(
      scores = current$scores,
      weights = current$weights,
      r2 = full_snapshots[[run_name]]$r2,
      orientation_sign = orientation_sign,
      matched_to_reference = matches
    )
  }
  aligned
}

annotate_mofa_snapshot_replicates_hallmark <- function(
    aligned_snapshots, term2gene, min_size = 10L, max_size = 500L,
    seed = 1L, database_version = NA_character_) {
  result_rows <- list()
  audit_rows <- list()
  for (run_index in seq_along(aligned_snapshots)) {
    run_name <- names(aligned_snapshots)[run_index]
    annotated <- annotate_all_mofa_factors_hallmark(
      aligned_snapshots[[run_name]]$weights,
      term2gene,
      min_size = min_size,
      max_size = max_size,
      seed = as.integer(seed + 1000L * (run_index - 1L)),
      database_version = database_version
    )
    if (nrow(annotated$results)) {
      annotated$results$run <- run_name
      result_rows[[length(result_rows) + 1L]] <- annotated$results
    }
    if (nrow(annotated$audit)) {
      annotated$audit$run <- run_name
      audit_rows[[length(audit_rows) + 1L]] <- annotated$audit
    }
  }
  list(
    results = if (length(result_rows)) do.call(rbind, result_rows) else data.frame(),
    audit = if (length(audit_rows)) do.call(rbind, audit_rows) else data.frame()
  )
}

summarise_hallmark_recurrence <- function(
    replicate_results, expected_runs, fdr_threshold = 0.05,
    recurrence_threshold = 0.60) {
  required <- c("run", "factor", "pathway", "NES", "q_global")
  if (!nrow(replicate_results)) return(data.frame())
  if (!all(required %in% colnames(replicate_results))) {
    stop("Replicate Hallmark results lack recurrence fields.", call. = FALSE)
  }
  expected_runs <- as.integer(expected_runs)
  if (expected_runs < 2L) {
    stop("Hallmark recurrence requires at least two full-data runs.", call. = FALSE)
  }
  blocks <- split(
    replicate_results,
    interaction(
      replicate_results$factor,
      replicate_results$pathway,
      drop = TRUE,
      lex.order = TRUE
    )
  )
  rows <- lapply(blocks, function(block) {
    finite <- is.finite(block$NES) & is.finite(block$q_global)
    tested <- block[finite, , drop = FALSE]
    if (!nrow(tested)) return(NULL)
    median_nes <- stats::median(tested$NES)
    consensus_sign <- sign(median_nes)
    if (!is.finite(consensus_sign) || consensus_sign == 0) {
      consensus_sign <- sign(tested$NES[which.max(abs(tested$NES))])
    }
    significant <- tested$q_global < fdr_threshold & sign(tested$NES) == consensus_sign
    significant_runs <- length(unique(tested$run[significant]))
    recurrence <- significant_runs / expected_runs
    data.frame(
      factor = as.character(tested$factor[1L]),
      pathway = as.character(tested$pathway[1L]),
      direction = if (consensus_sign >= 0) "Positive" else "Negative",
      expected_runs = expected_runs,
      tested_runs = length(unique(tested$run)),
      directionally_significant_runs = significant_runs,
      directional_recurrence = recurrence,
      median_NES = median_nes,
      min_q_global = min(tested$q_global),
      median_q_global = stats::median(tested$q_global),
      recurrent_hallmark = recurrence >= recurrence_threshold,
      stringsAsFactors = FALSE
    )
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) return(data.frame())
  output <- do.call(rbind, rows)
  output <- output[order(
    output$factor,
    !output$recurrent_hallmark,
    -output$directional_recurrence,
    output$min_q_global,
    -abs(output$median_NES),
    output$pathway
  ), , drop = FALSE]
  rownames(output) <- NULL
  output
}

finite_percentile_rank <- function(values) {
  output <- rep(NA_real_, length(values))
  finite <- is.finite(values)
  number <- sum(finite)
  if (!number) return(output)
  if (number == 1L || length(unique(values[finite])) == 1L) {
    output[finite] <- 1
  } else {
    output[finite] <- (rank(values[finite], ties.method = "average") - 1) / (number - 1)
  }
  output
}

mofa_loading_concentration <- function(weights, anchor_view = "mRNA") {
  matrix <- weights[[anchor_view]]
  values <- vapply(seq_len(ncol(matrix)), function(column) {
    absolute <- abs(matrix[, column])
    absolute <- absolute[is.finite(absolute) & absolute > 0]
    if (length(absolute) < 2L || sum(absolute) <= 0) return(NA_real_)
    probabilities <- absolute / sum(absolute)
    1 + sum(probabilities * log(probabilities)) / log(length(probabilities))
  }, numeric(1))
  data.frame(factor = colnames(matrix), loading_concentration = values,
             stringsAsFactors = FALSE)
}

# This ranking is explicitly descriptive and outcome-blind.  Technical
# eligibility is applied before ranking.  A factor is not labelled Hallmark
# supported unless at least one pathway passes the global factor-by-pathway FDR.
rank_mofa_factor_interpretability <- function(
    factor_metrics, weights, hallmark_results = NULL, hallmark_recurrence = NULL,
    minimum_mean_r2 = 1.0, minimum_stability = 0.85,
    minimum_recurrence = 0.80, hallmark_fdr = 0.05,
    require_hallmark_support = FALSE,
    component_weights = c(
      stability = 0.25, variance = 0.20, sharedness = 0.15,
      biology = 0.25, loading = 0.15
    )) {
  required <- c("factor", "mean_r2_percent", "sharedness_entropy", "score_stability", "recurrence")
  if (!all(required %in% colnames(factor_metrics))) {
    stop("Factor metrics lack fields needed for interpretability ranking.", call. = FALSE)
  }
  output <- merge(
    factor_metrics,
    mofa_loading_concentration(weights),
    by = "factor", all.x = TRUE, sort = FALSE
  )
  has_replicated_hallmark <- !is.null(hallmark_recurrence) && nrow(hallmark_recurrence)
  has_reference_hallmark <- !is.null(hallmark_results) && nrow(hallmark_results)
  if (has_replicated_hallmark) {
    hallmark_rows <- lapply(split(hallmark_recurrence, hallmark_recurrence$factor), function(block) {
      supported <- block[block$recurrent_hallmark %in% TRUE, , drop = FALSE]
      ranked <- if (nrow(supported)) supported else block
      ranked <- ranked[order(
        !ranked$recurrent_hallmark,
        -ranked$directional_recurrence,
        ranked$min_q_global,
        -abs(ranked$median_NES),
        ranked$pathway
      ), , drop = FALSE]
      top <- ranked[1L, , drop = FALSE]
      data.frame(
        factor = as.character(block$factor[1L]),
        min_hallmark_q_global = if (nrow(supported)) {
          min(supported$min_q_global, na.rm = TRUE)
        } else NA_real_,
        globally_significant_hallmarks = sum(block$min_q_global < hallmark_fdr, na.rm = TRUE),
        recurrent_hallmarks = nrow(supported),
        maximum_hallmark_recurrence = max(block$directional_recurrence, na.rm = TRUE),
        top_hallmark = as.character(top$pathway),
        top_hallmark_nes = top$median_NES,
        hallmark_evidence_source = "directionally_recurrent_across_full_data_seeds",
        stringsAsFactors = FALSE
      )
    })
    hallmark_summary <- do.call(rbind, hallmark_rows)
    output <- merge(output, hallmark_summary, by = "factor", all.x = TRUE, sort = FALSE)
  } else if (has_reference_hallmark) {
    hallmark_rows <- lapply(split(hallmark_results, hallmark_results$factor), function(block) {
      order_index <- order(block$q_global, -abs(block$NES), block$pathway)
      top <- block[order_index[1L], , drop = FALSE]
      data.frame(
        factor = as.character(block$factor[1L]),
        min_hallmark_q_global = min(block$q_global, na.rm = TRUE),
        globally_significant_hallmarks = sum(block$q_global < hallmark_fdr, na.rm = TRUE),
        recurrent_hallmarks = NA_integer_,
        maximum_hallmark_recurrence = NA_real_,
        top_hallmark = as.character(top$pathway),
        top_hallmark_nes = top$NES,
        hallmark_evidence_source = "single_reference_run",
        stringsAsFactors = FALSE
      )
    })
    hallmark_summary <- do.call(rbind, hallmark_rows)
    output <- merge(output, hallmark_summary, by = "factor", all.x = TRUE, sort = FALSE)
  } else {
    output$min_hallmark_q_global <- NA_real_
    output$globally_significant_hallmarks <- NA_integer_
    output$recurrent_hallmarks <- NA_integer_
    output$maximum_hallmark_recurrence <- NA_real_
    output$top_hallmark <- NA_character_
    output$top_hallmark_nes <- NA_real_
    output$hallmark_evidence_source <- "not_available"
  }
  output$eligible_for_interpretation <- is.finite(output$mean_r2_percent) &
    output$mean_r2_percent >= minimum_mean_r2 &
    is.finite(output$score_stability) & output$score_stability >= minimum_stability &
    is.finite(output$recurrence) & output$recurrence >= minimum_recurrence
  output$component_stability <- pmin(1, pmax(0, output$score_stability))
  output$component_variance <- finite_percentile_rank(output$mean_r2_percent)
  output$component_sharedness <- pmin(1, pmax(0, output$sharedness_entropy))
  output$hallmark_supported <- if (has_replicated_hallmark) {
    is.finite(output$recurrent_hallmarks) & output$recurrent_hallmarks > 0L
  } else {
    is.finite(output$min_hallmark_q_global) & output$min_hallmark_q_global < hallmark_fdr
  }
  biology_strength <- rep(NA_real_, nrow(output))
  supported <- output$hallmark_supported & is.finite(output$min_hallmark_q_global)
  biology_strength[supported] <- -log10(pmax(
    output$min_hallmark_q_global[supported], .Machine$double.xmin
  ))
  biology_rank <- finite_percentile_rank(biology_strength)
  output$component_biology <- if (has_replicated_hallmark || has_reference_hallmark) {
    rep(0, nrow(output))
  } else {
    rep(NA_real_, nrow(output))
  }
  output$component_biology[supported] <- biology_rank[supported]
  output$component_parsimony <- finite_percentile_rank(output$loading_concentration)
  loading_spearman_component <- if ("loading_stability" %in% colnames(output)) {
    pmin(1, pmax(0, (output$loading_stability + 1) / 2))
  } else rep(NA_real_, nrow(output))
  loading_jaccard_component <- if ("top_loading_jaccard" %in% colnames(output)) {
    pmin(1, pmax(0, output$top_loading_jaccard))
  } else rep(NA_real_, nrow(output))
  output$component_loading <- rowMeans(
    cbind(loading_spearman_component, loading_jaccard_component), na.rm = TRUE
  )
  output$component_loading[!is.finite(output$component_loading)] <- NA_real_

  component_columns <- paste0("component_", names(component_weights))
  if (!all(component_columns %in% colnames(output))) {
    stop("Unknown interpretability score component.", call. = FALSE)
  }
  score <- rep(NA_real_, nrow(output))
  for (row_index in seq_len(nrow(output))) {
    values <- as.numeric(output[row_index, component_columns, drop = TRUE])
    available <- is.finite(values) & is.finite(component_weights) & component_weights > 0
    if (any(available)) {
      score[row_index] <- sum(values[available] * component_weights[available]) /
        sum(component_weights[available])
    }
  }
  output$interpretability_score <- score
  structural_component_names <- setdiff(names(component_weights), "biology")
  structural_component_columns <- paste0("component_", structural_component_names)
  structural_weights <- component_weights[structural_component_names]
  structural_score <- rep(NA_real_, nrow(output))
  for (row_index in seq_len(nrow(output))) {
    values <- as.numeric(output[row_index, structural_component_columns, drop = TRUE])
    available <- is.finite(values) & is.finite(structural_weights) & structural_weights > 0
    if (any(available)) {
      structural_score[row_index] <- sum(values[available] * structural_weights[available]) /
        sum(structural_weights[available])
    }
  }
  output$structural_score <- structural_score
  output$structural_rank <- NA_integer_
  structurally_eligible <- which(
    output$eligible_for_interpretation & is.finite(output$structural_score)
  )
  if (length(structurally_eligible)) {
    ordered <- structurally_eligible[order(
      -output$structural_score[structurally_eligible],
      -output$mean_r2_percent[structurally_eligible],
      output$factor[structurally_eligible]
    )]
    output$structural_rank[ordered] <- seq_along(ordered)
  }
  output$interpretability_rank <- NA_integer_
  eligible <- which(output$eligible_for_interpretation & is.finite(output$interpretability_score))
  if (length(eligible)) {
    ordered <- eligible[order(
      -output$interpretability_score[eligible],
      -output$mean_r2_percent[eligible], output$factor[eligible]
    )]
    output$interpretability_rank[ordered] <- seq_along(ordered)
  }
  output$structurally_preferred <- !is.na(output$structural_rank) &
    output$structural_rank == 1L
  output$eligible_for_biological_followup <- output$eligible_for_interpretation &
    if (isTRUE(require_hallmark_support)) output$hallmark_supported else TRUE
  if (!has_reference_hallmark && !has_replicated_hallmark) {
    output$eligible_for_biological_followup <- FALSE
  }
  output$biological_followup_rank <- NA_integer_
  biological_eligible <- which(
    output$eligible_for_biological_followup & is.finite(output$interpretability_score)
  )
  if (length(biological_eligible)) {
    ordered <- biological_eligible[order(
      -output$interpretability_score[biological_eligible],
      -output$mean_r2_percent[biological_eligible],
      output$factor[biological_eligible]
    )]
    output$biological_followup_rank[ordered] <- seq_along(ordered)
  }
  output$selected_for_biological_followup <- !is.na(output$biological_followup_rank) &
    output$biological_followup_rank == 1L
  output$selection_scope <- if (!has_reference_hallmark && !has_replicated_hallmark) {
    "structural_only_no_hallmark"
  } else if (has_replicated_hallmark) {
    "outcome_blind_structural_and_replicated_hallmark"
  } else "outcome_blind_structural_and_reference_hallmark"
  output <- output[order(is.na(output$interpretability_rank), output$interpretability_rank,
                         -output$mean_r2_percent, output$factor), , drop = FALSE]
  rownames(output) <- NULL
  output
}

sensitivity_config_value <- function(config, name, default) {
  value <- config[[name]]
  if (is.null(value) || !length(value) || all(is.na(value))) default else value
}

write_sensitivity_csv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(x, path, row.names = FALSE, quote = TRUE, na = "")
  invisible(path)
}

save_sensitivity_plot <- function(plot, stem, figure_dir, dpi = 400L,
                                  width = 9, height = 6) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package `ggplot2` is required to export sensitivity figures.", call. = FALSE)
  }
  stopifnot(width >= 8, width <= 10, height >= 6, height <= 8)
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(
    file.path(figure_dir, paste0(stem, ".tiff")), plot = plot, device = "tiff",
    width = width, height = height, units = "in", dpi = as.integer(dpi),
    compression = "lzw", bg = "white"
  )
  ggplot2::ggsave(
    file.path(figure_dir, paste0(stem, ".pdf")), plot = plot,
    device = grDevices::cairo_pdf, width = width, height = height,
    units = "in", bg = "white"
  )
  invisible(plot)
}

plot_mofa_k_selection <- function(selection) {
  table <- selection$table
  ggplot2::ggplot(table, ggplot2::aes(x = number_factors, y = mean_equal_view_q2)) +
    ggplot2::geom_hline(
      yintercept = selection$one_se_cutoff, linetype = "dotted", colour = "grey35"
    ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(
        ymin = mean_equal_view_q2 - se_equal_view_q2,
        ymax = mean_equal_view_q2 + se_equal_view_q2
      ), width = 0.35, colour = "#2F5D8C"
    ) +
    ggplot2::geom_line(colour = "#2F5D8C", linewidth = 0.8) +
    ggplot2::geom_point(ggplot2::aes(fill = strictly_eligible), shape = 21, size = 3.2) +
    ggplot2::geom_vline(
      xintercept = selection$selected_k, colour = "#B23A48", linetype = "dashed"
    ) +
    ggplot2::scale_fill_manual(values = c(`TRUE` = "#4C956C", `FALSE` = "white")) +
    ggplot2::scale_x_continuous(breaks = table$number_factors) +
    ggplot2::labs(
      x = "Initial MOFA factors (K)", y = expression("Held-out equal-view " * Q^2),
      fill = "Strictly eligible",
      title = "Survival-blind MOFA latent-dimensionality selection",
      subtitle = paste0(
        "One-SE rule; selected K = ", selection$selected_k, " (", selection$selection_tier, ")"
      ),
      caption = "The dotted line is the one-standard-error cutoff; survival was not used."
    ) +
    ggplot2::theme_classic(base_size = 12)
}

plot_mofa_stability_grid <- function(factor_stability, threshold) {
  ggplot2::ggplot(
    factor_stability,
    ggplot2::aes(x = factor(number_factors), y = score_stability)
  ) +
    ggplot2::geom_hline(yintercept = threshold, linetype = "dashed", colour = "#B23A48") +
    ggplot2::geom_boxplot(outlier.shape = NA, fill = "#DCEAF5", colour = "#2F5D8C") +
    ggplot2::geom_jitter(width = 0.12, height = 0, alpha = 0.7, size = 1.8) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(
      x = "Initial MOFA factors (K)", y = "Median matched |score correlation|",
      title = "Factor stability across held-out-mask/initialisation repeats",
      subtitle = "One-to-one Hungarian matching; dashed line is the prespecified threshold"
    ) +
    ggplot2::theme_classic(base_size = 12)
}

plot_selected_mofa_r2 <- function(r2, interpretability) {
  ranking <- interpretability$factor[order(
    is.na(interpretability$interpretability_rank),
    interpretability$interpretability_rank,
    -interpretability$mean_r2_percent
  )]
  plot_data <- r2
  plot_data$factor <- factor(plot_data$factor, levels = ranking)
  ggplot2::ggplot(plot_data, ggplot2::aes(x = factor, y = view, fill = value)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.5) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f", value)), size = 3) +
    ggplot2::scale_fill_gradient(low = "#F7FBFF", high = "#08519C") +
    ggplot2::labs(
      x = "Factor (outcome-blind interpretability order)", y = "Omics layer",
      fill = expression(R^2~"(%)"),
      title = "Selected-model variance explained and cross-view support"
    ) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

plot_mofa_interpretability_components <- function(interpretability) {
  columns <- c(
    stability = "component_stability", variance = "component_variance",
    sharedness = "component_sharedness", Hallmark = "component_biology",
    loading_reproducibility = "component_loading"
  )
  rows <- lapply(names(columns), function(component) {
    data.frame(
      factor = interpretability$factor,
      component = component,
      value = interpretability[[columns[[component]]]],
      eligible = interpretability$eligible_for_interpretation,
      stringsAsFactors = FALSE
    )
  })
  plot_data <- do.call(rbind, rows)
  factor_order <- rev(interpretability$factor)
  plot_data$factor <- factor(plot_data$factor, levels = factor_order)
  ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = value, y = factor, colour = component, shape = eligible)
  ) +
    ggplot2::geom_point(position = ggplot2::position_dodge(width = 0.55), size = 2.7) +
    ggplot2::scale_x_continuous(limits = c(0, 1)) +
    ggplot2::labs(
      x = "Scaled outcome-blind evidence component", y = NULL,
      colour = "Component", shape = "Technically eligible",
      title = "Transparent factor interpretability evidence",
      subtitle = "Survival is excluded from every component and from the ranking"
    ) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(legend.position = "bottom")
}

plot_all_factor_hallmark <- function(hallmark_results, maximum_pathways = 15L) {
  if (is.null(hallmark_results) || !nrow(hallmark_results)) return(NULL)
  significant <- hallmark_results[hallmark_results$q_global < 0.05, , drop = FALSE]
  source <- if (nrow(significant)) significant else hallmark_results
  pathway_order <- unique(source$pathway[order(source$q_global, -abs(source$NES))])
  pathway_order <- utils::head(pathway_order, as.integer(maximum_pathways))
  plot_data <- hallmark_results[hallmark_results$pathway %in% pathway_order, , drop = FALSE]
  plot_data$pathway <- factor(plot_data$pathway, levels = rev(pathway_order))
  ggplot2::ggplot(plot_data, ggplot2::aes(x = factor, y = pathway, fill = NES)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.35) +
    ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
    ggplot2::labs(
      x = "MOFA factor", y = NULL, fill = "NES",
      title = "Hallmark enrichment across every selected-model factor",
      subtitle = if (nrow(significant)) {
        "Pathways shown have evidence after global factor-by-pathway BH correction"
      } else "No global-FDR pathway; top nonsignificant pathways shown transparently"
    ) +
    ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

extract_sensitivity_top_loadings <- function(weights, top_n = 20L) {
  rows <- list()
  for (view_name in names(weights)) {
    weight <- weights[[view_name]]
    for (factor_name in colnames(weight)) {
      values <- weight[, factor_name]
      finite <- which(is.finite(values))
      order_index <- finite[order(-abs(values[finite]), rownames(weight)[finite])]
      order_index <- utils::head(order_index, as.integer(top_n))
      rows[[length(rows) + 1L]] <- data.frame(
        factor = factor_name, view = view_name,
        feature = rownames(weight)[order_index], value = values[order_index],
        absolute_weight = abs(values[order_index]),
        direction = ifelse(values[order_index] >= 0, "Positive", "Negative"),
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

evaluate_masked_mofa_candidate <- function(
    views, masks, number_factors, seed, model_dir, mask_id, config,
    force_retrain = FALSE, verbose = FALSE) {
  masked_views <- apply_mofa_entry_masks(views, masks)
  fit <- fit_mofa_sensitivity_candidate(
    masked_views, number_factors, seed, model_dir, mask_id, config,
    force_retrain = force_retrain, verbose = verbose
  )
  training <- mofa_candidate_training_metrics(fit$model)
  snapshot <- extract_mofa_sensitivity_snapshot(fit$model, include_weights = FALSE)
  predictions <- extract_mofa_predictions(fit$model)
  predictions <- predictions[names(views)]
  q2 <- score_mofa_masked_predictions(
    views,
    predictions,
    masks,
    require_all_views = isTRUE(sensitivity_config_value(
      config, "sensitivity_require_all_view_q2", TRUE
    ))
  )
  total_by_view <- stats::aggregate(value ~ view, data = snapshot$r2, FUN = sum)
  run <- data.frame(
    model_id = fit$paths$id,
    number_factors = as.integer(number_factors),
    seed = as.integer(seed),
    mask_id = as.character(mask_id),
    fit_succeeded = TRUE,
    cached = fit$cached,
    converged = training$converged,
    reached_iteration_cap = training$reached_iteration_cap,
    termination_reason = training$termination_reason,
    completed_iterations = training$completed_iterations,
    freq_elbo = training$freq_elbo,
    final_relative_elbo_change = training$final_relative_elbo_change,
    final_elbo = training$final_elbo,
    MOFA2_version = training$MOFA2_version,
    mofapy2_version = training$mofapy2_version,
    equal_view_q2 = q2$equal_view_q2,
    equal_view_rmse = q2$equal_view_rmse,
    all_views_scorable = q2$all_views_scorable,
    equal_view_total_r2 = mean(total_by_view$value),
    model_path = fit$paths$hdf5,
    error = NA_character_,
    stringsAsFactors = FALSE
  )
  q2$by_view$model_id <- fit$paths$id
  q2$by_view$number_factors <- as.integer(number_factors)
  q2$by_view$seed <- as.integer(seed)
  q2$by_view$mask_id <- as.character(mask_id)
  list(run = run, q2 = q2$by_view, snapshot = snapshot, paths = fit$paths)
}

failed_sensitivity_run <- function(number_factors, seed, mask_id, model_dir, error) {
  paths <- sensitivity_model_paths(model_dir, number_factors, seed, mask_id)
  data.frame(
    model_id = paths$id, number_factors = as.integer(number_factors), seed = as.integer(seed),
    mask_id = as.character(mask_id), fit_succeeded = FALSE, cached = FALSE,
    converged = FALSE, reached_iteration_cap = NA, completed_iterations = NA_integer_,
    termination_reason = "fit_failed", freq_elbo = NA_integer_,
    final_relative_elbo_change = NA_real_, final_elbo = NA_real_,
    MOFA2_version = as.character(utils::packageVersion("MOFA2")),
    mofapy2_version = mofapy2_backend_version(),
    equal_view_q2 = NA_real_, equal_view_rmse = NA_real_,
    all_views_scorable = FALSE,
    equal_view_total_r2 = NA_real_, model_path = paths$hdf5,
    error = conditionMessage(error), stringsAsFactors = FALSE
  )
}

# End-to-end sensitivity workflow.  The signature intentionally contains no
# clinical/survival object, making outcome leakage impossible through this API.
run_mofa_factor_sensitivity <- function(
    views,
    factor_counts = sensitivity_config_value(CONFIG, "sensitivity_factor_counts", c(5L, 8L, 10L, 12L, 15L)),
    seeds = sensitivity_config_value(CONFIG, "sensitivity_seeds", c(20260710L, 20260711L, 20260712L)),
    config = CONFIG,
    model_dir = if (exists("SENSITIVITY_MODEL_DIR", inherits = TRUE)) SENSITIVITY_MODEL_DIR else file.path(MODEL_DIR, "factor_sensitivity"),
    table_dir = if (exists("SENSITIVITY_TABLE_DIR", inherits = TRUE)) SENSITIVITY_TABLE_DIR else file.path(TABLE_DIR, "factor_sensitivity"),
    figure_dir = if (exists("SENSITIVITY_FIGURE_DIR", inherits = TRUE)) SENSITIVITY_FIGURE_DIR else file.path(FIGURE_DIR, "mofa_factor_sensitivity"),
    mask_fraction = NULL,
    force_retrain = if (exists("FORCE_RETRAIN", inherits = TRUE)) isTRUE(FORCE_RETRAIN) else FALSE,
    structural_only = if (exists("STRUCTURAL_ONLY", inherits = TRUE)) isTRUE(STRUCTURAL_ONLY) else FALSE,
    hallmark_term2gene = NULL,
    hallmark_database_version = NA_character_,
    verbose = FALSE) {
  validate_sensitivity_views(views, allow_missing = FALSE)
  if (is.null(mask_fraction)) {
    mask_fraction <- as.numeric(sensitivity_config_value(
      config, "sensitivity_mask_fraction", 0.05
    ))
  }
  factor_counts <- sort(unique(as.integer(factor_counts)))
  seeds <- unique(as.integer(seeds))
  if (!length(factor_counts) || anyNA(factor_counts) || any(factor_counts < 1L)) {
    stop("At least one positive candidate factor count is required.", call. = FALSE)
  }
  if (length(seeds) < 2L || anyNA(seeds)) {
    stop("At least two deterministic seeds are required for stability analysis.", call. = FALSE)
  }
  if (!requireNamespace("clue", quietly = TRUE)) stop("Package `clue` is required.", call. = FALSE)
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Package `ggplot2` is required.", call. = FALSE)
  dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  stability_threshold <- as.numeric(sensitivity_config_value(
    config, "sensitivity_stability_threshold", 0.85
  ))
  active_threshold <- as.numeric(sensitivity_config_value(
    config, "sensitivity_active_r2_threshold", 1.0
  ))
  recurrence_threshold <- as.numeric(sensitivity_config_value(
    config, "sensitivity_recurrence_threshold", 0.80
  ))
  stable_variance_threshold <- as.numeric(sensitivity_config_value(
    config, "sensitivity_stable_variance_fraction_threshold",
    sensitivity_config_value(config, "sensitivity_variance_saturation_fraction", 0.95)
  ))
  minimum_convergence_rate <- as.numeric(sensitivity_config_value(
    config, "sensitivity_minimum_convergence_rate", 0.80
  ))

  masks <- setNames(lapply(seq_along(seeds), function(index) {
    make_mofa_entry_masks(views, mask_fraction, seed = seeds[index] + 100000L)
  }), paste0("seed_", seeds))

  run_rows <- list()
  q2_rows <- list()
  snapshots_by_k <- setNames(vector("list", length(factor_counts)), as.character(factor_counts))
  paths_by_k <- setNames(vector("list", length(factor_counts)), as.character(factor_counts))
  for (number_factors in factor_counts) {
    k_name <- as.character(number_factors)
    for (seed_index in seq_along(seeds)) {
      seed <- seeds[seed_index]
      run_name <- paste0("seed_", seed)
      mask_id <- sprintf("mask%02d", seed_index)
      message("MOFA sensitivity screening: K=", number_factors, ", seed=", seed)
      evaluated <- tryCatch(
        evaluate_masked_mofa_candidate(
          views, masks[[run_name]], number_factors, seed, model_dir, mask_id,
          config, force_retrain, verbose
        ),
        error = function(error) error
      )
      if (inherits(evaluated, "error")) {
        warning("Candidate ", sensitivity_model_id(number_factors, seed, mask_id),
                " failed: ", conditionMessage(evaluated))
        run_rows[[length(run_rows) + 1L]] <- failed_sensitivity_run(
          number_factors, seed, mask_id, model_dir, evaluated
        )
      } else {
        run_rows[[length(run_rows) + 1L]] <- evaluated$run
        q2_rows[[length(q2_rows) + 1L]] <- evaluated$q2
        # Non-converged fits remain in the audit/Q2 tables but cannot influence
        # factor matching, K selection, or the selected reference model.
        if (evaluated$run$converged %in% TRUE) {
          snapshots_by_k[[k_name]][[run_name]] <- evaluated$snapshot
          paths_by_k[[k_name]][[run_name]] <- evaluated$paths
        }
      }
    }
  }
  candidate_runs <- do.call(rbind, run_rows)
  candidate_q2 <- if (length(q2_rows)) do.call(rbind, q2_rows) else data.frame()
  write_sensitivity_csv(candidate_runs, file.path(table_dir, "mofa_candidate_runs.csv"))
  if (nrow(candidate_q2)) {
    write_sensitivity_csv(candidate_q2, file.path(table_dir, "mofa_candidate_q2_by_view.csv"))
  }

  stability_by_k <- list()
  factor_stability_rows <- list()
  factor_match_rows <- list()
  for (number_factors in factor_counts) {
    k_name <- as.character(number_factors)
    if (!length(snapshots_by_k[[k_name]])) next
    stability <- assess_mofa_factor_stability(
      snapshots_by_k[[k_name]], correlation_threshold = stability_threshold
    )
    stability_by_k[[k_name]] <- stability
    stability$factor_summary$number_factors <- number_factors
    factor_stability_rows[[length(factor_stability_rows) + 1L]] <- stability$factor_summary
    stability$matches$number_factors <- number_factors
    factor_match_rows[[length(factor_match_rows) + 1L]] <- stability$matches
  }
  if (!length(stability_by_k)) stop("Every candidate MOFA fit failed.", call. = FALSE)
  factor_stability_grid <- do.call(rbind, factor_stability_rows)
  factor_matches_grid <- do.call(rbind, factor_match_rows)
  write_sensitivity_csv(
    factor_stability_grid, file.path(table_dir, "mofa_factor_stability_by_k.csv")
  )
  write_sensitivity_csv(
    factor_matches_grid, file.path(table_dir, "mofa_factor_matches_by_k.csv")
  )

  trajectory_rows <- list()
  available_k <- sort(as.integer(names(stability_by_k)))
  if (length(available_k) > 1L) {
    for (index in seq_len(length(available_k) - 1L)) {
      from_k <- available_k[index]
      to_k <- available_k[index + 1L]
      edges <- factor_similarity_edges(
        stability_by_k[[as.character(from_k)]]$reference_snapshot$scores,
        stability_by_k[[as.character(to_k)]]$reference_snapshot$scores,
        threshold = 0.60
      )
      if (nrow(edges)) {
        edges$from_k <- from_k
        edges$to_k <- to_k
        trajectory_rows[[length(trajectory_rows) + 1L]] <- edges
      }
    }
  }
  trajectories <- if (length(trajectory_rows)) do.call(rbind, trajectory_rows) else data.frame()
  if (nrow(trajectories)) {
    write_sensitivity_csv(trajectories, file.path(table_dir, "mofa_factor_trajectories_across_k.csv"))
  }

  k_summary <- summarise_mofa_k_candidates(
    candidate_runs, stability_by_k,
    stability_threshold = stability_threshold,
    recurrence_threshold = recurrence_threshold,
    active_view_threshold = active_threshold
  )
  selection <- select_mofa_k_one_se(
    k_summary,
    minimum_convergence_rate = minimum_convergence_rate,
    minimum_median_stability = stability_threshold,
    minimum_stable_variance_fraction = stable_variance_threshold,
    allow_relaxed = isTRUE(sensitivity_config_value(
      config, "sensitivity_allow_relaxed_selection", FALSE
    ))
  )
  if (selection$selection_tier == "one_se_relaxed_stability_flagged") {
    warning("No K passed every prespecified stability gate; selected K is flagged as relaxed.")
  }
  write_sensitivity_csv(selection$table, file.path(table_dir, "mofa_k_selection_summary.csv"))

  dpi <- as.integer(sensitivity_config_value(config, "raster_dpi", 400L))
  save_sensitivity_plot(
    plot_mofa_k_selection(selection), "06_mofa_k_one_se_selection", figure_dir, dpi, 9, 6
  )
  save_sensitivity_plot(
    plot_mofa_stability_grid(factor_stability_grid, stability_threshold),
    "07_mofa_factor_stability_by_k", figure_dir, dpi, 9, 6
  )

  # Refit the selected K without artificial missingness.  These full-data fits,
  # not the masked screening fits, supply the reported factor scores/loadings.
  selected_k <- selection$selected_k
  full_snapshots <- list()
  full_paths <- list()
  full_run_rows <- list()
  for (seed in seeds) {
    run_name <- paste0("seed_", seed)
    message("MOFA sensitivity final full-data fit: K=", selected_k, ", seed=", seed)
    fit <- tryCatch(
      fit_mofa_sensitivity_candidate(
        views, selected_k, seed, model_dir, "full", config,
        force_retrain = force_retrain, verbose = verbose
      ),
      error = function(error) error
    )
    if (inherits(fit, "error")) {
      warning("Final full-data seed ", seed, " failed: ", conditionMessage(fit))
      full_run_rows[[length(full_run_rows) + 1L]] <- failed_sensitivity_run(
        selected_k, seed, "full", model_dir, fit
      )
      next
    }
    training <- mofa_candidate_training_metrics(fit$model)
    snapshot <- extract_mofa_sensitivity_snapshot(fit$model, include_weights = TRUE)
    total_by_view <- stats::aggregate(value ~ view, snapshot$r2, sum)
    full_run_rows[[length(full_run_rows) + 1L]] <- data.frame(
      model_id = fit$paths$id, number_factors = selected_k, seed = seed,
      mask_id = "full", fit_succeeded = TRUE, cached = fit$cached,
      converged = training$converged,
      reached_iteration_cap = training$reached_iteration_cap,
      termination_reason = training$termination_reason,
      completed_iterations = training$completed_iterations,
      freq_elbo = training$freq_elbo,
      final_relative_elbo_change = training$final_relative_elbo_change,
      final_elbo = training$final_elbo,
      MOFA2_version = training$MOFA2_version,
      mofapy2_version = training$mofapy2_version,
      equal_view_q2 = NA_real_, equal_view_rmse = NA_real_,
      all_views_scorable = NA,
      equal_view_total_r2 = mean(total_by_view$value),
      model_path = fit$paths$hdf5, error = NA_character_, stringsAsFactors = FALSE
    )
    if (training$converged %in% TRUE) {
      full_snapshots[[run_name]] <- snapshot
      full_paths[[run_name]] <- fit$paths
    }
    rm(fit)
    invisible(gc())
  }
  final_runs <- do.call(rbind, full_run_rows)
  write_sensitivity_csv(final_runs, file.path(table_dir, "mofa_selected_k_full_data_runs.csv"))
  minimum_full_data_runs <- as.integer(sensitivity_config_value(
    config,
    "sensitivity_minimum_full_data_runs",
    ceiling(minimum_convergence_rate * length(seeds))
  ))
  minimum_full_data_runs <- max(2L, minimum_full_data_runs)
  if (length(full_snapshots) < minimum_full_data_runs) {
    stop(
      "Only ", length(full_snapshots), " selected-K full-data fits converged; ",
      minimum_full_data_runs, " are required for reproducible factor interpretation.",
      call. = FALSE
    )
  }

  final_stability <- assess_mofa_factor_stability(
    full_snapshots, correlation_threshold = stability_threshold,
    top_n = max(100L, as.integer(sensitivity_config_value(config, "top_features_per_view_factor", 20L)))
  )
  reference_run <- final_stability$reference_name
  reference_snapshot <- orient_mofa_snapshot(final_stability$reference_snapshot)
  aligned_full_snapshots <- align_full_mofa_snapshots(
    full_snapshots, final_stability, reference_snapshot
  )
  final_stability$factor_summary$number_factors <- selected_k
  write_sensitivity_csv(
    final_stability$factor_summary,
    file.path(table_dir, "mofa_selected_k_factor_stability.csv")
  )
  write_sensitivity_csv(
    final_stability$matches,
    file.path(table_dir, "mofa_selected_k_factor_matches.csv")
  )
  if (nrow(final_stability$loading_metrics)) {
    write_sensitivity_csv(
      final_stability$loading_metrics,
      file.path(table_dir, "mofa_selected_k_loading_stability.csv")
    )
  }

  sharedness <- compute_mofa_factor_sharedness(reference_snapshot$r2, active_threshold)
  factor_metrics <- merge(
    final_stability$factor_summary, sharedness, by = "factor", all = TRUE, sort = FALSE
  )
  hallmark <- list(
    results = data.frame(), replicate_results = data.frame(),
    recurrence = data.frame(), audit = data.frame()
  )
  if (!isTRUE(structural_only)) {
    if (is.null(hallmark_term2gene)) {
      if (!exists("get_hallmark_term2gene", mode = "function", inherits = TRUE)) {
        stop("Supply `hallmark_term2gene` or source R/07_enrichment.R.", call. = FALSE)
      }
      hallmark_source <- get_hallmark_term2gene()
      hallmark_term2gene <- hallmark_source$term2gene
      hallmark_database_version <- hallmark_source$db_version
    }
    hallmark_replicates <- annotate_mofa_snapshot_replicates_hallmark(
      aligned_full_snapshots, hallmark_term2gene,
      min_size = as.integer(sensitivity_config_value(config, "gsea_min_size", 10L)),
      max_size = as.integer(sensitivity_config_value(config, "gsea_max_size", 500L)),
      seed = as.integer(sensitivity_config_value(config, "random_seed", 1L)),
      database_version = hallmark_database_version
    )
    hallmark_fdr <- as.numeric(sensitivity_config_value(
      config, "sensitivity_hallmark_fdr", 0.05
    ))
    hallmark_recurrence_threshold <- as.numeric(sensitivity_config_value(
      config, "sensitivity_hallmark_recurrence_threshold", 0.60
    ))
    hallmark$replicate_results <- hallmark_replicates$results
    hallmark$audit <- hallmark_replicates$audit
    hallmark$results <- hallmark$replicate_results[
      hallmark$replicate_results$run == reference_run, , drop = FALSE
    ]
    hallmark$recurrence <- summarise_hallmark_recurrence(
      hallmark$replicate_results,
      expected_runs = length(aligned_full_snapshots),
      fdr_threshold = hallmark_fdr,
      recurrence_threshold = hallmark_recurrence_threshold
    )
    if (!nrow(hallmark$replicate_results) && isTRUE(sensitivity_config_value(
      config, "sensitivity_require_hallmark", TRUE
    ))) {
      stop(
        "Hallmark annotation returned no testable factor-pathway results; ",
        "use structural-only mode only if an enrichment-free sensitivity run is intended.",
        call. = FALSE
      )
    }
    if (nrow(hallmark$replicate_results)) {
      write_sensitivity_csv(
        hallmark$replicate_results,
        file.path(table_dir, "mofa_hallmark_all_factors_all_full_data_seeds.csv")
      )
    }
    if (nrow(hallmark$results)) {
      write_sensitivity_csv(
        hallmark$results,
        file.path(table_dir, "mofa_hallmark_all_selected_model_factors.csv")
      )
    }
    if (nrow(hallmark$recurrence)) {
      write_sensitivity_csv(
        hallmark$recurrence,
        file.path(table_dir, "mofa_hallmark_directional_recurrence.csv")
      )
    }
    write_sensitivity_csv(
      hallmark$audit, file.path(table_dir, "mofa_hallmark_all_factor_input_audit.csv")
    )
  }

  component_weights <- c(
    stability = as.numeric(sensitivity_config_value(config, "sensitivity_score_weight_stability", 0.25)),
    variance = as.numeric(sensitivity_config_value(config, "sensitivity_score_weight_variance", 0.20)),
    sharedness = as.numeric(sensitivity_config_value(config, "sensitivity_score_weight_sharedness", 0.15)),
    biology = as.numeric(sensitivity_config_value(config, "sensitivity_score_weight_biology", 0.25)),
    loading = as.numeric(sensitivity_config_value(config, "sensitivity_score_weight_loading", 0.15))
  )
  interpretability <- rank_mofa_factor_interpretability(
    factor_metrics, reference_snapshot$weights,
    hallmark_results = hallmark$results,
    hallmark_recurrence = hallmark$recurrence,
    minimum_mean_r2 = active_threshold,
    minimum_stability = stability_threshold,
    minimum_recurrence = recurrence_threshold,
    hallmark_fdr = as.numeric(sensitivity_config_value(
      config, "sensitivity_hallmark_fdr", 0.05
    )),
    require_hallmark_support = !isTRUE(structural_only) && isTRUE(
      sensitivity_config_value(config, "sensitivity_require_hallmark_support", TRUE)
    ),
    component_weights = component_weights
  )
  write_sensitivity_csv(
    interpretability, file.path(table_dir, "mofa_factor_interpretability_evidence.csv")
  )
  r2_output <- reference_snapshot$r2
  r2_output$selected_k <- selected_k
  r2_output$reference_run <- reference_run
  write_sensitivity_csv(r2_output, file.path(table_dir, "mofa_selected_k_r2_by_factor_and_view.csv"))
  scores_output <- data.frame(
    patient_id = rownames(reference_snapshot$scores),
    reference_snapshot$scores,
    check.names = FALSE, stringsAsFactors = FALSE
  )
  write_sensitivity_csv(scores_output, file.path(table_dir, "mofa_selected_k_factor_scores.csv"))
  orientation <- data.frame(
    factor = names(reference_snapshot$orientation_sign),
    orientation_multiplier = as.numeric(reference_snapshot$orientation_sign),
    anchor_rule = "largest-absolute mRNA loading is positive",
    stringsAsFactors = FALSE
  )
  write_sensitivity_csv(orientation, file.path(table_dir, "mofa_factor_orientation.csv"))
  top_loadings <- extract_sensitivity_top_loadings(
    reference_snapshot$weights,
    as.integer(sensitivity_config_value(config, "top_features_per_view_factor", 20L))
  )
  write_sensitivity_csv(
    top_loadings, file.path(table_dir, "mofa_top_loadings_all_selected_model_factors.csv")
  )

  reference_paths <- full_paths[[reference_run]]
  structural_candidates <- which(interpretability$structurally_preferred)
  biological_candidates <- which(interpretability$selected_for_biological_followup)
  structural_index <- if (length(structural_candidates)) structural_candidates[1L] else NA_integer_
  biological_index <- if (length(biological_candidates)) biological_candidates[1L] else NA_integer_
  selection_manifest <- data.frame(
    selected_k = selected_k,
    selection_tier = selection$selection_tier,
    best_predictive_k = selection$best_predictive_k,
    one_se_cutoff = selection$one_se_cutoff,
    reference_run = reference_run,
    reference_model_hdf5 = reference_paths$hdf5,
    discovery_samples = ncol(views[[1L]]),
    converged_full_data_runs = length(full_snapshots),
    required_full_data_runs = minimum_full_data_runs,
    structurally_preferred_factor = if (is.finite(structural_index)) {
      interpretability$factor[structural_index]
    } else NA_character_,
    biological_followup_factor = if (is.finite(biological_index)) {
      interpretability$factor[biological_index]
    } else NA_character_,
    biological_followup_hallmark_supported = if (is.finite(biological_index)) {
      interpretability$hallmark_supported[biological_index]
    } else FALSE,
    biological_evidence_status = if (is.finite(biological_index)) {
      "directionally_recurrent_global_FDR_Hallmark_support"
    } else if (isTRUE(structural_only)) {
      "not_assessed_structural_only"
    } else {
      "no_factor_met_recurrent_Hallmark_support_gate"
    },
    mofapy2_version = mofapy2_backend_version(),
    survival_availability_used_to_define_discovery_cohort = FALSE,
    survival_used_for_model_selection = FALSE,
    survival_used_for_factor_ranking = FALSE,
    stringsAsFactors = FALSE
  )
  write_sensitivity_csv(selection_manifest, file.path(table_dir, "mofa_sensitivity_decision_manifest.csv"))

  save_sensitivity_plot(
    plot_selected_mofa_r2(reference_snapshot$r2, interpretability),
    "08_mofa_selected_k_r2", figure_dir, dpi, 10, 6
  )
  save_sensitivity_plot(
    plot_mofa_interpretability_components(interpretability),
    "09_mofa_factor_interpretability", figure_dir, dpi, 10, 7
  )
  hallmark_plot <- plot_all_factor_hallmark(
    hallmark$results,
    as.integer(sensitivity_config_value(config, "gsea_show_pathways", 15L))
  )
  if (!is.null(hallmark_plot)) {
    save_sensitivity_plot(
      hallmark_plot, "10_mofa_hallmark_all_factors", figure_dir, dpi, 10, 8
    )
  }

  selected_model <- MOFA2::load_model(reference_paths$hdf5)
  invisible(list(
    selected_k = selected_k,
    selection = selection,
    candidate_runs = candidate_runs,
    candidate_q2 = candidate_q2,
    stability_by_k = stability_by_k,
    factor_trajectories = trajectories,
    selected_model = selected_model,
    selected_model_paths = reference_paths,
    final_stability = final_stability,
    aligned_full_snapshots = aligned_full_snapshots,
    oriented_reference_snapshot = reference_snapshot,
    interpretability = interpretability,
    hallmark = hallmark,
    top_loadings = top_loadings,
    decision_manifest = selection_manifest
  ))
}
