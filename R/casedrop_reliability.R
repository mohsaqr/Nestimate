# ---- Edge-weight case-dropping stability --------------------------------
# Mirrors centrality_stability() but the stability target is the vector of
# edge weights (flattened adjacency) rather than per-node centralities.
# Answers: "How many cases can be dropped before the full set of edge
# weights loses rank correlation with the original?"

#' Estimate the case-dropping stability of edge weights
#'
#' @description
#' `casedrop_reliability()` measures how stable a network's edge weights stay
#' when cases are dropped. It re-estimates the network on random subsets that
#' drop each proportion in `drop_prop` of the cases. Each subset's edge vector
#' is compared with the original edge vector.
#'
#' The function reports a CS-coefficient for the edge weights. This is the
#' largest proportion of cases that can be dropped while the correlation
#' between original and re-estimated weights stays at or above `threshold` in
#' at least `certainty` of iterations (Epskamp, Borsboom, & Fried, 2018). It
#' also records the mean, median, and largest absolute change in edge weights.
#'
#' Cases are sequences for a transition network and rows of the data for other
#' networks. For a [build_mcml()] result built from an edge list, each row of
#' the data is one transition, so dropping cases drops edges. The function
#' accepts a single network, a grouped network, or a [build_mcml()] result, and
#' evaluates each network in turn.
#'
#' This check complements [centrality_stability()]. That function tests whether
#' centrality rankings hold up, whereas `casedrop_reliability()` tests the
#' edge-weight structure itself. Because the CS-coefficient can only be one of
#' the values in `drop_prop`, and smaller proportions need not pass, inspect
#' the correlation across the full grid with `summary()` and `plot()`. A high
#' correlation can still hide a large shift in a few edges, which `max_abs_dev`
#' reveals. Case-dropping shows that estimates do not rest on a few cases, but
#' it does not give an interval for a single edge; use [bootstrap_network()]
#' for that.
#'
#' @details
#' For each proportion `p` in `drop_prop`, the function draws `iter` subsets of
#' size `n_cases - floor(n_cases * p)` without replacement. Each subset
#' re-estimates the network using the input's method, scaling, and threshold,
#' then compares the selected cells against the original weight matrix.
#'
#' Transition networks precompute per-sequence counts once and sum them over
#' each subset. Other networks re-estimate from the subset of rows. If
#' re-estimation fails or drops a state label, that iteration records `NA` and
#' counts as below `threshold`. A warning gives the number of such iterations.
#'
#' With `target = "auto"`, unscaled and unthresholded transition networks
#' compare only non-zero original cells. Absent transitions cannot appear in a
#' subset, so shared zeros would inflate correlations. Association networks and
#' scaled or thresholded networks compare all non-missing cells because
#' dropping cases can turn a zero into a non-zero weight; set
#' `target = "existing"` to restrict them.
#'
#' ## Nested data and actor
#'
#' Random case-dropping treats cases as independent. When sequences are nested
#' within actors, the remaining sequences of an actor stand in for the dropped
#' ones, and the CS-coefficient overstates the stability. Supplying `actor`
#' drops all sequences of a selected actor together, matching
#' `tna::estimate_cs(actor = )`. With one sequence per actor, results match
#' `actor = NULL`.
#'
#' @param x The network to assess, or a result object for `print()` and
#'   `plot()`. For `casedrop_reliability()`, supply a network that carries its
#'   data, a grouped network, or a [build_mcml()] result (whose macro network and
#'   cluster networks are assessed one by one). A `tna` or `group_tna` model is
#'   rebuilt from its sequences first; see [as_netobject()]. Networks without
#'   data, single-sequence or one-hot inputs without an actor or session, and
#'   latency networks are not accepted. Neither are networks built with `level`,
#'   `actor_weight`, or `scaling_scope = "all"`, nor [build_mcml()] results that
#'   combine transitions by anything other than their sum.
#' @param iter The number of random subsets drawn for each drop proportion. It
#'   must be at least `2`, and the default is `1000`. Changing it alters the
#'   Monte Carlo precision of the summaries and CS-coefficient.
#' @param drop_prop The proportions of cases to drop, each strictly between `0`
#'   and `1`, in any order. The default is `seq(0.1, 0.9, by = 0.1)`. A
#'   proportion that drops zero cases (`floor(n_cases * p) == 0`) is skipped with
#'   a warning, leaves its metrics as `NA`, and counts as not passing. For
#'   `summary()` on a group result, this is the single proportion to report, and
#'   it must match one in the object's grid; the default is `NULL`, which selects
#'   the middle proportion of the grid (the lower of the two middle ones for an
#'   even number).
#' @param threshold The lowest correlation between original and re-estimated
#'   edge weights for an iteration to count as stable. It must lie between `0`
#'   and `1`, with default `0.7`. Raising it makes the CS-coefficient stricter.
#' @param certainty The share of all iterations at a proportion that must reach
#'   `threshold` to pass. It must lie between `0` and `1`, with default `0.95`.
#'   Iterations with undefined correlations or failed re-estimations count as not
#'   reaching `threshold`.
#' @param method The correlation used to compare edge vectors. `"spearman"`
#'   (default) compares ranks and resists large weight-scale differences;
#'   `"pearson"` compares magnitudes; `"kendall"` computes Kendall's tau.
#' @param include_diag Controls whether diagonal cells (self-loops) are
#'   included in the compared edge vector. The default is `FALSE`. Setting it to
#'   `TRUE` adds self-loop weights to the comparison.
#' @param seed A single numeric seed that makes subset draws reproducible
#'   without altering the session's random stream. The default is `NULL`. For
#'   grouped input and [build_mcml()] results, every network starts from the same
#'   seed.
#' @param target Controls which matrix cells are compared, alongside
#'   `include_diag`. `"auto"` (default) uses `"existing"` for unscaled,
#'   unthresholded transition networks and `"all"` otherwise. `"existing"` keeps
#'   only cells that are non-zero in the original network; `"all"` keeps every
#'   non-missing cell, including zeros so newly appearing edges count.
#' @param actor Name of the column identifying the actor of each sequence, as
#'   in [bootstrap_network()]. It is looked up in the metadata of the network or
#'   in its wide sequence data, and it must be complete. Several names, outermost
#'   first, are nested levels, of which the outermost is dropped. The argument is
#'   available for transition networks (`relative`, `frequency`,
#'   `co_occurrence`), and whole actors are then dropped together; see Nested
#'   data and actor. The default is `NULL`, which drops individual sequences.
#' @param digits Number of decimal places shown in the metric table printed for
#'   a single result. The default is `3`.
#' @param ... Extra arguments passed to `print()`, `summary()`, or `plot()`,
#'   which are ignored.
#' @param object A result returned by `casedrop_reliability()`, passed to
#'   `summary()`.
#' @param combined Controls layout in `plot()` for a single result. `TRUE`
#'   (default) draws a four-panel faceted plot; `FALSE` returns a named list of
#'   four single-panel plots invisibly.
#' @param metric The metric drawn by `plot()` for a group result. Choose from
#'   `"correlation"` (default), `"mean_abs_dev"`, `"median_abs_dev"`, or
#'   `"max_abs_dev"`.
#' @return
#' A result object for a single network, or a named list with one result per
#' network for a grouped network or a [build_mcml()] result. Printing a single
#' result returns it invisibly after showing the CS-coefficient and mean plus
#' or minus SD tables; `summary()` returns its `summary` data frame; `plot()`
#' returns a `ggplot` (or an invisible list of four plots when
#' `combined = FALSE`) that shows the mean across iterations as a line with a
#' band of plus and minus one standard deviation. For a group, `print()` shows
#' a table of `n_cases`, `n_edges`, and `CS`; `summary()` returns a data frame
#' with one row per network, `n_edges`, and the columns `cor`, `mean_abs_dev`,
#' `median_abs_dev`, and `max_abs_dev`, each written as `"mean +/- sd"` at the
#' selected proportion; `plot()` draws one curve and band per network for the
#' chosen metric.
#'
#' Single results contain these fields:
#'
#' * `cs`: Largest `drop_prop` passing `threshold` in at least `certainty` of
#'   iterations, `0` if none pass, or `NA` when the original edge weights are
#'   constant up to rounding error.
#' * `summary`: Data frame with one row per metric and drop proportion,
#'   containing `metric`, `drop_prop`, `mean`, `sd`, `median`, `mad`, `q025`,
#'   and `q975` of the metric over the iterations.
#' * `metrics`: Named list of four matrices (`mean_abs_dev`, `median_abs_dev`,
#'   `correlation`, `max_abs_dev`), each with `iter` rows and
#'   `length(drop_prop)` columns.
#' * `correlations`: Same matrix as `metrics$correlation`.
#' * `drop_prop`, `threshold`, `certainty`, `iter`, `method`, `include_diag`:
#'   The settings used for the run.
#' * `n_cases`: Number of cases resampled from: sequences for a transition
#'   network (actors when `actor` is set), and rows of the data otherwise.
#' * `actor`: Included only when `actor` is supplied, holding the actor column
#'   specification.
#' * `n_edges`: Number of cells compared under `target` and `include_diag`.
#'
#' The resolved `target` is stored as the `target` attribute. When original
#' edge weights have zero variance, a warning is emitted and `cs`, summary
#' statistics, and metric matrices are `NA`. On correlation plots, a dashed
#' line marks `threshold`. Undefined results draw an explanatory panel for
#' single objects and are omitted and named in the caption for groups.
#' @references
#' Epskamp, S., Borsboom, D., & Fried, E. I. (2018). Estimating psychological
#' networks and their accuracy: A tutorial paper. _Behavior Research Methods_
#' 50(1), 195-212. \doi{10.3758/s13428-017-0862-1}
#' @seealso
#' [centrality_stability()], [bootstrap_network()].
#' @examples
#' set.seed(1)
#' seqs <- data.frame(
#'   V1 = sample(LETTERS[1:4], 30, TRUE),
#'   V2 = sample(LETTERS[1:4], 30, TRUE),
#'   V3 = sample(LETTERS[1:4], 30, TRUE)
#' )
#' net <- build_network(seqs, method = "relative")
#' es  <- casedrop_reliability(net, iter = 20, drop_prop = c(0.1, 0.3, 0.5),
#'                       seed = 1)
#' print(es)
#'
#' @export
casedrop_reliability <- function(x,
                           iter        = 1000L,
                           drop_prop   = seq(0.1, 0.9, by = 0.1),
                           threshold   = 0.7,
                           certainty   = 0.95,
                           method      = c("spearman", "pearson", "kendall"),
                           include_diag = FALSE,
                           seed        = NULL,
                           target      = c("auto", "existing", "all"),
                           actor       = NULL) {
  # a tna model or group_tna is rebuilt as a Nestimate network (R/tna_input.R)
  x <- .tna_input(x, "casedrop_reliability()", need_data = TRUE,
                  actor = actor)
  .stop_latency_resampling(list(x), "casedrop_reliability()")
  .refuse_shaped_network(x, "casedrop_reliability()")
  .stop_multilevel_resampling(list(x), "casedrop_reliability()")
  target <- match.arg(target)
  .check_permutation_block(actor, paired = FALSE)

  # ---- Dispatch for mcml / group inputs ----
  if (inherits(x, "mcml")) x <- as_tna(x)
  if (inherits(x, "netobject_group")) {
    .stop_single_unit_group(x)
    out <- lapply(x, function(net) {
      casedrop_reliability(net, iter = iter, drop_prop = drop_prop,
                     threshold = threshold, certainty = certainty,
                     method = method, include_diag = include_diag,
                     seed = seed, target = target, actor = actor)
    })
    class(out) <- c("net_casedrop_reliability_group", "list")
    return(out)
  }
  if (inherits(x, "cograph_network") && !inherits(x, "netobject")) {
    x <- .as_netobject(x)
  }
  if (!inherits(x, "netobject")) {
    stop(errorCondition(
      paste0(
        "'x' must be a netobject from build_network() (or an mcml / ",
        "netobject_group that contains one)."),
      class = "nestimate_bad_input", call = NULL))
  }
  if (is.null(x$data)) {
    stop(errorCondition(
      "netobject does not contain $data. Rebuild with build_network().",
      class = "nestimate_bad_input", call = NULL))
  }
  .stop_single_unit(x)

  # ---- Input validation ----
  .assert(
    is.numeric(iter), length(iter) == 1L, iter >= 2,
    is.numeric(drop_prop), all(drop_prop > 0), all(drop_prop < 1),
    is.numeric(threshold), length(threshold) == 1L,
    threshold >= 0, threshold <= 1,
    is.numeric(certainty), length(certainty) == 1L,
    certainty >= 0, certainty <= 1,
    is.logical(include_diag), length(include_diag) == 1L
  )
  iter <- as.integer(iter)
  method <- match.arg(method)
  if (!is.null(seed)) {
    .assert(is.numeric(seed), length(seed) == 1L)
    .local_seed(seed)
  }

  # ---- Resolve estimator + reuse bootstrap precompute for transition methods ----
  net_method <- .resampling_method(.resolve_method_alias(x$method), x$params)
  # The scaling domain is the network's own: a wtna network resampled as
  # counts still scales its non-zero cells only, as build_network() did
  zeros_scaled <- .scaling_includes_zeros(.resolve_method_alias(x$method))
  states     <- x$nodes$label
  n_states   <- length(states)
  is_transition <- net_method %in% c("relative", "frequency", "co_occurrence")
  is_relative   <- .counts_are_relative(net_method, x$params)
  scaling <- x$scaling
  thresh  <- x$threshold
  if (!is_transition) .stop_block_unsupported(actor, net_method)

  # Original edge vector (flattened)
  idx_mask <- if (include_diag) {
    matrix(TRUE, n_states, n_states)
  } else {
    diag_mask <- matrix(TRUE, n_states, n_states)
    diag(diag_mask) <- FALSE
    diag_mask
  }
  if (target == "auto") {
    target <- if (is_transition && is.null(scaling) && isTRUE(thresh == 0)) {
      "existing"
    } else {
      "all"
    }
  }
  idx_mask <- idx_mask & !is.na(x$weights)
  if (target == "existing") idx_mask <- idx_mask & x$weights != 0
  orig_edges <- as.vector(x$weights[idx_mask])
  # A layer combined by a mean, maximum, density, ... is refused by
  # .precompute_per_sequence() below; refused here first, so a layer whose
  # combined weights happen to be constant (a mean of ones) is not answered
  # "CS undefined" instead.
  aggregation <- .param_get(x$params, "aggregation", "sum")
  if (is_transition && !identical(aggregation, "sum")) {
    stop(errorCondition(sprintf(paste0(
      "This network combines its transitions by method = \"%s\", so its ",
      "weights are not counts; of the resampling verbs only ",
      "bootstrap_network() reads it. Build the mcml with method = \"sum\" ",
      "for the others."), aggregation),
      class = "nestimate_bad_input", call = NULL))
  }
  if (.is_constant_vector(orig_edges)) {
    warning(warningCondition(
      "Original edge vector has zero variance; CS undefined.",
      class = "nestimate_constant_measure", call = NULL))
    empty <- matrix(NA_real_, iter, length(drop_prop),
                    dimnames = list(NULL, paste0("p", drop_prop)))
    metrics <- list(mean_abs_dev = empty, median_abs_dev = empty,
                    correlation = empty,  max_abs_dev = empty)
    result <- list(
      cs            = NA_real_,
      # Same columns as a defined result, so print/summary/plot still work
      summary       = .casedrop_summary(metrics, drop_prop),
      metrics       = metrics,
      correlations  = empty,
      drop_prop     = drop_prop,
      threshold     = threshold,
      certainty     = certainty,
      iter          = iter,
      method        = method,
      include_diag  = include_diag,
      n_cases       = nrow(x$data),
      n_edges       = length(orig_edges)
    )
    class(result) <- "net_casedrop_reliability"
    attr(result, "target") <- target
    return(result)
  }

  # ---- Build-matrix closure: transition fast path or association slow path ----
  if (is_transition) {
    transition_data <- .resampling_transition_data(x$data, x$metadata, x$params)
    # with `actor`, one row per actor: whole actors are dropped
    trans_2d <- .actor_count_units(
      x, .precompute_per_sequence(transition_data, net_method, x$params,
                                  states), actor)
    n_cases  <- nrow(trans_2d)

    build_matrix <- function(idx) {
      counts <- colSums(trans_2d[idx, , drop = FALSE])
      mat <- matrix(counts, n_states, n_states, byrow = TRUE)
      if (is_relative) {
        rs <- rowSums(mat)
        nz <- rs > 0
        mat[nz, ] <- mat[nz, ] / rs[nz]
      }
      if (!is.null(scaling)) {
        mat <- .apply_scaling(mat, scaling,
                              include_zeros = zeros_scaled)
      }
      if (thresh > 0) mat[abs(mat) < thresh] <- 0
      mat
    }
  } else {
    data      <- x$data
    n_cases   <- nrow(data)
    estimator <- get_estimator(net_method)
    params    <- x$params
    level     <- x$level
    id_col    <- .param_get(x$params, "id") %||%
      .param_get(x$params, "id_col")

    build_matrix <- function(idx) {
      sub <- data[idx, , drop = FALSE]
      if (!is.null(level) && !is.null(id_col) && !estimator$directed) {
        sub <- tryCatch(
          .decompose_multilevel(sub, id_col = id_col, level = level),
          error = function(e) NULL
        )
        if (is.null(sub)) return(NULL)
      }
      est <- tryCatch(
        do.call(estimator$fn, c(list(data = sub), params)),
        error = function(e) NULL
      )
      if (is.null(est)) return(NULL)
      # a state lost to the subset (a column constant in it) leaves no network
      # to compare: an unbuilt draw, which counts as below the threshold
      if (!all(states %in% rownames(est$matrix))) return(NULL)
      mat <- est$matrix[states, states]
      if (!is.null(scaling)) {
        mat <- .apply_scaling(mat, scaling,
                              include_zeros = zeros_scaled)
      }
      if (thresh > 0) mat[abs(mat) < thresh] <- 0
      mat
    }
  }

  # ---- Main case-dropping loop ----
  n_prop <- length(drop_prop)
  # Per-iteration, per-drop_prop storage for the four model-level metrics
  metric_names <- c("mean_abs_dev", "median_abs_dev", "correlation",
                    "max_abs_dev")
  metrics <- lapply(metric_names, function(nm) {
    matrix(NA_real_, nrow = iter, ncol = n_prop,
           dimnames = list(NULL, paste0("p", drop_prop)))
  })
  names(metrics) <- metric_names

  case_seq <- seq_len(n_cases)
  n_failed <- 0L
  n_tried <- 0L
  # A proportion too small to drop one whole case is not run: its metrics
  # stay NA and it counts as not passing, which is said rather than left to
  # be found in the table.
  not_run <- drop_prop[floor(n_cases * drop_prop) == 0L]
  if (length(not_run) > 0L) {
    warning(warningCondition(sprintf(paste0(
      "casedrop_reliability(): drop_prop = %s drops no case out of %d, so ",
      "it was not run; its metrics are NA and it counts as not passing."),
      paste(not_run, collapse = ", "), n_cases),
      class = "nestimate_drop_prop_skipped", call = NULL))
  }
  # Loops kept on purpose: the proportions and iterations draw from one
  # random stream in order and fill pre-allocated matrices in place.
  for (p_idx in seq_len(n_prop)) {
    n_drop <- floor(n_cases * drop_prop[p_idx])
    if (n_drop == 0L || n_drop >= n_cases) next
    keep_n <- n_cases - n_drop

    cor_metric <- match.arg(method, c("pearson", "spearman", "kendall"))
    for (it in seq_len(iter)) {
      idx <- sample(case_seq, keep_n, replace = FALSE)
      mat <- build_matrix(idx)
      n_tried <- n_tried + 1L
      if (is.null(mat)) {
        n_failed <- n_failed + 1L
        next
      }
      sub_edges <- as.vector(mat[idx_mask])
      sim <- .network_similarity(orig_edges, sub_edges,
                                 metrics = c("mean_abs_diff",
                                             "median_abs_diff",
                                             cor_metric,
                                             "max_abs_diff"))
      metrics$mean_abs_dev  [it, p_idx] <- sim[["mean_abs_diff"]]
      metrics$median_abs_dev[it, p_idx] <- sim[["median_abs_diff"]]
      metrics$correlation   [it, p_idx] <- sim[[cor_metric]]
      metrics$max_abs_dev   [it, p_idx] <- sim[["max_abs_diff"]]
    }
  }

  .warn_failed_resamples(n_failed, n_tried, "casedrop_reliability()",
                         below_threshold = TRUE)

  # ---- Per-drop-proportion summary across iterations ----
  summary_df <- .casedrop_summary(metrics, drop_prop)

  # ---- CS-coefficient: max drop_prop where corr certainty-fraction >= threshold ----
  cs <- .calculate_cs(metrics$correlation, threshold, certainty, drop_prop)

  result <- list(
    cs            = cs,
    summary       = summary_df,
    metrics       = metrics,
    correlations  = metrics$correlation,
    drop_prop     = drop_prop,
    threshold     = threshold,
    certainty     = certainty,
    iter          = iter,
    method        = method,
    include_diag  = include_diag,
    n_cases       = n_cases,
    n_edges       = length(orig_edges)
  )
  if (!is.null(actor)) result$actor <- actor
  structure(result, class = "net_casedrop_reliability", target = target)
}

# One row per metric and drop proportion. Failed resamples are NA in
# `metrics` and are left out; a proportion without any value (for example
# when the CS-coefficient is undefined) gets NA statistics.
#' @noRd
.casedrop_summary <- function(metrics, drop_prop) {
  rows <- lapply(names(metrics), function(nm) {
    m <- metrics[[nm]]
    means <- colMeans(m, na.rm = TRUE)
    means[is.nan(means)] <- NA_real_
    data.frame(
      metric    = nm,
      drop_prop = drop_prop,
      mean      = means,
      sd        = apply(m, 2L, stats::sd,       na.rm = TRUE),
      median    = apply(m, 2L, stats::median,   na.rm = TRUE),
      mad       = apply(m, 2L, stats::mad,      na.rm = TRUE),
      q025      = apply(m, 2L, stats::quantile,
                        probs = 0.025, na.rm = TRUE),
      q975      = apply(m, 2L, stats::quantile,
                        probs = 0.975, na.rm = TRUE),
      stringsAsFactors = FALSE,
      row.names = NULL
    )
  })
  do.call(rbind, rows)
}

#' @rdname casedrop_reliability
#' @export
print.net_casedrop_reliability <- function(x, digits = 3, ...) {
  cat(sprintf("Edge-weight Case-dropping Stability\n"))
  cat(sprintf("  Cases (resampled)     : %d%s\n", x$n_cases,
              if (is.null(x$actor)) "" else
                sprintf(" actors (%s)", x$actor[[1L]])))
  cat(sprintf("  Edges assessed        : %d%s\n", x$n_edges,
              if (!x$include_diag) " (diagonal excluded)" else ""))
  cat(sprintf("  Iterations / prop     : %d\n", x$iter))
  cat(sprintf("  Correlation method    : %s\n", x$method))
  cat(sprintf("  CS-coefficient (r)    : %.2f  (threshold=%.2f, certainty=%.2f)\n",
              x$cs, x$threshold, x$certainty))
  cat("\nModel-level reliability across iterations (mean +/- sd per drop):\n")
  # Pivot summary into a compact matrix for display
  props  <- x$drop_prop
  fmt <- function(v) formatC(v, digits = digits, format = "f", flag = " ")
  show <- function(metric_name, display) {
    rows <- x$summary[x$summary$metric == metric_name, ]
    cat(sprintf("  %-14s ", display))
    cat(paste(sprintf("%s+-%s",
                      fmt(rows$mean), fmt(rows$sd)),
              collapse = "  "))
    cat("\n")
  }
  cat(sprintf("  %-14s %s\n", "drop_prop",
              paste(sprintf("%-11s", sprintf("p=%.1f", props)),
                    collapse = "  ")))
  show("mean_abs_dev",   "mean|diff|")
  show("median_abs_dev", "median|diff|")
  show("correlation",    "cor")
  show("max_abs_dev",    "max|diff|")
  invisible(x)
}

#' @rdname casedrop_reliability
#' @export
summary.net_casedrop_reliability <- function(object, ...) {
  object$summary
}

#' @rdname casedrop_reliability
#' @export
print.net_casedrop_reliability_group <- function(x, ...) {
  cs        <- vapply(x, function(e) e$cs,       numeric(1))
  n_edges   <- vapply(x, function(e) e$n_edges,  integer(1))
  n_cases   <- vapply(x, function(e) e$n_cases,  integer(1))
  out <- data.frame(
    n_cases = n_cases,
    n_edges = n_edges,
    CS      = round(cs, 2),
    row.names = names(x)
  )
  cat(sprintf("Edge-weight Case-dropping Stability (%d networks, threshold = %.2f)\n",
              length(x), x[[1]]$threshold))
  print(out)
  invisible(x)
}

#' @rdname casedrop_reliability
#' @export
summary.net_casedrop_reliability_group <- function(object,
                                                   drop_prop = NULL, ...) {
  grid <- sort(object[[1L]]$drop_prop)
  if (is.null(drop_prop)) {
    # Default to the object's actual middle grid point (no assumed 0.7).
    drop_prop <- grid[ceiling(length(grid) / 2)]
  }
  .assert(is.numeric(drop_prop), length(drop_prop) == 1L)
  if (!any(abs(grid - drop_prop) < 1e-9)) {
    stop(errorCondition(
      paste0(
        "drop_prop = ",
        drop_prop,
        " is not in the object's grid. ",
        "Available proportions: ",
        paste(grid, collapse = ", ")),
      class = "nestimate_bad_input", call = NULL))
  }
  fmt <- function(m, s) sprintf("%.3f +/- %.3f", m, s)
  one_row <- function(e) {
    s <- e$summary
    r <- s[abs(s$drop_prop - drop_prop) < 1e-9, , drop = FALSE]
    stats::setNames(
      list(fmt(r$mean[r$metric == "correlation"],    r$sd[r$metric == "correlation"]),
           fmt(r$mean[r$metric == "mean_abs_dev"],   r$sd[r$metric == "mean_abs_dev"]),
           fmt(r$mean[r$metric == "median_abs_dev"], r$sd[r$metric == "median_abs_dev"]),
           fmt(r$mean[r$metric == "max_abs_dev"],    r$sd[r$metric == "max_abs_dev"])),
      c("cor", "mean_abs_dev", "median_abs_dev", "max_abs_dev")
    )
  }
  rows <- lapply(object, one_row)
  out  <- do.call(rbind.data.frame, rows)
  out  <- cbind(
    n_edges = vapply(object, function(e) e$n_edges, integer(1)),
    out
  )
  rownames(out) <- names(object)
  structure(out, class = c("summary.net_casedrop_reliability_group", "data.frame"),
            drop_prop = drop_prop)
}

#' @rdname casedrop_reliability
#' @export
print.summary.net_casedrop_reliability_group <- function(x, ...) {
  cat(sprintf("Edge-weight reliability at drop = %.2f (mean +/- sd over iterations)\n",
              attr(x, "drop_prop")))
  print.data.frame(x)
  invisible(x)
}

#' @rdname casedrop_reliability
#' @export
plot.net_casedrop_reliability <- function(x, combined = TRUE, ...) {
  .assert(is.logical(combined), length(combined) == 1L, !is.na(combined))
  df <- x$summary
  df$metric <- factor(df$metric,
                      levels = c("correlation", "mean_abs_dev",
                                 "median_abs_dev", "max_abs_dev"),
                      labels = c("Correlation",
                                 "Mean |diff|",
                                 "Median |diff| (MAD)",
                                 "Max |diff|"))

  base_p <- function(d, ttl, sub_title, hline_df) {
    p <- ggplot2::ggplot(d,
                          ggplot2::aes(x = .data$drop_prop,
                                       y = .data$mean)) +
      ggplot2::geom_ribbon(
        ggplot2::aes(ymin = .data$mean - .data$sd,
                     ymax = .data$mean + .data$sd),
        fill = "#2196F3", alpha = 0.2
      ) +
      ggplot2::geom_line(color = "#0D47A1", linewidth = 0.8) +
      ggplot2::geom_point(color = "#0D47A1", size = 1.5) +
      ggplot2::labs(
        x = "Proportion of cases dropped",
        y = "Mean \u00b1 SD across iterations",
        title = ttl,
        subtitle = sub_title
      ) +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(
        plot.title    = ggplot2::element_text(face = "bold"),
        plot.subtitle = ggplot2::element_text(color = "grey40"),
        strip.text    = ggplot2::element_text(face = "bold")
      )
    if (NROW(hline_df) > 0L) {
      p <- p + ggplot2::geom_hline(
        data = hline_df,
        ggplot2::aes(yintercept = .data$yint),
        linetype = "dashed", color = "grey40"
      )
    }
    p
  }

  ttl <- sprintf("Edge-weight reliability (CS = %.2f, %d iter, %d edges)",
                 x$cs, x$iter, x$n_edges)
  sub_title <- sprintf("Case-dropping on %d cases, %s correlation",
                       x$n_cases, x$method)
  if (!any(is.finite(df$mean))) {
    # Nothing to draw: say why instead of an empty or failing panel
    return(.casedrop_undefined_plot(ttl))
  }

  if (!combined) {
    levs <- levels(df$metric)
    plots <- lapply(levs, function(lv) {
      sub <- df[df$metric == lv, , drop = FALSE]
      hline <- if (lv == "Correlation")
        data.frame(yint = x$threshold) else data.frame()
      base_p(sub, sprintf("%s -- %s", ttl, lv), sub_title, hline)
    })
    names(plots) <- levs
    return(invisible(plots))
  }

  hline_df <- data.frame(
    metric = factor("Correlation", levels = levels(df$metric)),
    yint = x$threshold
  )
  base_p(df, ttl, sub_title, hline_df) +
    ggplot2::facet_wrap(~ .data$metric, scales = "free_y")
}

#' @rdname casedrop_reliability
#' @export
plot.net_casedrop_reliability_group <- function(x,
                                          metric = c("correlation",
                                                     "mean_abs_dev",
                                                     "median_abs_dev",
                                                     "max_abs_dev"),
                                          ...) {
  metric <- match.arg(metric)

  rows <- lapply(names(x), function(nm) {
    s <- x[[nm]]$summary
    s <- s[s$metric == metric, , drop = FALSE]
    s$network <- nm
    s$cs <- x[[nm]]$cs
    s
  })
  df <- do.call(rbind, rows)
  df$network <- factor(df$network, levels = names(x))
  # Networks whose CS is undefined have no values to draw
  undefined <- names(x)[!vapply(
    names(x),
    function(nm) any(is.finite(df$mean[df$network == nm])),
    logical(1L)
  )]
  df <- df[is.finite(df$mean), , drop = FALSE]
  if (!nrow(df)) {
    return(.casedrop_undefined_plot("Edge-weight case-dropping reliability"))
  }
  undefined_note <- if (length(undefined)) {
    paste0("Not shown (edge weights do not vary, CS undefined): ",
           paste(undefined, collapse = ", "))
  }

  # Use a discrete palette, recycling if there are many networks
  palette <- grDevices::hcl.colors(length(levels(df$network)), "Dynamic")

  p <- ggplot2::ggplot(df,
                       ggplot2::aes(x = .data$drop_prop, y = .data$mean,
                                    colour = .data$network,
                                    fill   = .data$network)) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = .data$mean - .data$sd,
                   ymax = .data$mean + .data$sd),
      alpha = 0.15, colour = NA
    ) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::geom_point(size = 1.7) +
    ggplot2::scale_colour_manual(values = palette, drop = FALSE) +
    ggplot2::scale_fill_manual(values = palette, drop = FALSE) +
    ggplot2::labs(
      x = "Proportion of cases dropped",
      y = switch(metric,
                 correlation    = "Edge-vector correlation",
                 mean_abs_dev   = "Mean |diff|",
                 median_abs_dev = "Median |diff| (MAD)",
                 max_abs_dev    = "Max |diff|"),
      colour = "Network", fill = "Network",
      title = "Edge-weight case-dropping reliability",
      subtitle = sprintf("Metric: %s; mean \u00b1 sd across iterations",
                         metric),
      caption = undefined_note
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      plot.title    = ggplot2::element_text(face = "bold"),
      plot.subtitle = ggplot2::element_text(color = "grey40"),
      legend.position = "right"
    )

  if (metric == "correlation") {
    threshold <- x[[1]]$threshold
    p <- p + ggplot2::geom_hline(yintercept = threshold,
                                 linetype = "dashed", color = "grey40")
  }

  p
}

# A panel that states why there is nothing to draw
#' @noRd
.casedrop_undefined_plot <- function(title) {
  ggplot2::ggplot() +
    ggplot2::annotate(
      "text", x = 0, y = 0, size = 4,
      label = paste0("CS undefined: the edge weights of the original ",
                     "network do not vary")
    ) +
    ggplot2::labs(title = title) +
    ggplot2::theme_void(base_size = 12) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))
}
