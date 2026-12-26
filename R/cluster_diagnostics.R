# ==============================================================================
# cluster_diagnostics() -- unified clustering quality surface.
#
# Single entry point that returns a structured `net_cluster_diagnostics`
# object regardless of whether the clustering came from build_clusters()
# (distance), build_mmm() (mmm), or one of the cluster_*() wrappers that
# return a netobject_group with an attr(, "clustering") of class
# `net_clustering` or `net_mmm_clustering`.
#
# This module only PACKAGES information that's already computed:
#  - .mmm_quality()    in R/mmm.R         -- avepp, entropy, classification_error
#  - cluster::silhouette() (already used inside plot.net_clustering)
#  - cl$silhouette / mmm$BIC / etc.       -- read straight off the source
#
# Helpers it reuses (do not reimplement):
#  - .cluster_table_lines() / .fmt_size_pct() in R/cluster_data.R
#  - .plot_mmm_posterior() / .plot_covariate_forest() if a method needs them
# ==============================================================================

#' Collect the quality measures of a clustering
#'
#' @description
#' `cluster_diagnostics()` collects the quality measures of a clustering in one
#' object, laid out the same way whichever route produced the clusters. It
#' accepts a distance clustering from [build_clusters()], a mixed Markov model
#' from [build_mmm()] or [cluster_mmm()], a grouped network object built from
#' one of them by [cluster_network()] or [build_network()], or the clustering
#' attribute of such a group. The function packages what the fit already
#' computed and adds only the per-cluster summaries the fit does not store,
#' without refitting. These are the silhouette means and within-cluster
#' distances for a distance clustering, and the classification error within
#' each cluster for a mixture.
#'
#' For a distance clustering, it reports the average silhouette width overall
#' and per cluster, plus each cluster's mean within-cluster distance. For a
#' mixture model, it reports each cluster's average posterior probability
#' (AvePP) and mixing proportion, the overall average posterior probability,
#' normalised entropy, classification error, and the log-likelihood with BIC,
#' AIC, and ICL.
#'
#' These measures describe how cleanly one solution separates sequences, and
#' none of them picks the number of clusters. Compare solutions with
#' [cluster_choice()] for distance clustering or [compare_mmm()] for mixtures.
#' Build cluster networks with [build_network()] to see how they differ, and
#' use [bootstrap_network()] to check edge stability.
#'
#' @details
#' ## Reading the output
#'
#' Start with the printed summary to check cluster sizes and overall separation
#' before inspecting individual clusters. For distance clustering, look at
#' overall silhouette width and per-cluster within-cluster distances; for
#' mixtures, check overall average posterior probability, normalised entropy,
#' and the information criteria.
#'
#' ## Mixture quality measures
#'
#' Normalised entropy of the posterior probabilities equals `0` when every
#' sequence is assigned with certainty and `1` when all assignments are equally
#' likely. This ordering is the reverse of the relative entropy often reported
#' for latent class models.
#'
#' Classification error is the expected share of sequences misclassified when
#' each is assigned to its most likely cluster. It equals `1` minus the largest
#' posterior probability, averaged over all sequences and within each cluster,
#' so it matches `1` minus the average posterior probability (Vermunt &
#' Magidson, 2005).
#'
#' @param x The clustering object to inspect, or the diagnostics object for
#'   `print()` and `plot()`. For `cluster_diagnostics()`, supply a distance
#'   clustering, a mixed Markov model, a grouped network carrying one of those
#'   clusterings, or a clustering attribute from such a group. A grouped network
#'   without a clustering, or another object type, is not accepted.
#' @param ... Unused in `cluster_diagnostics()`, `print()`, and `summary()`,
#'   where extra arguments are rejected. In `plot()`, extra arguments pass
#'   through to the clustering's own plotting method, such as `combined`.
#' @param digits Controls how many decimal places `print()` shows for
#'   silhouette widths, distances, average posterior probabilities, entropy, and
#'   information criteria. It takes a non-negative whole number and defaults to
#'   `3`. Percentages always appear with one decimal place.
#' @param type Controls which view `plot()` draws by passing the choice to the
#'   clustering's own plotting method. The default is `NULL`, which draws
#'   `"silhouette"` for a distance clustering and `"posterior"` for a mixture.
#'   Distance clusterings also accept `"mds"`, `"heatmap"`, and `"predictors"`
#'   (see [build_clusters()]), while mixtures accept `"covariates"` and also
#'   `"predictors"` when sourced from a clustering attribute (see [build_mmm()]).
#' @param object The diagnostics object passed to `summary()`.
#' @return
#' A diagnostics object containing the clustering summary and its source fit.
#' Printing it shows sequence and cluster counts (with method and dissimilarity
#' for distance fits, or state count for mixtures), overall quality measures,
#' mixture information criteria, one row per cluster, and any covariates from
#' the fit. Calling `plot()` draws the clustering's own views without
#' recomputing anything.
#'
#' * `family`: Indicates `"distance"` or `"mmm"`.
#' * `k`, `n`, `sizes`: Give the number of clusters, the number of sequences,
#'   and the vector of cluster sizes.
#' * `per_cluster`: A data frame with one row per cluster whose columns depend
#'   on `family`. Distance fits include `cluster`, `size`, `pct` (cluster size
#'   as a percentage of all sequences), `mean_within_dist` (mean dissimilarity
#'   between member pairs, or `0` for a one-member cluster), and `sil_mean`
#'   (mean silhouette width). Mixture fits include `cluster`, `size`, `pct`,
#'   `mix_pct` (mixing proportion in percent), `avepp` (mean posterior
#'   probability over sequences assigned to the cluster), and `class_err_pct`
#'   (mean of `1` minus the largest posterior probability over those sequences,
#'   in percent).
#' * `overall`: A list of overall measures, containing `silhouette` for
#'   distance fits and `avepp_overall`, `entropy`, and `classification_error`
#'   (as a proportion) for mixtures.
#' * `ics`: A list with `BIC`, `AIC`, `ICL`, and `log_likelihood` for mixtures,
#'   or `NULL` for distance fits.
#' * `metadata`: Fit settings for the clustering. Distance fits record
#'   `method`, `dissimilarity`, `weighted`, `lambda`, `medoids`, and
#'   `covariates`; mixtures record `states`, `n_states`, `iterations`,
#'   `converged`, and `covariates`. In both families, `covariates` lists the
#'   design columns of the covariate logit rather than raw covariate names (for
#'   example, factor `grp` with levels `w`, `x`, `y`, `z` gives `"grpx"`,
#'   `"grpy"`, `"grpz"`). It is `NULL` without covariates and after a
#'   chi-square analysis (`estimator = "chisq"`), which fits no logit; raw
#'   names appear in the `variable` column of
#'   `source$covariates$profiles$categorical` and
#'   `source$covariates$profiles$numeric`.
#' * `source`: The clustering object itself, used by `plot()` to draw views
#'   without recomputing.
#'
#' The `print()` method returns the input invisibly. The `plot()` method
#' returns what the clustering's plotting method returns: a `ggplot` object
#' invisibly, or a named list of `ggplot` objects by cluster for covariate
#' views with `combined = FALSE`. The `summary()` method returns the
#' `per_cluster` data frame.
#' @references
#' Vermunt, J. K., & Magidson, J. (2005). _Latent GOLD 4.0 User's Guide_.
#' Statistical Innovations.
#' @seealso
#' `build_clusters`, `build_mmm`, `cluster_choice`, `compare_mmm` for k-sweep
#' model selection (MMM only).
#' @examples
#' seqs <- data.frame(V1 = sample(c("A","B","C"), 30, TRUE),
#'                    V2 = sample(c("A","B","C"), 30, TRUE))
#' cl <- build_clusters(seqs, k = 2, method = "ward.D2")
#' cluster_diagnostics(cl)
#' \donttest{
#' fit <- cluster_mmm(seqs, k = 2, n_starts = 1, max_iter = 20, seed = 1)
#' cluster_diagnostics(fit)
#' summary(cluster_diagnostics(fit))
#' }
#' @export
cluster_diagnostics <- function(x, ...) {
  UseMethod("cluster_diagnostics")
}

#' @export
cluster_diagnostics.default <- function(x, ...) {
  # a tna model, a group_tna or a bare cograph_network: convert, dispatch again
  if (.is_foreign_network(x)) {
    return(cluster_diagnostics(.native_network(x, "cluster_diagnostics()"), ...))
  }
  .cluster_diag_check_unused_dots(...)
  stop(errorCondition(paste0("cluster_diagnostics() has no method for class '",
       paste(class(x), collapse = "/"), "'. Supported inputs: ",
       "net_clustering (from build_clusters), net_mmm (from build_mmm), ",
       "netobject_group (from cluster_network / build_network), ",
       "or net_mmm_clustering (the clustering attribute itself)."),
       class = "nestimate_bad_input", call = NULL))
}

# ---------------------------------------------------------------------------
# Distance-based: net_clustering
# ---------------------------------------------------------------------------

#' @export
cluster_diagnostics.net_clustering <- function(x, ...) {
  .cluster_diag_check_unused_dots(...)
  k <- as.integer(x$k)
  assignments <- as.integer(x$assignments)
  sizes <- as.integer(x$sizes %||% tabulate(assignments, nbins = k))
  n_total <- sum(sizes)

  mean_within <- if (!is.null(x$distance)) {
    .per_cluster_within_dist(x$distance, assignments, k)
  } else {
    rep(NA_real_, k)
  }

  # Per-cluster silhouette mean -- compute once, aggregate. Skip when the
  # cluster package isn't available (it's a Suggests-style dep here, used
  # only inside plot.net_clustering already).
  sil_mean <- rep(NA_real_, k)
  overall_sil <- as.numeric(x$silhouette %||% NA_real_)
  if (!is.null(x$distance) && requireNamespace("cluster", quietly = TRUE)) {
    # A silhouette that cannot be computed leaves the columns NA, as before,
    # and now says why.
    sil <- tryCatch(
      cluster::silhouette(assignments, dist = x$distance),
      error = function(e) {
        warning(warningCondition(
          paste0("cluster_diagnostics(): the per-cluster silhouette could ",
                 "not be computed (", conditionMessage(e), "); it is NA."),
          class = "nestimate_no_silhouette", call = NULL))
        NULL
      }
    )
    # silhouette() returns NA, not a matrix, for a single cluster.
    if (is.matrix(sil) && nrow(sil) > 0L) {
      widths <- sil[, 3L]
      means  <- tapply(widths, sil[, 1L], mean)
      found  <- intersect(as.character(seq_len(k)), names(means))
      sil_mean[as.integer(found)] <- as.numeric(means[found])
      if (is.na(overall_sil)) overall_sil <- mean(widths)
    }
  }

  per_cluster <- data.frame(
    cluster          = seq_len(k),
    size             = sizes,
    pct              = if (n_total > 0L) sizes / n_total * 100 else
                        rep(0, k),
    mean_within_dist = mean_within,
    sil_mean         = sil_mean,
    stringsAsFactors = FALSE
  )

  structure(
    list(
      family      = "distance",
      k           = k,
      n           = as.integer(n_total),
      sizes       = sizes,
      per_cluster = per_cluster,
      overall     = list(silhouette = overall_sil),
      ics         = NULL,
      metadata    = list(
        method        = x$method,
        dissimilarity = x$dissimilarity,
        weighted      = isTRUE(x$weighted),
        lambda        = x$lambda,
        medoids       = x$medoids,
        covariates    = if (is.null(x$covariates)) NULL else
                          setdiff(unique(x$covariates$coefficients$variable),
                                  "(Intercept)")
      ),
      source      = x
    ),
    class = "net_cluster_diagnostics"
  )
}

# ---------------------------------------------------------------------------
# Model-based: net_mmm
# ---------------------------------------------------------------------------

#' @export
cluster_diagnostics.net_mmm <- function(x, ...) {
  .cluster_diag_check_unused_dots(...)
  k <- as.integer(x$k)
  assignments <- as.integer(x$assignments)
  sizes <- as.integer(tabulate(assignments, nbins = k))
  n_total <- as.integer(x$n_sequences %||% sum(sizes))

  # Per-cluster classification error: the expected misclassification
  # 1 - max posterior averaged over the sequences assigned to cluster m
  # (Vermunt & Magidson, 2005), the breakdown of quality$classification_error.
  # The overall error is recomputed from the posterior with the same
  # definition, so the two agree also for a fit saved by a version that
  # stored the share of max posteriors below 0.5 instead.
  class_err_pct <- rep(NA_real_, k)
  classification_error <- as.numeric(x$quality$classification_error)
  if (!is.null(x$posterior)) {
    max_post <- apply(x$posterior, 1L, max)
    class_err_pct <- vapply(seq_len(k), \(cl) {
      members <- which(assignments == cl)
      if (length(members) == 0L) NA_real_ else mean(1 - max_post[members]) * 100
    }, numeric(1))
    classification_error <- mean(1 - max_post)
  }

  avepp <- as.numeric(x$quality$avepp %||% rep(NA_real_, k))
  mix   <- as.numeric(x$mixing %||% rep(NA_real_, k))

  per_cluster <- data.frame(
    cluster       = seq_len(k),
    size          = sizes,
    pct           = if (n_total > 0L) sizes / n_total * 100 else rep(0, k),
    mix_pct       = mix * 100,
    avepp         = avepp,
    class_err_pct = class_err_pct,
    stringsAsFactors = FALSE
  )

  structure(
    list(
      family      = "mmm",
      k           = k,
      n           = n_total,
      sizes       = sizes,
      per_cluster = per_cluster,
      overall     = list(
        avepp_overall        = as.numeric(x$quality$avepp_overall),
        entropy              = as.numeric(x$quality$entropy),
        classification_error = classification_error
      ),
      ics         = list(BIC = as.numeric(x$BIC),
                         AIC = as.numeric(x$AIC),
                         ICL = as.numeric(x$ICL),
                         log_likelihood = as.numeric(x$log_likelihood)),
      metadata    = list(
        states     = x$states,
        n_states   = length(x$states),
        iterations = x$iterations,
        converged  = x$converged,
        covariates = if (is.null(x$covariates)) NULL else
                       setdiff(unique(x$covariates$coefficients$variable),
                               "(Intercept)")
      ),
      source      = x
    ),
    class = "net_cluster_diagnostics"
  )
}

# ---------------------------------------------------------------------------
# net_mmm_clustering -- the slim attribute object on a netobject_group.
# Same field shape as net_mmm minus $models, plus $data. We reuse the
# net_mmm method by re-classing in place (no copy of the heavy slots).
# ---------------------------------------------------------------------------

#' @export
cluster_diagnostics.net_mmm_clustering <- function(x, ...) {
  .cluster_diag_check_unused_dots(...)
  shadow <- structure(unclass(x), class = "net_mmm")
  out <- cluster_diagnostics.net_mmm(shadow)
  # Keep the source pointing at the actual input class so plot delegation
  # routes through plot.net_mmm_clustering rather than plot.net_mmm.
  out$source <- x
  out
}

# ---------------------------------------------------------------------------
# netobject_group -- delegate to attr(, "clustering")
# ---------------------------------------------------------------------------

#' @export
cluster_diagnostics.netobject_group <- function(x, ...) {
  .cluster_diag_check_unused_dots(...)
  cl <- attr(x, "clustering")
  if (is.null(cl)) {
    stop(errorCondition(
      paste0(
        "cluster_diagnostics() requires a clustering attribute on the ",
        "netobject_group. Build with cluster_network(), or with ",
        "build_network() on a build_clusters() or cluster_mmm() fit ",
        "(or attach an existing net_clustering / net_mmm_clustering as ",
        "attr(grp, \"clustering\"))."),
      class = "nestimate_bad_input", call = NULL))
  }
  cluster_diagnostics(cl)
}

.cluster_diag_check_unused_dots <- function(...) {
  dots <- list(...)
  if (!length(dots)) {
    return(invisible(TRUE))
  }
  dot_names <- names(dots)
  dot_names[!nzchar(dot_names)] <- paste0("..", which(!nzchar(dot_names)))
  stop(errorCondition(paste0(
    "cluster_diagnostics() got unsupported argument",
    if (length(dots) == 1L) ": " else "s: ",
    paste(dot_names, collapse = ", ")),
    class = "nestimate_bad_input", call = NULL)
  )
}

# ---------------------------------------------------------------------------
# print method
# ---------------------------------------------------------------------------

#' @rdname cluster_diagnostics
#' @export
print.net_cluster_diagnostics <- function(x, digits = 3L, ...) {
  dots <- list(...)
  if (length(dots)) {
    dot_names <- names(dots)
    dot_names[!nzchar(dot_names)] <- paste0("..", which(!nzchar(dot_names)))
    stop(errorCondition(
      paste0(
        "print.net_cluster_diagnostics() got unsupported argument",
        if (length(dots) == 1L) ": " else "s: ",
        paste(dot_names, collapse = ", ")),
      class = "nestimate_bad_input", call = NULL))
  }
  .net_clustering_check_digits(digits)
  digits <- as.integer(digits)
  k <- x$k
  n <- x$n

  if (x$family == "distance") {
    cat(sprintf("Cluster Diagnostics (distance) [%s / %s]\n",
                x$metadata$method %||% "?", x$metadata$dissimilarity %||% "?"))
    cat(sprintf("  Sequences: %d  |  Clusters: %d\n", n, k))
    if (!is.null(x$overall$silhouette) && !is.na(x$overall$silhouette)) {
      cat(sprintf("  Quality: silhouette = %.*f\n",
                  digits, x$overall$silhouette))
    }
  } else {
    cat(sprintf("Cluster Diagnostics (mmm) [k = %d]\n", k))
    cat(sprintf("  Sequences: %d  |  Clusters: %d  |  States: %d\n",
                n, k, x$metadata$n_states %||% NA_integer_))
    if (!is.null(x$overall$avepp_overall)) {
      cat(sprintf(
        "  Quality: AvePP = %.*f  |  Entropy = %.*f  |  Class.Err = %.1f%%\n",
        digits, x$overall$avepp_overall,
        digits, x$overall$entropy,
        x$overall$classification_error * 100))
    }
    if (!is.null(x$ics)) {
      cat(sprintf(
        "  ICs: LL = %.*f  |  BIC = %.*f  |  AIC = %.*f  |  ICL = %.*f\n",
        digits, x$ics$log_likelihood, digits, x$ics$BIC,
        digits, x$ics$AIC,            digits, x$ics$ICL))
    }
  }

  cat("\n")
  pc <- x$per_cluster
  if (x$family == "distance") {
    cols <- list(
      Cluster            = sprintf("%d", pc$cluster),
      N                  = .fmt_size_pct(pc$size, n),
      `Mean within-dist` = ifelse(is.na(pc$mean_within_dist), "--",
                                   sprintf(paste0("%.", digits, "f"),
                                           pc$mean_within_dist)),
      Silhouette         = ifelse(is.na(pc$sil_mean), "--",
                                   sprintf(paste0("%.", digits, "f"),
                                           pc$sil_mean))
    )
  } else {
    cols <- list(
      Cluster      = sprintf("%d", pc$cluster),
      N            = .fmt_size_pct(pc$size, n),
      `Mix%`       = ifelse(is.na(pc$mix_pct), "--",
                             sprintf("%4.1f%%", pc$mix_pct)),
      AvePP        = ifelse(is.na(pc$avepp), "--",
                             sprintf(paste0("%.", digits, "f"), pc$avepp)),
      `Class.Err%` = ifelse(is.na(pc$class_err_pct), "--",
                             sprintf("%4.1f%%", pc$class_err_pct))
    )
  }
  cat(paste(.cluster_table_lines(cols), collapse = "\n"), "\n", sep = "")

  # Read from the fitted object, not metadata$covariates: that field lists
  # the logit's design columns and is empty after a chi-square analysis.
  cov <- x$source$covariates
  if (!is.null(cov)) {
    label <- if (x$family == "distance") "post-hoc" else
      .mmm_covariate_label(x$source$covariate_effect)
    cat(.covariate_line(cov, label))
  }

  invisible(x)
}

# ---------------------------------------------------------------------------
# plot method -- delegates to the source's plot method
# ---------------------------------------------------------------------------

#' @rdname cluster_diagnostics
#' @export
plot.net_cluster_diagnostics <- function(x, type = NULL, ...) {
  if (is.null(type)) {
    type <- if (x$family == "distance") "silhouette" else "posterior"
  }
  plot(x$source, type = type, ...)
}

# ---------------------------------------------------------------------------
# summary method: the per-cluster table
# ---------------------------------------------------------------------------

#' @rdname cluster_diagnostics
#' @export
summary.net_cluster_diagnostics <- function(object, ...) {
  dots <- list(...)
  if (length(dots)) {
    dot_names <- names(dots) %||% rep("", length(dots))
    dot_names[!nzchar(dot_names)] <- paste0("..", which(!nzchar(dot_names)))
    stop(errorCondition(
      paste0(
        "summary.net_cluster_diagnostics() got unsupported argument",
        if (length(dots) == 1L) ": " else "s: ",
        paste(dot_names, collapse = ", ")),
      class = "nestimate_bad_input", call = NULL))
  }
  object$per_cluster
}

# Kept so that code written against earlier versions still runs; the
# documented verb is summary().
#' @method as.data.frame net_cluster_diagnostics
#' @export
#' @noRd
as.data.frame.net_cluster_diagnostics <- function(x, row.names = NULL,
                                                   optional = FALSE, ...) {
  summary(x, ...)
}
