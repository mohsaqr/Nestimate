# Comparison of transition regressions on actors left out of the fit.

#' Compare transition regressions on held-out actors
#'
#' @description
#' `transition_cv()` compares fitted transition regression models by how well
#' each one predicts transitions for actors it did not see during fitting. Each
#' model is refitted with one fold of actors held out, then scored using log
#' loss on those held-out transitions. Standard information criteria such as
#' `AIC()` and `BIC()` assume transitions are independent, so comparing models
#' this way respects the clustering of transitions within actors.
#'
#' @details
#' Actors are the resampling unit because transitions from the same actor are
#' not independent. The function assigns actors at random to `folds` groups of
#' nearly equal size, using one assignment for every model so comparisons are
#' paired. Call `set.seed()` beforehand if you want the fold assignment to
#' repeat.
#'
#' For each fold, every model is refitted on the remaining actors and predicts
#' the destination of each transition made by the held-out actors. With
#' `estimator = "auto"`, the estimator of each origin state is chosen again on
#' each training set so held-out actors do not influence it. Log loss is minus
#' the mean log predicted probability of the observed destination, so lower
#' values indicate better prediction.
#'
#' Any destination never seen from an origin state in a training fold receives
#' a predicted probability of zero. The same happens for any destination at a
#' categorical covariate value that did not appear for that origin state in the
#' training fold. Before computing log loss, predicted probabilities are
#' floored at `epsilon` using `pmax(p, epsilon)`.
#'
#' To judge whether one model predicts better across actors than the first
#' model, the function computes the difference in log loss for each actor's
#' held-out transitions. It then resamples actors with replacement `iter` times
#' from those held-out losses, without refitting, to form a percentile interval
#' at `level`. The interval treats the fold assignment as fixed.
#'
#' ## Mixed models and edge cases
#'
#' A mixed fit (`transition_regression(mixed = TRUE)`) is refitted on each
#' training fold. Because a held-out actor has no observed training history for
#' its random intercepts, each destination probability is averaged over 1,000
#' draws from the fitted normal distribution rather than evaluated at zero. All
#' mixed models share the same draws, so two identical models have a difference
#' of exactly zero. Their parameter count sums the fixed effects and the
#' standard deviations.
#'
#' If a refit has no model for an origin state because no covariate varies
#' among its departures, it predicts the training proportions. When a training
#' fold cannot estimate a coefficient because covariates are aliased, that
#' coefficient is set to zero, with a warning.
#'
#' @param ... Two or more transition regression fits of the same transitions
#'   with the same `actor`, named or unnamed. The first fit serves as the
#'   reference for the log-loss differences. There is no default.
#' @param folds An integer between 2 and the number of actors that sets how
#'   many groups actors are split into for cross-validation. The default is `10`.
#'   Changing it changes how much training data each refit receives and how many
#'   times each model is refitted.
#' @param iter An integer giving the number of actor resamples used to build
#'   the uncertainty interval for each difference. The default is `2000`. Larger
#'   values reduce Monte Carlo variation in the interval endpoints.
#' @param level A numeric value between 0 and 1 giving the nominal coverage of
#'   the difference interval. The default is `0.95`. Higher values widen the
#'   interval.
#' @param epsilon A numeric floor applied to predicted probabilities before
#'   taking logarithms in the log loss. The default is `1e-6`. Changing it alters
#'   the penalty assigned to very unlikely or unseen transitions.
#' @return
#' A data frame with one row per model and these columns:
#'
#' * `model`: Label for the fitted model.
#' * `parameters`: Total parameter count for the fit.
#' * `transitions`: Number of held-out transitions evaluated.
#' * `actors`: Number of distinct actors in the data.
#' * `log_loss`: Mean log loss per held-out transition; lower is better.
#' * `floored`: Count of held-out transitions whose predicted probability was
#'   strictly less than `epsilon`.
#' * `difference`: Mean log loss minus that of the first model; negative values
#'   mean better performance than the first model.
#' * `lower`: Lower bound of the interval for `difference`, or `NA` for the
#'   first model.
#' * `upper`: Upper bound of the interval for `difference`, or `NA` for the
#'   first model.
#' * `excludes_zero`: Logical indicator of whether the interval excludes zero
#'   (`lower > 0 | upper < 0`), or `NA` for the first model.
#' @references
#' Roberts, D. R., Bahn, V., Ciuti, S., et al. (2017). Cross-validation
#' strategies for data with temporal, spatial, hierarchical, or phylogenetic
#' structure. _Ecography_, 40(8), 913-929.
#' @seealso
#' [transition_regression()], [logLik.net_transition_regression()]
#' @examples
#' net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
#'                   time = "Time")
#' plain <- transition_regression(net, actor = "Group")
#' timed <- transition_regression(net, covariates = "progress", actor = "Group")
#' set.seed(1)
#' transition_cv(plain, timed, folds = 3, iter = 200)
#'
#' @export
transition_cv <- function(..., folds = 10L, iter = 2000L, level = 0.95, epsilon = 1e-6) {
  fits <- list(...)
  labels <- .tr_cv_labels(fits, as.list(substitute(list(...)))[-1L])
  .tr_cv_check(fits, folds, iter, level, epsilon)
  first <- fits[[1L]]
  actor <- as.character(first$transitions[[first$actor]])
  ids <- unique(actor)
  # one assignment of actors to folds, shared by every model
  fold_of <- stats::setNames(sample(rep_len(seq_len(folds), length(ids))), ids)
  # one set of draws of the random effects serves every mixed model, so that two equal
  # models predict alike and their difference is not integration noise
  mixed <- vapply(fits, inherits, logical(1), what = "net_transition_mixed")
  z <- if (any(mixed)) matrix(stats::rnorm(1000L * nlevels(first$transitions$from)), 1000L) else NULL
  held_out <- lapply(fits, .tr_cv_log_probability, fold = unname(fold_of[actor]), folds = folds, z = z)
  loss <- vapply(held_out, function(p) -log(pmax(p, epsilon)), numeric(length(actor)))
  per_actor <- rowsum(loss, actor, reorder = TRUE)
  sizes <- as.vector(rowsum(rep(1, length(actor)), actor, reorder = TRUE))
  gaps <- per_actor - per_actor[, 1L]
  draws <- .tr_cv_draws(gaps, sizes, iter)
  a <- (1 - level) / 2
  lower <- apply(draws, 2L, stats::quantile, probs = a, names = FALSE)
  upper <- apply(draws, 2L, stats::quantile, probs = 1 - a, names = FALSE)
  reference <- seq_along(fits) == 1L
  data.frame(model = labels,
             parameters = vapply(fits, function(f) if (inherits(f, "net_transition_mixed")) sum(.tm_parameters(f)) else
               sum(summary(f)$parameters), integer(1)),
             transitions = length(actor), actors = length(ids),
             log_loss = colSums(per_actor) / sum(sizes),
             floored = as.integer(colSums(vapply(held_out, function(p) p < epsilon, logical(length(actor))))),
             difference = colSums(gaps) / sum(sizes),
             lower = ifelse(reference, NA_real_, lower), upper = ifelse(reference, NA_real_, upper),
             excludes_zero = ifelse(reference, NA, lower > 0 | upper < 0), row.names = NULL)
}

# The names of the models: argument names where given, otherwise the expressions.
.tr_cv_labels <- function(fits, calls) {
  given <- names(fits) %||% rep("", length(fits))
  written <- vapply(calls, function(e) paste(deparse(e), collapse = ""), character(1))
  make.unique(ifelse(nzchar(given), given, written))
}

.tr_cv_check <- function(fits, folds, iter, level, epsilon) {
  bad <- function(msg) stop(errorCondition(msg, class = "nestimate_bad_input", call = NULL))
  if (length(fits) < 2L) bad("Give at least two transition regressions to compare.")
  if (!all(vapply(fits, inherits, logical(1), what = c("net_transition_regression", "net_transition_mixed")))) {
    bad("Every model must be a transition regression (transition_regression()).")
  }
  first <- fits[[1L]]
  same <- vapply(fits, function(f) {
    identical(f$actor, first$actor) && nrow(f$transitions) == nrow(first$transitions) &&
      identical(as.character(f$transitions$from), as.character(first$transitions$from)) &&
      identical(as.character(f$transitions$to), as.character(first$transitions$to)) &&
      identical(as.character(f$transitions[[f$actor]]), as.character(first$transitions[[first$actor]]))
  }, logical(1))
  if (!all(same)) bad("The models must be fitted to the same transitions with the same `actor`.")
  n_actors <- length(unique(first$transitions[[first$actor]]))
  stopifnot(
    "`folds` must be an integer between 2 and the number of actors" =
      length(folds) == 1L && is.finite(folds) && folds == floor(folds) && folds >= 2 && folds <= n_actors,
    "`iter` must be an integer of at least 2" = length(iter) == 1L && is.finite(iter) && iter >= 2 && iter == floor(iter),
    "`level` must be a single number between 0 and 1" = length(level) == 1L && level > 0 && level < 1,
    "`epsilon` must be a single number between 0 and 1" = length(epsilon) == 1L && epsilon > 0 && epsilon < 1)
}

# The predicted probability of each transition's destination from a refit that left its
# actor's fold out. An origin state absent from a training set predicts nothing (zero).
.tr_cv_log_probability <- function(fit, fold, folds, z = NULL) {
  if (inherits(fit, "net_transition_mixed")) return(.tm_cv_log_probability(fit, fold, folds, z))
  trans <- fit$transitions
  states <- levels(trans$from)
  to <- match(as.character(trans$to), states)
  parts <- lapply(seq_len(folds), function(k) {
    test <- which(fold == k)
    train <- trans[fold != k, , drop = FALSE]
    # "auto" is decided again on the training actors: decided on all of them, it would carry
    # the outcomes of the left-out actors into the refit
    refit <- if (is.null(fit$requested)) .tr_fit_rows(train, fit$covariates, fit$estimator, isTRUE(fit$standardize)) else
      .tr_fit_model(train, fit$covariates, fit$requested, isTRUE(fit$standardize))$fits
    from <- as.character(trans$from[test])
    values <- lapply(states[states %in% from], function(s) {
      rows <- test[from == s]
      test_rows <- trans[rows, , drop = FALSE]
      known <- .tm_supported(test_rows, train[train$from == s, , drop = FALSE], fit$covariates)
      predicted <- matrix(NA_real_, length(rows), length(states))
      if (any(known)) predicted[known, ] <- .tr_predict_row(refit[[s]], test_rows[known, , drop = FALSE], states)
      probability <- predicted[cbind(seq_along(rows), to[rows])]
      data.frame(row = rows, probability = ifelse(is.na(probability), 0, probability))
    })
    do.call(rbind, values)
  })
  all_rows <- do.call(rbind, parts)
  out <- numeric(nrow(trans))
  out[all_rows$row] <- all_rows$probability
  out
}

# Resample actors: the difference in log loss per transition, per model, in each draw.
.tr_cv_draws <- function(gaps, sizes, iter) {
  n <- length(sizes)
  picks <- matrix(sample.int(n, n * iter, replace = TRUE), nrow = iter)
  totals <- vapply(seq_len(ncol(gaps)), function(m) rowSums(matrix(gaps[picks, m], nrow = iter)), numeric(iter))
  matrix(totals, nrow = iter) / rowSums(matrix(sizes[picks], nrow = iter))
}
