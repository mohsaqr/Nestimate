# ==============================================================================
# outcome_model() -- unit-level outcome regression with honest inference.
#
# Written to fix four defects in the usual "patterns -> outcome" routine:
#   * it is logistic-only, so a continuous outcome must be dichotomised;
#   * it ranks predictors by their association with the outcome and then
#     reports p-values from a model fitted to the SAME rows, which is
#     selective inference -- those p-values are not valid;
#   * it returns a raw model object rather than a tidy effect table;
#   * it corrects for nothing when many predictors are tested at once.
#
# Here: family is detected from the outcome, selection (when used) happens on
# a disjoint half of the data from the fit, every effect is reported with a
# confidence interval, and p-values carry a multiplicity correction.
# ==============================================================================

utils::globalVariables(c("term", "estimate", "ci_lower", "ci_upper"))

#' Model a unit-level outcome from sequence or network predictors
#'
#' @description
#' `outcome_model()` regresses a unit-level outcome on predictor columns, such
#' as pattern indicators, topological features from [simplicial_features()], or
#' other numeric covariates. It returns a tidy effect table with confidence
#' intervals and multiplicity-corrected p-values. A two-valued outcome uses a
#' logistic regression, and a numeric outcome uses a linear regression.
#' Supplying `group` adds a random intercept per group, and `select = "split"`
#' chooses predictors on one half of the data before fitting on the other.
#'
#' Each effect is conditional on the other terms in the model. For a two-valued
#' outcome, the odds ratio is the factor by which the odds of the outcome coded
#' `1` change per unit of the predictor. P-values are corrected across every
#' term except the intercept, including the `adjust` covariates. When a
#' predictor counts events, it also reflects how long the unit was observed, so
#' pass that exposure through `adjust`.
#'
#' @details
#' ## Honest inference
#'
#' Selecting predictors by their association with the outcome and then testing
#' them on the same rows invalidates the p-values. Setting `select = "split"`
#' divides the data in two so that ranking happens on one half and the reported
#' fit uses the other. The returned inference is then valid for the selected
#' predictors. When `group` is set, the split divides groups rather than rows,
#' so no group appears in both halves. Setting `select = "none"` fits all
#' retained predictors without splitting.
#'
#' ## Confidence intervals and p-values
#'
#' Ordinary gaussian fits compute confidence limits from the Student t
#' distribution using the model's residual degrees of freedom. Binomial fits
#' and mixed fits use normal (Wald) limits. Because linear mixed models do not
#' report p-values directly, `outcome_model()` computes them from the normal
#' distribution of the t statistics.
#'
#' @param data A data frame with one row per unit of analysis. The function
#'   removes rows that have a missing value in `outcome`, any predictor, any
#'   `adjust` covariate, or `group`. Every named column must exist in `data`, and
#'   at least one complete row must remain.
#' @param outcome Name of the outcome column. Under `family = "auto"`, a
#'   two-valued outcome uses the binomial family and any other outcome uses the
#'   gaussian family. A gaussian model accepts a numeric or logical outcome,
#'   whereas a binomial model should be given a two-valued outcome.
#' @param predictors Character vector of predictor column names. The function
#'   keeps only numeric columns with positive variance in the complete rows, so
#'   convert a logical column with `as.integer()` first, and it records any
#'   removed columns in `dropped`. At least one predictor must remain after
#'   filtering.
#' @param group Name of a grouping column, such as the actor in which units are
#'   nested. When `lme4` is installed, the function adds a random intercept per
#'   group. Without `lme4`, the function drops the random intercept, issues a
#'   warning, and fits a plain regression instead. The default is `NULL`.
#' @param adjust Character vector of covariate names entered before the
#'   predictors. Use it for exposure, because a unit observed longer accumulates
#'   more of every pattern, so an unadjusted effect can be volume in disguise.
#'   The default is `NULL`.
#' @param family Model family, chosen from `"auto"`, `"binomial"`, or
#'   `"gaussian"`. The default `"auto"` infers the family from `outcome`. Under
#'   binomial coding, `TRUE` or the second value in sort order (level order for a
#'   factor) becomes `1`, and every other value becomes `0`.
#' @param select Predictor-selection mode, chosen from `"none"` or `"split"`.
#'   The default `"none"` fits all retained predictors. `"split"` ranks
#'   predictors on a random half of the rows, or of the groups when `group` is
#'   supplied, by the absolute z or t statistic from a one-predictor fit without
#'   `adjust` or `group`, keeps `n_select` predictors, and fits the reported
#'   model on the other half. With `group`, the complete rows must contain at
#'   least two groups.
#' @param n_select Number of predictors to retain when `select = "split"`. The
#'   default is `10L`, and the argument is ignored when `select = "none"`.
#' @param correction Multiplicity-correction method passed to `p.adjust()`. The
#'   default is `"BH"`.
#' @param ci_level Confidence level for the intervals, strictly between `0` and
#'   `1`. The default is `0.95`.
#' @param seed Integer seed that makes the `"split"` partition reproducible.
#'   The function restores the prior random-number state afterwards, and the
#'   default is `NULL`.
#' @param x A fitted model object passed to `print()` or `plot()`.
#' @param ... Additional arguments, which are not used by `print()`,
#'   `summary()`, or `plot()`.
#' @param object A fitted model object passed to `summary()`.
#' @return
#' The function returns a fitted model object whose printed output shows the
#' outcome, family, unit count (and group count for mixed fits), selected term
#' count, `adjust` columns, `dropped` columns, correction method, and effect
#' table before returning the object invisibly. Calling `summary()` returns the
#' effect table without the intercept, rounded to three decimals except for
#' p-values. [effects_table()] returns the same table and can also keep the
#' intercept, or only the significant terms. Calling `plot()` returns a
#' `ggplot2` forest plot of the estimates (or odds ratios on a log10 scale for
#' binomial fits) against a dashed reference line at no effect (`0`, or `1` for
#' odds ratios).
#'
#' The returned object contains these fields:
#'
#' * `effects`: Data frame with one row per model term, including the intercept
#'   and `adjust` covariates, and columns `term`, `estimate`, `std_error`,
#'   `statistic`, `ci_lower`, `ci_upper`, `p_value`, and `p_adj` (`NA` for the
#'   intercept), plus `odds_ratio`, `or_lower`, and `or_upper` for binomial
#'   fits.
#' * `model`: The fitted model, from `stats::glm()`, or from `lme4` when a
#'   random intercept was added.
#' * `family`: Resolved model family, either `"binomial"` or `"gaussian"`.
#' * `n`: Number of rows used to fit the reported model.
#' * `n_groups`: Number of groups in the fit, or `NA` when no random intercept
#'   was fitted.
#' * `selected`: Predictor names included in the reported model.
#' * `dropped`: Predictor names removed because they were non-numeric or had
#'   zero variance.
#' * `adjust`: Copy of the `adjust` argument used.
#' * `select`: Copy of the `select` argument used.
#' * `correction`: Copy of the `correction` argument used.
#' * `ci_level`: Copy of the `ci_level` argument used.
#' * `outcome`: Copy of the `outcome` argument used.
#' * `mixed`: Logical flag indicating whether a random intercept was fitted.
#' @seealso
#' `simplicial_features`, `effects_table`
#' @examples
#' set.seed(1)
#' d <- data.frame(
#'   hint    = rbinom(300, 1, 0.4),
#'   think   = rbinom(300, 1, 0.3),
#'   n_events = rpois(300, 20),
#'   actor   = rep(letters[1:10], each = 30)
#' )
#' d$success <- rbinom(300, 1, plogis(-0.5 + 0.8 * d$hint))
#' fit <- outcome_model(d, outcome = "success",
#'                      predictors = c("hint", "think"),
#'                      adjust = "n_events")
#' effects_table(fit)
#' @export
outcome_model <- function(data, outcome, predictors, group = NULL,
                          adjust = NULL,
                          family = c("auto", "binomial", "gaussian"),
                          select = c("none", "split"), n_select = 10L,
                          correction = "BH", ci_level = 0.95, seed = NULL) {
  family <- .ho_match_arg(family, "family")
  select <- .ho_match_arg(select, "select")
  .assert(
    "`data` must be a data.frame" = is.data.frame(data),
    "`outcome` must be a single column name" =
      is.character(outcome) && length(outcome) == 1L,
    "`predictors` must be a character vector" =
      is.character(predictors) && length(predictors) >= 1L,
    "`ci_level` must be between 0 and 1" =
      is.numeric(ci_level) && length(ci_level) == 1L &&
      ci_level > 0 && ci_level < 1,
    "`n_select` must be a single positive integer" =
      length(n_select) == 1L && is.finite(n_select) && n_select >= 1
  )
  needed <- c(outcome, predictors, adjust, group)
  missing_cols <- setdiff(needed, names(data))
  if (length(missing_cols) > 0L) {
    stop(errorCondition(paste0("Column(s) not found in `data`: ",
         paste(utils::head(missing_cols, 5L), collapse = ", ")),
                        class = "nestimate_bad_input", call = NULL))
  }
  d <- data[stats::complete.cases(data[, needed, drop = FALSE]), , drop = FALSE]
  if (nrow(d) == 0L) {
    stop(errorCondition(
      "No complete rows across the outcome, predictors and covariates.",
      class = "nestimate_empty_model_frame", call = NULL))
  }

  y <- d[[outcome]]
  fam <- .om_family(y, family)
  # A gaussian model needs a number to predict; a character or factor outcome
  # used to fail inside glm() with an arithmetic error.
  if (identical(fam, "gaussian") && !is.numeric(y) && !is.logical(y)) {
    stop(errorCondition(
      sprintf(paste0(
        "`outcome` column '%s' is %s with %d distinct values: a gaussian ",
        "model needs a numeric outcome, and a binomial one an outcome with ",
        "two values."),
        outcome, class(y)[1L], length(unique(y))),
      class = "nestimate_bad_input", call = NULL))
  }
  if (identical(fam, "binomial")) d[[outcome]] <- .om_binary(y)

  # Drop predictors that are not numeric or have no variance -- the latter
  # cannot carry an effect, and in a binomial fit they produce separation
  # rather than an error.
  keep <- vapply(predictors, function(p) {
    v <- d[[p]]
    is.numeric(v) && stats::var(v) > 0
  }, logical(1L))
  dropped <- predictors[!keep]
  predictors <- predictors[keep]
  if (length(predictors) == 0L) {
    stop(errorCondition(
      paste0("Every predictor is non-numeric or constant after dropping ",
             "incomplete rows."),
      class = "nestimate_no_variance", call = NULL))
  }

  selected <- predictors
  fit_rows <- seq_len(nrow(d))
  if (identical(select, "split")) {
    sp <- .om_split(d, outcome, predictors, fam, n_select, seed, group)
    selected <- sp$selected
    fit_rows <- sp$fit_rows
  }

  fit <- .om_fit(d[fit_rows, , drop = FALSE], outcome, selected, adjust,
                 group, fam)
  eff <- .om_effects(fit$model, fam, ci_level, correction, fit$mixed)

  structure(
    list(effects = eff, model = fit$model, family = fam,
         n = length(fit_rows), n_groups = fit$n_groups,
         selected = selected, dropped = dropped, adjust = adjust,
         select = select, correction = correction, ci_level = ci_level,
         mixed = fit$mixed, outcome = outcome),
    class = "net_outcome_model")
}

# ---- internals --------------------------------------------------------------

.om_family <- function(y, family) {
  if (!identical(family, "auto")) return(family)
  u <- unique(y[!is.na(y)])
  if (length(u) == 2L) "binomial" else "gaussian"
}

# Map a two-valued outcome to 0/1, keeping the lower level as the reference.
.om_binary <- function(y) {
  if (is.logical(y)) return(as.integer(y))
  lv <- sort(unique(y[!is.na(y)]))
  as.integer(y == lv[2L])
}

# Rank predictors on one half, fit on the other. Ranking uses the univariate
# association of each predictor with the outcome; only the ranking sees the
# selection half, so the fitted half stays untouched by the choice. With a
# `group`, the halves are halves of the groups: rows of one group are
# correlated, so a group in both halves would carry the selection's
# information into the fit and the held-out inference would not hold.
.om_split <- function(d, outcome, predictors, fam, n_select, seed,
                      group = NULL) {
  if (!is.null(seed)) .local_seed(seed)
  n <- nrow(d)
  if (is.null(group)) {
    sel_rows <- sample.int(n, size = floor(n / 2))
  } else {
    groups <- unique(d[[group]])
    if (length(groups) < 2L) {
      stop(errorCondition(sprintf(paste0(
        "`select = \"split\"` with `group` splits the groups in half, and ",
        "the complete rows hold %d group(s); it needs at least 2."),
        length(groups)),
        class = "nestimate_bad_input", call = NULL))
    }
    sel_groups <- groups[sample.int(length(groups),
                                    size = floor(length(groups) / 2))]
    sel_rows <- which(d[[group]] %in% sel_groups)
  }
  fit_rows <- setdiff(seq_len(n), sel_rows)
  sel <- d[sel_rows, , drop = FALSE]

  strength <- vapply(predictors, function(p) {
    f <- stats::as.formula(paste(outcome, "~", p))
    m <- stats::glm(f, data = sel,
                    family = if (fam == "binomial") stats::binomial() else stats::gaussian())
    cf <- stats::coef(summary(m))
    if (nrow(cf) < 2L) return(0)
    abs(cf[2L, 3L])                       # |z| or |t|
  }, numeric(1L))

  ord <- order(strength, decreasing = TRUE)
  list(selected = predictors[utils::head(ord, as.integer(n_select))],
       fit_rows = fit_rows)
}

.om_fit <- function(d, outcome, predictors, adjust, group, fam) {
  rhs <- paste(c(adjust, predictors), collapse = " + ")
  mixed <- !is.null(group) && requireNamespace("lme4", quietly = TRUE)
  if (!is.null(group) && !mixed) {
    warning(warningCondition(
      paste0("lme4 is not installed, so the random intercept was dropped ",
             "and a plain glm was fitted instead. Install lme4 to model ",
             "the grouping."),
      class = "nestimate_no_lme4"))
  }
  if (mixed) {
    f <- stats::as.formula(sprintf("%s ~ %s + (1 | %s)", outcome, rhs, group))
    m <- if (fam == "binomial") {
      lme4::glmer(f, data = d, family = stats::binomial())
    } else {
      lme4::lmer(f, data = d)
    }
    return(list(model = m, mixed = TRUE, n_groups = nlevels(factor(d[[group]]))))
  }
  f <- stats::as.formula(sprintf("%s ~ %s", outcome, rhs))
  m <- stats::glm(f, data = d,
                  family = if (fam == "binomial") stats::binomial() else stats::gaussian())
  list(model = m, mixed = FALSE, n_groups = NA_integer_)
}

# Tidy coefficient table: estimate, Wald interval, corrected p-value, and for
# a binomial fit the odds ratio on its own scale.
.om_effects <- function(model, fam, ci_level, correction, mixed) {
  cf <- if (mixed) {
    summary(model)$coefficients
  } else {
    stats::coef(summary(model))
  }
  est <- cf[, 1L]
  se  <- cf[, 2L]
  stat <- cf[, 3L]
  p <- if (ncol(cf) >= 4L) {
    cf[, 4L]
  } else {
    2 * stats::pnorm(abs(stat), lower.tail = FALSE)   # lmer gives no p column
  }
  z <- if (!mixed && identical(fam, "gaussian")) {
    stats::qt(1 - (1 - ci_level) / 2, df = stats::df.residual(model))
  } else {
    stats::qnorm(1 - (1 - ci_level) / 2)
  }

  out <- data.frame(
    term      = rownames(cf),
    estimate  = as.numeric(est),
    std_error = as.numeric(se),
    statistic = as.numeric(stat),
    ci_lower  = as.numeric(est - z * se),
    ci_upper  = as.numeric(est + z * se),
    p_value   = as.numeric(p),
    stringsAsFactors = FALSE
  )
  is_term <- out$term != "(Intercept)"
  out$p_adj <- NA_real_
  out$p_adj[is_term] <- stats::p.adjust(out$p_value[is_term], method = correction)

  if (identical(fam, "binomial")) {
    out$odds_ratio <- exp(out$estimate)
    out$or_lower   <- exp(out$ci_lower)
    out$or_upper   <- exp(out$ci_upper)
  }
  rownames(out) <- NULL
  out
}

# ---- accessor + methods -----------------------------------------------------

#' Tabulate the effects of an outcome model
#'
#' @description
#' `effects_table()` returns the effect table of an [outcome_model()] fit:
#' one row per term, with its estimate, confidence interval and corrected
#' p-value, rounded for reading. Arguments keep the intercept or only the
#' significant terms.
#'
#' @param x An [outcome_model()] result; anything else raises an error.
#' @param intercept Whether to keep the intercept row. Default `FALSE`.
#' @param significant Whether to keep only the terms whose corrected p-value
#'   (`p_adj`) is below `alpha`. Default `FALSE`.
#' @param alpha The threshold for `significant`, between 0 and 1. Default
#'   `0.05`.
#' @param digits The decimal places of the numeric columns. Default `3`;
#'   `p_value` and `p_adj` are never rounded.
#' @return A data frame with the columns of the model's effect table (`term`,
#'   `estimate`, `std_error`, `statistic`, `ci_lower`, `ci_upper`, `p_value`,
#'   `p_adj`, and for a binomial fit `odds_ratio`, `or_lower` and
#'   `or_upper`), one row per retained term. The intercept row is dropped
#'   unless `intercept = TRUE`, and every term is kept unless
#'   `significant = TRUE` restricts them to `p_adj < alpha`.
#' @examples
#' set.seed(1)
#' d <- data.frame(hint = rbinom(200, 1, 0.5))
#' d$success <- rbinom(200, 1, plogis(-0.3 + 0.9 * d$hint))
#' effects_table(outcome_model(d, outcome = "success", predictors = "hint"))
#' @export
effects_table <- function(x, intercept = FALSE, significant = FALSE,
                          alpha = 0.05, digits = 3) {
  .assert(
    "`x` must be a net_outcome_model" = inherits(x, "net_outcome_model"),
    "`alpha` must be between 0 and 1" =
      is.numeric(alpha) && length(alpha) == 1L && alpha > 0 && alpha < 1
  )
  out <- x$effects
  if (!isTRUE(intercept)) out <- out[out$term != "(Intercept)", , drop = FALSE]
  if (isTRUE(significant)) {
    out <- out[!is.na(out$p_adj) & out$p_adj < alpha, , drop = FALSE]
  }
  num <- setdiff(names(out)[vapply(out, is.numeric, logical(1L))],
                 c("p_value", "p_adj"))
  out[num] <- lapply(out[num], round, digits = digits)
  rownames(out) <- NULL
  out
}

#' @rdname outcome_model
#' @export
print.net_outcome_model <- function(x, ...) {
  cat("Outcome Model\n=============\n")
  cat("Outcome  :", x$outcome, "|", x$family, "\n")
  cat("Units    :", format(x$n, big.mark = ","),
      if (isTRUE(x$mixed)) sprintf("in %s groups", format(x$n_groups, big.mark = ",")) else "",
      "\n")
  cat("Terms    :", length(x$selected),
      if (identical(x$select, "split")) "(selected on a held-out half)" else "",
      "\n")
  if (length(x$adjust)) cat("Adjusted :", paste(x$adjust, collapse = ", "), "\n")
  if (length(x$dropped)) {
    cat("Dropped  :", paste(x$dropped, collapse = ", "),
        "(not numeric or no variance)\n")
  }
  cat("p-values :", x$correction, "corrected\n\n")
  print(effects_table(x))
  invisible(x)
}

#' @rdname outcome_model
#' @export
summary.net_outcome_model <- function(object, ...) effects_table(object)

#' @rdname outcome_model
#' @export
plot.net_outcome_model <- function(x, ...) {
  d <- effects_table(x)
  ratio <- identical(x$family, "binomial")
  if (ratio) {
    d$estimate <- d$odds_ratio
    d$ci_lower <- d$or_lower
    d$ci_upper <- d$or_upper
  }
  d$term <- factor(d$term, levels = d$term[order(d$estimate)])
  d$sig  <- !is.na(d$p_adj) & d$p_adj < 0.05
  ref <- if (ratio) 1 else 0

  ggplot2::ggplot(d, ggplot2::aes(x = estimate, y = term)) +
    ggplot2::geom_vline(xintercept = ref, linetype = "dashed",
                        colour = "grey50") +
    # geom_errorbarh() is superseded and rewrites `height` to `width` with a
    # message; the horizontal orientation of geom_errorbar() is the current form.
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = ci_lower, xmax = ci_upper), orientation = "y",
      width = 0.2, colour = "#0072B2") +
    ggplot2::geom_point(ggplot2::aes(shape = sig), size = 2.6,
                        colour = "#0072B2", fill = "#0072B2") +
    ggplot2::scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 19),
                                name = sprintf("%s < 0.05", x$correction)) +
    # odds ratios are drawn on a log axis, where an odds ratio and its
    # reciprocal lie at the same distance from 1
    (if (ratio) ggplot2::scale_x_log10() else NULL) +
    ggplot2::labs(
      x = sprintf("%s (%s%% CI)", if (ratio) "Odds ratio" else "Estimate",
                  format(100 * (x$ci_level %||% 0.95))),
      y = NULL,
      title = sprintf("%s: %s", x$outcome, x$family)) +
    ggplot2::theme_minimal(base_size = 12)
}
