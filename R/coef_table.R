# Coefficient tables of the models that regress a choice among states or clusters on
# covariates: the transition regression (plain and mixed) and the covariate models of
# build_clusters() and build_mmm(). One table, printed by block, drawn as ruled HTML in a
# document and as a coefficient plot.

#' Tabulate the coefficients of a regression on transitions, clusters or outcomes
#'
#' @description
#' `coef_table()` puts the coefficients of a fitted model in one table, with one
#' row per coefficient and its standard error, confidence interval, p-value and,
#' for a logit model, odds ratio. The table prints in blocks, one per part of the
#' model, becomes a formatted table in an R Markdown or Quarto document, and can
#' be drawn as a figure. Use it to report a model in full.
#'
#' For a transition regression, first read the results as probabilities with
#' [transition_effects()]. A coefficient compares two next states with each other,
#' so its sign does not say whether a transition becomes more or less likely; see
#' *How to read a coefficient*.
#'
#' @param x A fitted model: a [transition_regression()], with or without
#'   random intercepts; a [build_clusters()] or [build_mmm()] result fitted with
#'   `covariates` and an estimator other than `"chisq"`, which gives no
#'   coefficients; an [outcome_model()]; or a [build_mlvar()] fit. For the
#'   methods, the table that `coef_table()` returns.
#' @param intercept Whether to keep the intercepts (default `FALSE`). An
#'   intercept describes the case where every numeric covariate is 0 and every
#'   categorical one is at its reference level, which is often not of interest.
#' @param level Coverage of the confidence interval (default 0.95).
#' @param adjust The correction of the p-values for the number of coefficients: a
#'   method of [stats::p.adjust()] such as `"holm"` or `"BH"`, or `"none"`
#'   (default). It covers all rows of the table together, not each block on its
#'   own, and adds the column `p_adjusted`, which then decides the stars. The
#'   intervals are not adjusted. Without a correction, about 5% of the
#'   coefficients that are truly 0 have a star.
#' @param baseline For a transition regression, the next state that the others are
#'   compared with in each block. `"first"` (default) takes the first one in the
#'   order of the network's states, however rare it is. `"common"` takes the most
#'   common next state of each origin state, which gives more precise comparisons
#'   when the first one is rare. The model stays the same; only the comparisons
#'   change.
#' @param min_count For a transition regression, the number of times a
#'   transition must occur for its coefficients to be shown (default 0, all). A
#'   coefficient of a transition that occurs a few times can be very large and
#'   still have a small p-value. When the baseline itself is rarer than this, the
#'   whole block is left out; `baseline = "common"` avoids that.
#' @param significant `TRUE` keeps only the coefficients with a star. Default
#'   `FALSE`. The p-values are those of the full table, and a coefficient that is
#'   left out is not shown to be 0.
#' @param style The look of the formatted table in an HTML document and of
#'   `print(html = TRUE)`. `"plain"` (default) is one ruled table. `"bars"` groups
#'   the rows under a heading for each origin state, cluster or outcome, adds a bar
#'   for each estimate, blue above 0 and red below, and sets a separate table for
#'   each term of a transition regression. The longest bar of each table is its
#'   largest estimate, so bars cannot be compared between tables. Printing to the
#'   console and other document formats use the plain table.
#' @param digits For `print()`: the number of decimals (default 2). The p-values
#'   always have three significant digits, and those below 0.001 are shown as
#'   `< 0.001`.
#' @param html For `print()`: `TRUE` opens the table as a web page in the viewer
#'   or browser, from where it can be copied into a text. In a session that is
#'   not interactive the page is written and its location reported. Default
#'   `FALSE`.
#' @param file For `print(html = TRUE)`: the file to write. `NULL` (default)
#'   uses a temporary file.
#' @param title The title of the formatted table and of the figure. `NULL`
#'   (default) names the model.
#' @param options For documents: the chunk options, which knitr supplies.
#' @param ... Not used.
#'
#' @return A `net_coef_table`, a data frame with one row per coefficient. The
#' first columns say which coefficient it is and depend on the model:
#' \describe{
#'   \item{Transition regression}{`from`, the origin state; `to`, the next
#'     state; and `baseline`, the next state it is compared with, chosen with the
#'     argument `baseline`.}
#'   \item{Clusters}{`cluster`, and `reference`, the cluster it is compared
#'     with.}
#'   \item{Outcome model}{`outcome`, the name of the outcome.}
#'   \item{Multilevel VAR}{`outcome`, and `predictor`, the variable whose earlier
#'     value predicts it. The term adds the lag, as in `happy (lag 1)`.}
#' }
#' The other columns are the same for all models:
#' \describe{
#'   \item{`term`}{The covariate. For a categorical covariate the level is added
#'     to its name, so `AchieverLow` compares low achievers with the reference
#'     level.}
#'   \item{`estimate`}{The coefficient. In a logit model it is the change in
#'     the log odds for one unit of the covariate, or for its level against the
#'     reference level. In an outcome model of a numeric outcome and in a
#'     multilevel VAR it is the change in the outcome itself.}
#'   \item{`std_error`}{The standard error of the coefficient. See *Standard
#'     errors*.}
#'   \item{`statistic`}{The estimate divided by its standard error.}
#'   \item{`lower`, `upper`}{The confidence interval of the estimate.}
#'   \item{`odds_ratio`}{Only for logit models: `exp(estimate)`, the number the
#'     odds are multiplied by for one unit of the covariate. 1 means no change.
#'     It is a ratio of odds and not of probabilities, so an odds ratio of 2 does
#'     not mean twice as likely.}
#'   \item{`p`}{The p-value of the test that the coefficient is 0.}
#'   \item{`p_adjusted`}{Only with `adjust`: the corrected p-value.}
#'   \item{`stars`}{`"***"` for a p-value below 0.001, `"**"` below 0.01, `"*"`
#'     below 0.05.}
#' }
#' The interval, the test and the stars are missing when the standard error
#' cannot be computed. `print()` returns the table invisibly and `plot()` a
#' ggplot.
#'
#' A model without covariates gives a table without rows, unless
#' `intercept = TRUE`. Another object, or a
#' clustering without a covariate model, raises an error of class
#' `nestimate_bad_input`, and so do `plot()` of a table without rows, and
#' `baseline` or `min_count` for a model other than a transition regression.
#'
#' @section How to read a coefficient:
#' In the example, `progress` runs from close to 0 at the start of a program to 1
#' at its end. From Disengaged, the coefficient for the next state Average is
#' -1.58 with the baseline Active, an odds ratio of 0.21. Late in the program the
#' odds that a disengaged student moves to Average rather than to Active are
#' about a fifth of what they are at the start.
#'
#' The sign alone can mislead. The coefficient for staying Disengaged is -0.26,
#' which seems to say that staying becomes less likely. The predicted probability
#' of staying in fact rises, from 0.37 at a progress of 0.1 to 0.58 at the end. The
#' coefficient is negative only because the move to Active, the baseline, increases
#' even more in proportion. [transition_effects()] gives such probabilities.
#'
#' Every row of a block is compared with the same baseline, so another baseline
#' would change all of them, although the model is the same. In a clustering, the
#' reference cluster has this role.
#'
#' A coefficient without a star is not shown to be 0. Its interval gives the
#' values that fit the data.
#'
#' @section Standard errors:
#' \describe{
#'   \item{Transition regression without `actor`}{The usual ones of a
#'     multinomial logit, which treat the transitions as independent. For a state
#'     fitted with the penalty they take it into account.}
#'   \item{Transition regression with `actor`}{Clustered by actor (Liang &
#'     Zeger, 1986). The estimates are the same, and the standard errors allow
#'     for the likeness of one actor's transitions. They are often too small with
#'     few actors, and missing for a state that only one actor leaves, with a
#'     warning of class `nestimate_few_actors`. When a next state never occurs at
#'     some value of a covariate, the actors cannot differ there and the
#'     clustered error becomes far too small. In an origin state fitted with
#'     `"penalized"` or `"firth"`, or where maximum likelihood has no finite
#'     estimate, the larger of the clustered and the usual one is therefore
#'     given.}
#'   \item{Mixed transition regression}{Those of the fixed coefficients, which
#'     describe a typical actor. The random intercepts already allow for the
#'     likeness of one actor's sequences.}
#'   \item{Clusters, outcome model, multilevel VAR}{Those the fitted model
#'     reports. In a clustering they take the clusters as known, although the
#'     clusters were found in the same data.}
#' }
#' The intervals and tests use the normal distribution. An outcome model of a
#' numeric outcome without groups uses the t distribution with its residual
#' degrees of freedom.
#'
#' @section The figure:
#' `plot()` draws every estimate with its interval, in one panel per origin
#' state, cluster or outcome. The dotted line marks 0, no association. Estimates
#' without a star are faded. In a transition regression, colour and shape show the
#' term.
#'
#' @references
#' Liang, K.-Y., & Zeger, S. L. (1986). Longitudinal data analysis using
#' generalized linear models. \emph{Biometrika}, 73(1), 13-22.
#' \doi{10.1093/biomet/73.1.13}
#'
#' @examples
#' # does the next engagement state depend on how far the program has progressed?
#' net <- build_ftna(trajectories)
#' fit <- transition_regression(net, covariates = "progress")
#' coef_table(fit)
#'
#' # p-values corrected for the six coefficients of the table
#' coef_table(fit, adjust = "holm")
#'
#' # against the most common next state, only the coefficients with a star
#' coef_table(fit, baseline = "common", min_count = 10, significant = TRUE)
#'
#' # the estimates with their intervals, one panel per origin state
#' plot(coef_table(fit))
#'
#' @seealso [transition_effects()] for the same model as differences in
#'   probability; [transition_regression()], [build_clusters()], [build_mmm()],
#'   [outcome_model()] and [build_mlvar()] for the models.
#' @export
coef_table <- function(x, intercept = FALSE, level = 0.95, adjust = "none", baseline = c("first", "common"),
                       min_count = 0, significant = FALSE, style = c("plain", "bars")) {
  baseline <- match.arg(baseline)
  style <- match.arg(style)
  stopifnot(
    "`min_count` must be a single number, 0 or more" =
      is.numeric(min_count) && length(min_count) == 1L && !is.na(min_count) && min_count >= 0,
    "`significant` must be TRUE or FALSE" = isTRUE(significant) || isFALSE(significant),
    "`intercept` must be TRUE or FALSE" = isTRUE(intercept) || isFALSE(intercept),
    "`level` must be a single number between 0 and 1" =
      is.numeric(level) && length(level) == 1L && level > 0 && level < 1)
  adjust <- match.arg(adjust, c("none", stats::p.adjust.methods))
  regression <- inherits(x, c("net_transition_regression", "net_transition_mixed"))
  if (!regression && inherits(x, c("net_clustering", "net_mmm", "net_outcome_model", "net_mlvar")) &&
      (baseline != "first" || min_count > 0)) {
    stop(errorCondition("`baseline` and `min_count` are for a transition regression (transition_regression()).",
                        class = "nestimate_bad_input", call = NULL))
  }
  if (regression) {
    parts <- .ct_transition_rows(x, baseline, min_count)
  } else if (inherits(x, c("net_clustering", "net_mmm"))) {
    parts <- .ct_cluster_rows(x)
  } else if (inherits(x, "net_outcome_model")) {
    parts <- .ct_outcome_rows(x)
  } else if (inherits(x, "net_mlvar")) {
    parts <- .ct_mlvar_rows(x)
  } else {
    stop(errorCondition(paste(
      "`x` must be a transition regression (transition_regression()), a clustering fitted with",
      "`covariates` (build_clusters(), build_mmm()), an outcome_model() or a build_mlvar() fit."),
      class = "nestimate_bad_input", call = NULL))
  }
  out <- parts$rows
  if (!isTRUE(intercept)) out <- out[out$term != "(Intercept)", , drop = FALSE]
  # the reference distribution of the model's own test: t on its residual degrees of
  # freedom for a Gaussian glm, the normal otherwise
  df <- parts$df %||% Inf
  q <- stats::qt(1 - (1 - level) / 2, df)
  out$statistic <- out$estimate / out$std_error
  out$lower <- out$estimate - q * out$std_error
  out$upper <- out$estimate + q * out$std_error
  if (identical(parts$link, "logit")) out$odds_ratio <- exp(out$estimate)
  out$p <- 2 * stats::pt(-abs(out$statistic), df)
  if (adjust != "none") out$p_adjusted <- stats::p.adjust(out$p, method = adjust)
  tested <- if (adjust != "none") out$p_adjusted else out$p
  out$stars <- as.character(ifelse(is.na(tested), "", ifelse(tested < 0.001, "***",
                                   ifelse(tested < 0.01, "**", ifelse(tested < 0.05, "*", "")))))
  # how many coefficients each displayed table of style "bars" was chosen from
  tested_rows <- table(factor(if (parts$block == "from") out$term else rep("", nrow(out)),
                              levels = unique(if (parts$block == "from") out$term else "")))
  if (significant) out <- out[out$stars != "", , drop = FALSE]
  rownames(out) <- NULL
  structure(out, class = c("net_coef_table", "data.frame"), style = style, significant = significant,
            tested = tested_rows, headings = parts$headings, blocks = parts$blocks, block = parts$block,
            block_label = parts$block_label, labels = parts$labels, model = parts$model,
            scale = parts$scale, link = parts$link %||% "logit", df = df,
            level = level, adjust = adjust)
}

# A transition regression: one block per origin state, a row per next state and term.
.ct_transition_rows <- function(x, baseline = "first", min_count = 0) {
  mixed <- inherits(x, "net_transition_mixed")
  rows <- stats::coef(x)
  counts <- table(from = as.character(x$transitions$from), to = as.character(x$transitions$to))
  blocks <- lapply(unique(rows$from), function(s) {
    block <- rows[rows$from == s, , drop = FALSE]
    levels <- c(block$baseline[1L], unique(block$to))
    base <- if (baseline == "common") levels[which.max(counts[s, levels])] else levels[1L]
    block <- .ct_rebase(block, base)
    se <- if (mixed) .ct_mixed_se(x$fits[[s]], x$transitions[x$transitions$from == s, , drop = FALSE], base) else
      .ct_plain_se(x$fits[[s]], .ct_clusters(x, s), base)
    block$std_error <- unname(se[paste(block$to, block$term, sep = ":")])
    if (min_count > 0) block <- block[pmin(counts[s, block$to], counts[s, base]) >= min_count, , drop = FALSE]
    block
  })
  rows <- if (length(blocks)) do.call(rbind, blocks) else cbind(rows, std_error = numeric(0))
  if (!mixed && !is.null(x$actor) && !identical(x$actor, "sequence")) {
    one <- intersect(.tr_single_actor(x$transitions, x$actor), rows$from)
    if (length(one)) {
      warning(warningCondition(sprintf(
        "All departures from %s come from one `%s`: standard errors clustered by it cannot be computed.",
        paste(one, collapse = ", "), x$actor), class = "nestimate_few_actors"))
    }
  }
  fitted <- summary(x)
  fitted <- fitted[fitted$from %in% rows$from, , drop = FALSE]
  two <- function(v) formatC(v, format = "f", digits = 2)
  compared <- rows$baseline[match(fitted$from, rows$from)]
  note <- sprintf("%d transitions; baseline %s", fitted$transitions, compared)
  note <- if (mixed) paste0(note, sprintf("; SD actor %s, unit %s", two(fitted$sd_actor), two(fitted$sd_unit))) else
    paste0(note, ifelse(fitted$estimator %in% c("penalized", "firth"), sprintf("; %s estimator", fitted$estimator), ""))
  list(rows = rows, block = "from", block_label = "From", labels = c("to", "term"),
       headings = .ct_headings(x$fits, unique(rows$term)),
       scale = if (baseline == "common") "log odds against the baseline, the most common next state" else
         "log odds against the baseline next state", link = "logit",
       blocks = data.frame(block = fitted$from, title = sprintf("From %s", fitted$from), note = note),
       model = sprintf("%stransition regression on %s", if (mixed) "mixed " else "",
                       paste(x$covariates, collapse = ", ")))
}

# The heading of each term's table: a level of a categorical covariate names the level it is
# compared with. A term keeps its own name when the states do not share that level.
.ct_headings <- function(fits, terms) {
  labels <- unlist(lapply(unname(fits), function(f) {
    unlist(unname(Map(function(covariate, levels) {
      stats::setNames(sprintf("%s: %s (against %s)", covariate, levels[-1L], levels[1L]), paste0(covariate, levels[-1L]))
    }, names(f$xlevels), f$xlevels)))
  }))
  vapply(stats::setNames(nm = terms), function(term) {
    label <- unique(unname(labels[names(labels) == term]))
    if (length(label) == 1L) label else term
  }, character(1))
}

# One state's coefficients against another baseline: b(to) - b(baseline), where the old
# baseline has the coefficient 0.
.ct_rebase <- function(block, base) {
  old <- block$baseline[1L]
  if (identical(base, old)) return(block)
  of_base <- block[block$to == base, , drop = FALSE]
  shift <- of_base$estimate[match(block$term, of_base$term)]
  moved <- block$to == base
  block$estimate <- ifelse(moved, -shift, block$estimate - shift)
  block$to[moved] <- old
  block$baseline <- base
  # the old baseline comes first, as it does among the states
  block[order(match(block$term, unique(block$term)), block$to != old), , drop = FALSE]
}

# The same change as a matrix on the coefficients of one term: a row per next state other
# than `base`, a column per next state other than the old baseline levels[1].
.ct_contrast <- function(levels, base) {
  full <- rbind(0, diag(length(levels) - 1L))
  rownames(full) <- levels
  others <- setdiff(levels, base)
  full[others, , drop = FALSE] - full[rep(base, length(others)), , drop = FALSE]
}

# A cluster covariate model: one block per cluster against the reference, a row per term.
.ct_cluster_rows <- function(x) {
  cov <- x$covariates
  if (is.null(cov)) {
    stop(errorCondition("The clustering has no covariate model; fit it with `covariates`.",
                        class = "nestimate_bad_input", call = NULL))
  }
  if (is.null(cov$coefficients)) {
    stop(errorCondition(sprintf(paste(
      "coef_table() reads the coefficients of a logit covariate model (estimator = \"auto\", \"firth\" or",
      "\"multinom\"); this one used estimator = \"%s\", which estimates none."), cov$fit$method %||% "chisq"),
      class = "nestimate_bad_input", call = NULL))
  }
  coefficients <- cov$coefficients
  reference <- as.character(cov$fit$reference_cluster)
  rows <- data.frame(cluster = as.character(coefficients$cluster), reference = reference,
                     term = coefficients$variable, estimate = coefficients$estimate,
                     std_error = coefficients$std_error)
  clusters <- unique(rows$cluster)
  list(rows = rows, block = "cluster", block_label = "Cluster", labels = "term",
       scale = "log odds against the reference cluster", link = "logit",
       blocks = data.frame(block = clusters, title = paste("Cluster", clusters),
                           note = sprintf("against cluster %s", reference)),
       model = sprintf("covariate model of cluster membership (%s estimator)", cov$fit$method))
}

# An outcome model: one block, a row per term, read from the fit's own table.
.ct_outcome_rows <- function(x) {
  effects <- x$effects
  binomial <- identical(x$family, "binomial")
  rows <- data.frame(outcome = x$outcome, term = effects$term, estimate = effects$estimate,
                     std_error = effects$std_error)
  list(rows = rows, block = "outcome", block_label = "Outcome", labels = "term",
       blocks = data.frame(block = x$outcome, title = paste("Outcome", x$outcome),
                           note = sprintf("%s units%s", format(x$n, big.mark = ","),
                                          if (isTRUE(x$mixed)) sprintf(" in %d groups", x$n_groups) else "")),
       scale = if (binomial) sprintf("log odds of %s", x$outcome) else sprintf("change in %s", x$outcome),
       link = if (binomial) "logit" else "identity",
       df = if (!binomial && !isTRUE(x$mixed)) stats::df.residual(x$model) else Inf,
       model = sprintf("%s%s outcome model of %s", if (isTRUE(x$mixed)) "mixed " else "", x$family, x$outcome))
}

# An mlVAR fit: the fixed lagged (temporal) coefficients, one block per outcome.
.ct_mlvar_rows <- function(x) {
  coefficients <- attr(x, "coefs")
  rows <- data.frame(outcome = as.character(coefficients$outcome), predictor = as.character(coefficients$predictor),
                     term = paste0(coefficients$predictor, " (lag ", attr(x, "lag") %||% 1L, ")"),
                     estimate = coefficients$beta, std_error = coefficients$se)
  outcomes <- unique(rows$outcome)
  list(rows = rows, block = "outcome", block_label = "Outcome", labels = "predictor",
       blocks = data.frame(block = outcomes, title = paste("Outcome", outcomes),
                           note = sprintf("%s observations of %s subjects", format(attr(x, "n_obs"), big.mark = ","),
                                          attr(x, "n_subjects"))),
       scale = "within-person lagged effect", link = "identity",
       model = sprintf("multilevel VAR (lag %s)", attr(x, "lag") %||% 1L))
}

# Standard errors of a plain origin state's coefficients, named "to:term" as coef() rows.
.ct_plain_se <- function(f, clusters = NULL, base = f$lev[1L]) {
  if (isTRUE(f$empty) || !is.null(f$single)) return(numeric(0))
  # on the standardized covariates of the fit, where a covariate far from 0 (a year) is not
  # collinear with the intercept, then to the original units, one block per next state
  terms <- if (inherits(f, "brmultinom")) f$coefNames else f$vcoefnames
  back <- solve(.tr_unit_matrix(terms, f$standardizer %||% list(center = numeric(0), scale = numeric(0))))
  if (inherits(f, "brmultinom")) {
    loadNamespace("brglm2")
    v <- as.matrix(stats::vcov(f))
  } else {
    information <- .ct_information(f, back)
    # the penalty decay * sum(beta^2) adds 2 * decay to every diagonal element
    if (isTRUE(f$decay > 0)) diag(information) <- diag(information) + 2 * f$decay
    # collinear covariates leave the information singular: its generalized inverse still
    # gives the coefficients that are determined, and the others are blanked below
    v <- tryCatch(solve(information), error = function(e) {
      structure(.tr_pseudo_inverse(information), dimnames = dimnames(information))
    })
  }
  all_back <- kronecker(.ct_contrast(f$lev, base), back)
  in_units <- function(v) sqrt(pmax(diag(all_back %*% v %*% t(all_back)), 0))
  se <- in_units(v)
  if (!is.null(clusters)) {
    clustered <- in_units(.ct_by_actor(v, f, clusters, back))
    # a next state never reached at some covariate value leaves the actors nothing to differ
    # in, and the clustered error shrinks towards zero: there the model's own is the least
    empty_cells <- inherits(f, "brmultinom") || isTRUE(f$decay > 0) || .tr_separated(f)
    se <- if (empty_cells) pmax(clustered, se) else clustered
  }
  se[!rep(.tr_estimable(stats::model.matrix(f)), times = length(f$lev) - 1L)] <- NA_real_
  stats::setNames(se, as.vector(outer(gsub("`", "", terms, fixed = TRUE), setdiff(f$lev, base),
                                      function(term, to) paste(to, term, sep = ":"))))
}

# One state's departures and the actor of each. NULL when the fit names no actor.
.ct_clusters <- function(x, state) {
  if (is.null(x$actor) || identical(x$actor, "sequence")) return(NULL)
  d <- x$transitions[x$transitions$from == state, , drop = FALSE]
  actor <- as.character(d[[x$actor]])
  list(data = d, actor = actor)
}

# The covariance clustered by actor (Liang & Zeger 1986): v S v, S the sum over actors of the
# outer product of the actor's score, times G / (G - 1) for G actors.
.ct_by_actor <- function(v, f, clusters, back) {
  d <- clusters$data
  z <- stats::model.matrix(stats::delete.response(stats::terms(f)), d, xlev = f$xlevels, contrasts.arg = f$contrasts)
  z <- z %*% back
  others <- f$lev[-1L]
  p <- .tr_predict_row(f, d, f$lev)
  scores <- do.call(cbind, lapply(others, function(to) z * ((as.character(d$to) == to) - p[, to])))
  by_actor <- rowsum(scores, clusters$actor)
  g <- nrow(by_actor)
  # the differences between actors cannot be read from one actor
  if (g < 2L) return(v * NA_real_)
  structure(v %*% crossprod(by_actor) %*% v * g / (g - 1), dimnames = dimnames(v))
}

# The information of a multinomial logit fitted on counts, coefficients ordered by next
# state (all terms of one, then the next), named "to:term".
.ct_information <- function(f, back = NULL) {
  loadNamespace("nnet")
  z <- stats::model.matrix(f)
  if (!is.null(back)) z <- structure(z %*% back, dimnames = dimnames(z))
  probs <- as.matrix(stats::fitted(f))
  # two next states: nnet gives the probability of the second only
  if (ncol(probs) == 1L) probs <- cbind(1 - probs, probs)
  w <- as.vector(f$weights)
  others <- f$lev[-1L]
  blocks <- lapply(seq_along(others), function(j) do.call(cbind, lapply(seq_along(others), function(l) {
    crossprod(z * as.vector(w * probs[, j + 1L] * ((j == l) - probs[, l + 1L])), z)
  })))
  information <- do.call(rbind, blocks)
  names <- as.vector(outer(colnames(z), others, function(term, to) paste(to, term, sep = ":")))
  dimnames(information) <- list(names, names)
  information
}

# Standard errors of a mixed origin state's fixed effects, named "to:term".
.ct_mixed_se <- function(f, departures, base = f$to_levels[1L]) {
  if (is.null(f$beta)) return(numeric(0))
  rows <- .tm_coef_row(f)
  d <- data.frame(row.names = 1L)
  for (v in f$covariates) d[[v]] <- if (v %in% names(f$xlevels)) factor(f$xlevels[[v]][1L], levels = f$xlevels[[v]]) else 0
  columns <- paste0("X", colnames(.tm_design(f$to_levels[1L], d, f$covariates, f$to_levels)))
  terms <- unique(rows$term)
  change <- kronecker(diag(length(terms)), .ct_contrast(f$to_levels, base))
  se <- sqrt(pmax(diag(change %*% f$vcov[columns, columns, drop = FALSE] %*% t(change)), 0))
  # a coefficient that collinear covariates leave undetermined has no standard error
  estimable <- .tr_estimable(.tm_covariate_matrix(.tm_as_levels(departures, f$xlevels), f$covariates))
  se[!rep(estimable, each = length(f$to_levels) - 1L)] <- NA_real_
  stats::setNames(se, as.vector(outer(setdiff(f$to_levels, base), terms, paste, sep = ":")))
}

.ct_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "< 0.001", formatC(p, format = "fg", digits = 3)))

# Numbers with a true minus sign, as in print.
.ct_number <- function(v, digits = 2L) {
  # rounded before the sign is read, so -0.004 is written 0.00, not -0.00
  r <- round(v, digits)
  r[!is.na(r) & r == 0] <- 0
  ifelse(is.na(v), "", gsub("-", "\u2212", formatC(r, format = "f", digits = digits), fixed = TRUE))
}

.ct_sentence <- function(v) paste0(toupper(substr(v, 1L, 1L)), substring(v, 2L))

.ct_escape <- function(v) {
  v <- gsub("&", "&amp;", as.character(v), fixed = TRUE)
  v <- gsub("<", "&lt;", v, fixed = TRUE)
  gsub(">", "&gt;", v, fixed = TRUE)
}

.ct_header <- function(x) {
  adjusted <- attr(x, "adjust") %||% "none"
  sprintf("%s%% %s intervals; * p < 0.05, ** p < 0.01, *** p < 0.001%s",
          format(100 * (attr(x, "level") %||% 0.95)), if (is.finite(attr(x, "df") %||% Inf)) "t" else "Wald",
          if (adjusted != "none") sprintf(" (%s-adjusted)", adjusted) else "")
}

# The displayed cells of every row, a character data frame with readable headers.
.ct_cells <- function(x, digits = 2L) {
  d <- structure(x, class = "data.frame")
  labels <- attr(x, "labels")
  shown <- d[labels]
  names(shown) <- c(to = "Next state", term = "Term", predictor = "Predictor")[labels]
  shown$Estimate <- .ct_number(d$estimate, digits)
  shown$SE <- .ct_number(d$std_error, digits)
  shown[[sprintf("%s%% CI", format(100 * (attr(x, "level") %||% 0.95)))]] <-
    sprintf("[%s, %s]", .ct_number(d$lower, digits), .ct_number(d$upper, digits))
  if (!is.null(d$odds_ratio)) shown[["Odds ratio"]] <- .ct_number(d$odds_ratio, digits)
  shown$p <- .ct_p(d$p)
  if (!is.null(d$p_adjusted)) shown[["p (adjusted)"]] <- .ct_p(d$p_adjusted)
  shown[[" "]] <- d$stars
  shown
}

#' @rdname coef_table
#' @export
print.net_coef_table <- function(x, digits = 2L, html = FALSE, file = NULL, title = NULL, ...) {
  if (isTRUE(html)) {
    file <- file %||% tempfile("coef_table", fileext = ".html")
    writeLines(enc2utf8(c("<!DOCTYPE html>", '<html><head><meta charset="utf-8"><title>Coefficient table</title></head>',
                          sprintf("<body style=\"font-family: %s; margin: 2em;\">",
                                  if (identical(attr(x, "style"), "bars")) "-apple-system, Helvetica, Arial, sans-serif" else
                                    "Georgia, 'Times New Roman', serif"),
                          .ct_html(x, title), "</body></html>")), file, useBytes = TRUE)
    if (interactive()) (getOption("viewer") %||% utils::browseURL)(file) else message("Table written to ", file)
    return(invisible(x))
  }
  cat(sprintf("Coefficients of the %s\n", attr(x, "model")))
  cat(sprintf("  %s; %s\n", attr(x, "scale"), .ct_header(x)))
  if (!nrow(x)) {
    cat("\n  No coefficients to show.\n")
    return(invisible(x))
  }
  cells <- .ct_cells(x, digits)
  block <- as.character(x[[attr(x, "block")]])
  blocks <- attr(x, "blocks")
  lapply(unique(block), function(b) {
    info <- blocks[blocks$block == b, , drop = FALSE]
    cat(sprintf("\n%s (%s)\n", info$title, info$note))
    print(cells[block == b, , drop = FALSE], row.names = FALSE, right = TRUE)
  })
  invisible(x)
}

# The displayed cells as a document shows them: the origin state or cluster first, then the
# columns of print(), aligned as latents aligns them (text left, intervals centred,
# numbers right, the stars a last column without a header).
.ct_document_cells <- function(x) {
  cells <- .ct_cells(x)
  block <- attr(x, "block")
  cells <- cbind(stats::setNames(data.frame(as.character(x[[block]])), attr(x, "block_label")), cells)
  n_text <- 1L + length(attr(x, "labels"))
  align <- c(rep("l", n_text), ifelse(grepl("% CI$", names(cells)[-seq_len(n_text)]), "c", "r"))
  align[length(align)] <- "l"
  list(cells = cells, labels = c(names(cells)[-ncol(cells)], ""), align = align)
}

# The table as ruled HTML, as latents draws its result tables (.latents_html() and
# .latents_table_style() of the latents package): rules above and below the table and
# under its header, no vertical lines, font and colours of the page.
.ct_html <- function(x, title = NULL) {
  title <- title %||% paste("Coefficients of the", attr(x, "model"))
  if (!nrow(x)) return(sprintf("<p>%s: no coefficients to show.</p>", .ct_escape(title)))
  if (identical(attr(x, "style"), "bars")) return(.ct_bars_html(x, title))
  pieces <- .ct_document_cells(x)
  side <- c(l = "left", c = "center", r = "right")[pieces$align]
  row_of <- function(values, tag) {
    paste0("<tr>", paste0(sprintf("<%s style=\"text-align:%s;\">%s</%s>", tag, side,
                                  .ct_escape(values), tag), collapse = ""), "</tr>")
  }
  body <- vapply(seq_len(nrow(pieces$cells)), function(i) {
    row_of(vapply(pieces$cells, function(column) as.character(column[i]), character(1)), "td")
  }, character(1))
  paste(c(.ct_table_style(), "<div class=\"latents-table\">", "<table class=\"latents-table\">",
          sprintf("<caption>%s</caption>", .ct_escape(title)),
          paste0("<thead>", row_of(pieces$labels, "th"), "</thead>"),
          "<tbody>", body, "</tbody>", "</table>", "</div>",
          sprintf("<p class=\"latents-note\">%s; %s.</p>", .ct_escape(.ct_sentence(attr(x, "scale"))),
                  .ct_escape(.ct_header(x)))),
        collapse = "\n")
}

# Style "bars": the rows under a heading per block, a bar per estimate, one table per term
# of a transition regression.
.ct_bars_html <- function(x, title) {
  d <- structure(x, class = "data.frame")
  block <- attr(x, "block")
  split <- block == "from"
  tested <- attr(x, "tested")
  group <- if (split) as.character(d$term) else rep("", nrow(d))
  info <- attr(x, "blocks")
  number <- function(v) .ct_escape(.ct_number(v))
  p_of <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "&lt; 0.001", formatC(p, format = "f", digits = 3)))
  ratio <- !is.null(d$odds_ratio)
  adjusted <- !is.null(d$p_adjusted)
  headers <- c(c(to = "Next state", term = "Term", predictor = "Predictor")[[attr(x, "labels")[1L]]], "Estimate", "SE",
               sprintf("%s%% CI", format(100 * attr(x, "level"))), if (ratio) "Odds ratio", "p",
               if (adjusted) "p (adjusted)", "", "")
  one <- function(g) {
    k <- d[group == g, , drop = FALSE]
    count <- if (isTRUE(attr(x, "significant"))) {
      sprintf("<p class=\"count\">%d of %d coefficients with %s &lt; 0.05</p>", nrow(k), tested[[match(g, names(tested))]],
              if (adjusted) "adjusted p" else "p")
    } else ""
    heading <- .ct_escape(if (split) attr(x, "headings")[[g]] else title)
    if (!nrow(k)) return(paste0("<p class=\"caption\">", heading, "</p>", count))
    heading <- sprintf("<caption>%s</caption>", heading)
    size <- abs(k$estimate) / max(abs(k$estimate), na.rm = TRUE)
    width <- ifelse(is.finite(size), pmax(1, round(60 * size)), 0)
    below <- !is.na(k$estimate) & k$estimate < 0
    interval <- ifelse(is.na(k$lower), "", sprintf("[%s, %s]", number(k$lower), number(k$upper)))
    cells <- list(number(k$estimate), number(k$std_error), interval, if (ratio) number(k$odds_ratio), p_of(k$p),
                  if (adjusted) p_of(k$p_adjusted))
    cells <- do.call(paste0, lapply(Filter(Negate(is.null), cells), function(v) sprintf("<td>%s</td>", v)))
    rows <- sprintf(paste0("<tr%s><td class=\"to\">%s%s</td>%s<td class=\"star\">%s</td><td class=\"bar\">",
                           "<span style=\"width:%dpx;margin-left:%dpx;background:%s\"></span></td></tr>"),
                    ifelse(k$stars == "", " class=\"ns\"", ""), if (split) "&rarr; " else "",
                    .ct_escape(k[[attr(x, "labels")[1L]]]), cells, gsub("*", "&#42;", k$stars, fixed = TRUE),
                    as.integer(width), as.integer(ifelse(below, 60 - width, 60)),
                    ifelse(k$stars == "", "#c8c8c8", ifelse(below, "#D33F6A", "#4A6FE3")))
    blocks <- as.character(k[[block]])
    body <- unlist(lapply(unique(blocks), function(b) {
      i <- info[as.character(info$block) == b, , drop = FALSE]
      note <- if (split) paste("baseline:", k$baseline[blocks == b][1L]) else i$note
      c(sprintf("<tr class=\"group\"><td colspan=\"%d\"><b>%s</b> <span>%s</span></td></tr>", length(headers),
                .ct_escape(i$title), .ct_escape(note)), rows[blocks == b])
    }))
    paste0("<table>", heading, "<thead><tr>", paste0("<th>", headers, "</th>", collapse = ""), "</tr></thead><tbody>",
           paste(body, collapse = "\n"), "</tbody></table>", count)
  }
  paste(c(.ct_bars_style(), "<div class=\"nestimate-coef\">", vapply(if (split) names(tested) else "", one, ""),
          sprintf("<p class=\"note\">%s; %s.</p>", .ct_escape(.ct_sentence(attr(x, "scale"))),
                  gsub("*", "&#42;", .ct_escape(.ct_header(x)), fixed = TRUE)), "</div>"), collapse = "\n")
}

.ct_bars_style <- function() {
  paste(
    "<style>",
    ".nestimate-coef { overflow-x: auto; }",
    ".nestimate-coef table { border-collapse: collapse; font-size: 14px; font-variant-numeric: tabular-nums;",
    "margin: 1em 0 0.3em; border-top: 2px solid #222; border-bottom: 2px solid #222; width: auto; }",
    ".nestimate-coef caption, .nestimate-coef p.caption { caption-side: top; text-align: left; font-weight: 600;",
    "font-size: 1.2em; color: inherit; padding: 0 0 0.4em; }",
    ".nestimate-coef th { border-bottom: 2px solid #222; padding: 6px 12px; font-weight: 600; text-align: center; }",
    ".nestimate-coef th { min-width: 45px; }",
    ".nestimate-coef th:first-child { text-align: left; min-width: 150px; }",
    ".nestimate-coef th:nth-child(4) { min-width: 100px; }",
    ".nestimate-coef td { border-bottom: 1px solid #ccc; padding: 4px 12px; text-align: center; white-space: nowrap;",
    "font-weight: 600; }",
    ".nestimate-coef tr.ns td { color: #999; font-weight: 400; }",
    ".nestimate-coef tr.group td { text-align: left; background: #fafbfc; font-weight: 400; padding-top: 9px; }",
    ".nestimate-coef tr.group span { color: #666; font-size: 12px; margin-left: 8px; }",
    ".nestimate-coef td.to { text-align: left; padding-left: 22px; }",
    ".nestimate-coef td.star { text-align: left; padding: 4px 0; width: 30px; }",
    ".nestimate-coef td.bar { text-align: left; position: relative; padding: 4px 0; min-width: 121px; }",
    ".nestimate-coef td.bar span { display: inline-block; height: 10px; border-radius: 2px; }",
    ".nestimate-coef td.bar:before { content: \"\"; position: absolute; left: 60px; top: 4px; bottom: 4px;",
    "border-left: 1px solid #aaa; }",
    ".nestimate-coef p.count, .nestimate-coef p.note { color: #666; font-size: 13px; margin: 0 0 1.5em; }",
    "</style>", sep = "\n")
}

# The style of latents' result tables.
.ct_table_style <- function() {
  paste(
    "<style>",
    "div.latents-table { overflow-x: auto; }",
    "table.latents-table { width: auto; max-width: 100%; margin: 1em 0; border-collapse: collapse;",
    "border-top: 2px solid currentColor; border-bottom: 2px solid currentColor;",
    "font-variant-numeric: tabular-nums; }",
    "table.latents-table caption { caption-side: top; text-align: left; font-style: italic;",
    "color: inherit; padding: 0 0 0.5em; }",
    "table.latents-table thead th { font-weight: normal; border: 0;",
    "border-bottom: 1px solid currentColor; }",
    "table.latents-table th, table.latents-table td { padding: 0.3em 0.8em; white-space: nowrap; }",
    "table.latents-table td { border: 0; background: none; }",
    "p.latents-note { margin-top: -0.5em; font-size: 0.9em; }",
    "</style>", sep = "\n")
}

#' @rdname coef_table
#' @exportS3Method knitr::knit_print
knit_print.net_coef_table <- function(x, options = NULL, title = NULL, ...) {
  if (!nrow(x)) return(knitr::normal_print(x))
  if (knitr::is_html_output(excludes = c("markdown", "gfm"))) {
    return(knitr::asis_output(paste0("\n\n", .ct_html(x, title), "\n\n")))
  }
  pieces <- .ct_document_cells(x)
  format <- if (knitr::is_latex_output()) "latex" else "pipe"
  table <- do.call(knitr::kable, c(
    list(pieces$cells, format, col.names = pieces$labels, align = pieces$align, row.names = FALSE,
         caption = title %||% paste("Coefficients of the", attr(x, "model"))),
    if (identical(format, "latex")) list(booktabs = TRUE, linesep = "")))
  knitr::asis_output(paste0("\n\n", paste(table, collapse = "\n"), "\n\n"))
}

#' @rdname coef_table
#' @export
plot.net_coef_table <- function(x, title = NULL, ...) {
  d <- structure(x, class = "data.frame")
  if (!nrow(d)) {
    stop(errorCondition("The table has no coefficients to draw.", class = "nestimate_bad_input", call = NULL))
  }
  transition <- attr(x, "block") == "from"
  blocks <- attr(x, "blocks")
  d$panel <- factor(blocks$title[match(as.character(d[[attr(x, "block")]]), blocks$block)], levels = blocks$title)
  terms <- unique(d$term)
  label <- if (!transition) d$term else if (length(terms) > 1L) sprintf("%s (%s)", d$to, d$term) else d$to
  # one row per panel and label, the first at the top; the panel prefix keeps each
  # panel's rows its own and is stripped from the axis
  key <- paste(d$panel, label, sep = "\r")
  d$key <- factor(key, levels = rev(unique(key)))
  d$shown <- if (transition) factor(d$term, levels = terms) else d$panel
  d$significant <- d$stars != ""
  # terms are told apart by colour and shape; elsewhere the panel names the block, so one
  # colour and one shape
  colours <- stats::setNames(if (transition) rep_len(.okabe_ito, nlevels(d$shown)) else rep("#0072B2", nlevels(d$shown)),
                             levels(d$shown))
  shapes <- stats::setNames(if (transition) rep_len(.tr_shapes, nlevels(d$shown)) else rep(16L, nlevels(d$shown)),
                            levels(d$shown))
  ggplot2::ggplot(d, ggplot2::aes(.data$estimate, .data$key, colour = .data$shown, shape = .data$shown)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", colour = "#999999") +
    ggplot2::geom_segment(ggplot2::aes(x = .data$lower, xend = .data$upper, yend = .data$key, alpha = .data$significant),
                          linewidth = 0.8, show.legend = FALSE) +
    ggplot2::geom_point(ggplot2::aes(alpha = .data$significant), size = 2.8) +
    ggplot2::scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.3), guide = "none") +
    ggplot2::scale_colour_manual(values = colours, guide = if (transition) "legend" else "none") +
    ggplot2::scale_shape_manual(values = shapes,
                                guide = if (transition) "legend" else "none") +
    ggplot2::scale_y_discrete(labels = function(v) sub("^.*\r", "", v)) +
    ggplot2::facet_wrap(ggplot2::vars(.data$panel), scales = "free_y") +
    ggplot2::labs(x = sprintf("%s with %s%% interval (faded: not significant)", .ct_sentence(attr(x, "scale")),
                              format(100 * (attr(x, "level") %||% 0.95))),
                  y = NULL, colour = NULL, shape = NULL,
                  title = title %||% paste("Coefficients of the", attr(x, "model"))) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "top", panel.grid.minor = ggplot2::element_blank(),
                   plot.title = ggplot2::element_text(size = 12))
}
