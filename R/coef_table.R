# Coefficient tables of the models that regress a choice among states or clusters on
# covariates: the transition regression (plain and mixed) and the covariate models of
# build_clusters() and build_mmm(). One table, printed by block, drawn as ruled HTML in a
# document and as a coefficient plot.

#' Coefficient table of a transition regression or a cluster covariate model
#'
#' The coefficients of a multinomial logit with their standard errors, Wald
#' intervals, odds ratios, p-values and significance stars, one row per
#' coefficient:
#'
#' * for a [transition_regression()], plain or mixed, the log odds of moving
#'   to a next state rather than to the baseline next state of its origin
#'   state (the first in order), per unit of a term, in one block per origin
#'   state;
#' * for the covariate model of [build_clusters()] or [build_mmm()] (fitted
#'   with `covariates`), the log odds of belonging to a cluster rather than to
#'   the reference cluster, in one block per cluster;
#' * for an [outcome_model()], its terms, as log odds for a binomial outcome
#'   and on the outcome's scale for a Gaussian one;
#' * for a [build_mlvar()] fit, the fixed lagged (temporal) coefficients, in
#'   one block per outcome variable.
#'
#' The table is an addition: [effects_table()], [coefs()] and the results of
#' these functions are unchanged.
#'
#' `print()` gives the table by block, and `print(x, html = TRUE)` opens it
#' as a page in the viewer or the browser. In an R Markdown or Quarto
#' document a chunk that returns the table sets it as a ruled table, as the
#' latents package sets its result tables: HTML with rules above and below
#' the table and under its header, a booktabs table in LaTeX, a Markdown
#' table elsewhere. `plot()` draws the estimates with their intervals.
#'
#' @param x A `net_transition_regression` or `net_transition_mixed` from
#'   [transition_regression()], or a `net_clustering` from [build_clusters()]
#'   or a `net_mmm` from [build_mmm()] fitted with `covariates` and a logit
#'   estimator, a `net_outcome_model` from [outcome_model()], or a
#'   `net_mlvar` from [build_mlvar()]. For the methods: a `net_coef_table`.
#' @param intercept Logical. Keep the intercepts. Default `FALSE`.
#' @param level Numeric. Coverage of the Wald interval. Default `0.95`.
#' @param adjust A method of [stats::p.adjust()], or `"none"` (default). It is
#'   applied once to the p-values of every row of the table (after the
#'   intercepts are dropped, unless `intercept = TRUE`), across all origin
#'   states or clusters together, not block by block. With a method other than `"none"`,
#'   the stars and the grey rows follow the adjusted p-values.
#' @param digits For `print()`: decimals of the estimates. Default `2`;
#'   p-values are shown to three significant digits, below 0.001 as
#'   `< 0.001`.
#' @param html For `print()`: `TRUE` writes the table as an HTML page and
#'   opens it in the viewer or the browser (in a session that is not
#'   interactive it says where the file is). Default `FALSE`.
#' @param file For `print(html = TRUE)`: the HTML file to write. `NULL`
#'   (default) writes a temporary file.
#' @param title For `print(html = TRUE)`, `knit_print()` and `plot()`: the
#'   title. `NULL` (default) names the model.
#' @param options For `knit_print()`: the chunk options, passed by knitr.
#' @param ... Unused.
#'
#' @return An object of class `net_coef_table`: a data frame with one row per
#'   coefficient. For a transition regression its columns are `from` (origin
#'   state), `to` (next state) and `baseline` (the next state the log odds are
#'   taken against); for a cluster covariate model `cluster` and `reference`
#'   (the reference cluster); for an outcome model and an mlVAR fit `outcome`
#'   (and `predictor` for mlVAR). Then `term`, `estimate`, `std_error`,
#'   `statistic` (z, or t for a Gaussian outcome model without groups),
#'   `lower`, `upper` (the interval), `odds_ratio` (logit models only), `p`,
#'   `p_adjusted` (with `adjust`) and `stars` (`"***"` below 0.001,
#'   `"**"` below 0.01, `"*"` below 0.05). The attribute `blocks` describes
#'   each origin state or cluster. `print()` returns `x` invisibly, `plot()`
#'   a ggplot.
#'
#' @details The standard errors are the square roots of the diagonal of the
#'   inverse information matrix at the estimates. For an origin state fitted with the penalized estimator
#'   the curvature of its normal(0, 5) prior is added, so they are the
#'   standard deviations of the normal approximation to the posterior; for the
#'   bias-reduced estimator they are those of [brglm2::brmultinom()]; for a
#'   mixed fit those of the fixed effects from glmmTMB; for a cluster
#'   covariate model, an outcome model and an mlVAR fit those the fit reports.
#'   The intervals and p-values use the normal distribution, except for a
#'   Gaussian outcome model without groups, which uses t on its residual
#'   degrees of freedom, as [stats::glm()] does. In a plain transition regression they treat the
#'   transitions as independent, so its intervals are too narrow when actors
#'   differ; [transition_effects()] gives intervals from resampling actors,
#'   on the probability scale.
#'
#'   Read every row against its baseline: a coefficient compares two next
#'   states (or two clusters), so a change in the baseline moves every row of
#'   its block.
#'
#' @examples
#' net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
#'                   time = "Time")
#' fit <- transition_regression(net, covariates = "Achiever", actor = "Group")
#' coefficients <- coef_table(fit)
#' coefficients
#' plot(coefficients)
#'
#' @seealso [transition_regression()], [transition_effects()],
#'   [build_clusters()], [build_mmm()], [outcome_model()], [build_mlvar()]
#' @export
coef_table <- function(x, intercept = FALSE, level = 0.95, adjust = "none") {
  stopifnot(
    "`intercept` must be TRUE or FALSE" = isTRUE(intercept) || isFALSE(intercept),
    "`level` must be a single number between 0 and 1" =
      is.numeric(level) && length(level) == 1L && level > 0 && level < 1)
  adjust <- match.arg(adjust, c("none", stats::p.adjust.methods))
  if (inherits(x, c("net_transition_regression", "net_transition_mixed"))) {
    parts <- .ct_transition_rows(x)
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
  out$stars <- ifelse(is.na(tested), "", ifelse(tested < 0.001, "***",
                      ifelse(tested < 0.01, "**", ifelse(tested < 0.05, "*", ""))))
  rownames(out) <- NULL
  structure(out, class = c("net_coef_table", "data.frame"), blocks = parts$blocks, block = parts$block,
            block_label = parts$block_label, labels = parts$labels, model = parts$model,
            scale = parts$scale, link = parts$link %||% "logit", df = df,
            level = level, adjust = adjust)
}

# A transition regression: one block per origin state, a row per next state and term.
.ct_transition_rows <- function(x) {
  mixed <- inherits(x, "net_transition_mixed")
  rows <- stats::coef(x)
  rows$std_error <- if (!nrow(rows)) numeric(0) else unlist(lapply(unique(rows$from), function(s) {
    block <- rows[rows$from == s, , drop = FALSE]
    se <- if (mixed) .ct_mixed_se(x$fits[[s]]) else .ct_plain_se(x$fits[[s]])
    unname(se[paste(block$to, block$term, sep = ":")])
  }))
  fitted <- summary(x)
  fitted <- fitted[fitted$from %in% rows$from, , drop = FALSE]
  two <- function(v) formatC(v, format = "f", digits = 2)
  baseline <- rows$baseline[match(fitted$from, rows$from)]
  note <- sprintf("%d transitions; baseline %s", fitted$transitions, baseline)
  note <- if (mixed) paste0(note, sprintf("; SD actor %s, unit %s", two(fitted$sd_actor), two(fitted$sd_unit))) else
    paste0(note, ifelse(fitted$estimator %in% c("penalized", "firth"), sprintf("; %s estimator", fitted$estimator), ""))
  list(rows = rows, block = "from", block_label = "From", labels = c("to", "term"),
       scale = "log odds against the baseline next state", link = "logit",
       blocks = data.frame(block = fitted$from, title = paste("From", fitted$from), note = note),
       model = sprintf("%stransition regression on %s", if (mixed) "mixed " else "",
                       paste(x$covariates, collapse = ", ")))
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
.ct_plain_se <- function(f) {
  if (isTRUE(f$empty) || !is.null(f$single)) return(numeric(0))
  if (inherits(f, "brmultinom")) {
    loadNamespace("brglm2")
    v <- stats::vcov(f)
  } else {
    information <- .ct_information(f)
    # the penalty decay * sum(beta^2) adds 2 * decay to every diagonal element
    if (isTRUE(f$decay > 0)) diag(information) <- diag(information) + 2 * f$decay
    v <- tryCatch(solve(information), error = function(e) {
      matrix(NA_real_, nrow(information), ncol(information), dimnames = dimnames(information))
    })
  }
  se <- sqrt(pmax(diag(v), 0))
  # two next states: brglm2 names the coefficients by term alone
  if (!grepl(":", names(se)[1L], fixed = TRUE)) names(se) <- paste(f$lev[2L], names(se), sep = ":")
  se
}

# The information of a multinomial logit fitted on counts, coefficients ordered by next
# state (all terms of one, then the next), named "to:term".
.ct_information <- function(f) {
  loadNamespace("nnet")
  z <- stats::model.matrix(f)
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
.ct_mixed_se <- function(f) {
  if (is.null(f$beta)) return(numeric(0))
  rows <- .tm_coef_row(f)
  d <- data.frame(row.names = 1L)
  for (v in f$covariates) d[[v]] <- if (v %in% names(f$xlevels)) factor(f$xlevels[[v]][1L], levels = f$xlevels[[v]]) else 0
  columns <- paste0("X", colnames(.tm_design(f$to_levels[1L], d, f$covariates, f$to_levels)))
  se <- sqrt(pmax(diag(f$vcov), 0))[columns]
  stats::setNames(unname(se), paste(rows$to, rows$term, sep = ":"))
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
                          "<body style=\"font-family: Georgia, 'Times New Roman', serif; margin: 2em;\">",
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
