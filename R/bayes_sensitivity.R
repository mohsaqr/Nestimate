# ---- Sensitivity of a Bayesian network comparison to its settings ----

#' How much do the results depend on the settings?
#'
#' @description
#' `bayes_sensitivity()` reruns a comparison from [bayes_compare()] or
#' [bayes_cooccurrence()] with one setting changed at a time. You can vary
#' choices such as the prior or the size of difference worth reporting, and see
#' which edges are flagged under each setting. Edges flagged under every
#' setting are robust. Edges that come and go depend on the choice and deserve
#' a more careful reading.
#'
#' @details
#' Each setting named in `...` changes on its own, while every other setting
#' stays as in the original comparison. The function refits the original
#' comparison with `seed`, and it uses `seed` for every changed run as well.
#' Because all runs share the same random draws, they differ only in the
#' setting that changed.
#'
#' That refit is the `"original"` run. It can differ from `x` in its Monte
#' Carlo parts when `x` used another seed or no seed. Later comparisons in the
#' sensitivity check are made against this refit, not against `x`.
#'
#' ## Settings you can vary
#'
#' * Shared settings: `prior`, `ci`, `draws`, and `actor` (pass `NA` for a
#'   comparison that treats every sequence or unit as independent).
#' * [bayes_compare()] settings: `mean_threshold` and `bound_threshold` for
#'   relative networks; `ratio_threshold`, `ratio_bound`, `min_count`, and
#'   `exposure` for frequency networks; `min_actors`, `prior_icc`, and
#'   `prior_spread` when the original comparison used `actor`.
#' * [bayes_cooccurrence()] settings: `ratio_threshold`, `min_pair`,
#'   `min_size`, `min_units`, and `size`.
#'
#' No other name is accepted. The message for a wrong name lists the settings
#' that the comparison accepts.
#'
#' @param x A result of [bayes_compare()] that holds one comparison (two
#'   networks, or a grouped network with two groups) or of
#'   [bayes_cooccurrence()]. Edge-betweenness comparisons are not supported.
#' @param ... The settings to vary, each a vector of values, such as
#'   `prior = c(0.1, 1, 2)`. At least one named setting is required.
#' @param seed An integer set before every run, including the original refit,
#'   so all runs use the same random draws. The default is `1`.
#' @param object A sensitivity result object returned by `bayes_sensitivity()`.
#' @param what For `summary()`, either `"runs"` (the default) or `"edges"`.
#' @param run For `summary()` and `plot()`, one run selected by its name in
#'   `x$runs$run` (such as `"ci = 0.9"`) or by its number. It returns that run's
#'   own comparison: `summary()` returns its edge or pair table with
#'   `sig_original`, the decision under the original settings, beside `sig`, and
#'   `plot()` draws its difference network. The default is `NULL`, which gives
#'   the overview of all runs.
#' @param type For `plot()`, either `"summary"` (the default) or `"edges"`. The
#'   summary plot draws one bar per run showing how many edges are flagged under
#'   the original settings only (on the left) and how many under the changed
#'   setting only (on the right). The edges plot draws a grid of every edge
#'   flagged in any run against every run.
#' @param title For `plot()`, the plot title.
#' @return
#' A list containing the sensitivity results for all runs.
#'
#' ## Tables and objects
#'
#' * `runs`: One row per run, including the refitted original run.
#' * `edges`: One row per edge flagged in any run, ordered by `runs_flagged`
#'   descending and then `edge`.
#' * `decisions`: A matrix of the edges flagged in any run by runs, with `1`
#'   for flagged higher in the first group, `-1` for flagged lower, and `0` for
#'   not flagged.
#' * `fits`: A named list of every run's full comparison, matching `runs$run`
#'   (such as `"original"` and `"ci = 0.9"`). Each entry is the object that
#'   [bayes_compare()] or [bayes_cooccurrence()] would return for that setting,
#'   so it prints, summarises, and plots in the same way.
#'
#' ## Columns of `runs`
#'
#' * `run`: The run label.
#' * `setting`: The name of the setting that changed, or `"original"` for the
#'   first run.
#' * `value`: The value used in the run, or `"original"` for the first run.
#' * `flagged`: The number of edges flagged in the run.
#' * `retained`: The number of edges flagged under the original settings and
#'   flagged again in the same direction.
#' * `removed`: The number of edges flagged under the original settings that
#'   are no longer flagged, or that are flagged in the other direction.
#' * `added`: The number of edges flagged in the run that were not flagged
#'   under the original settings.
#' * `original`: `TRUE` for the first run and `FALSE` otherwise.
#' * `original_value`: The value the setting had in the original comparison
#'   (`""` for the first run).
#'
#' ## Columns of `edges`
#'
#' * `edge`: The edge or pair label.
#' * `flagged_original`: Whether the edge was flagged under the original
#'   settings.
#' * `runs_flagged`: The number of runs in which the edge was flagged.
#' * `runs`: The total number of runs.
#' * `robust`: Whether the edge was flagged in every run.
#'
#' ## Methods
#'
#' `print()` summarises the sensitivity analysis, `summary()` returns `runs`
#' (or `edges` when `what = "edges"`), and `plot()` shows how many flagged
#' edges each change removes or adds (or which edges as a grid when
#' `type = "edges"`).
#' @references
#' Johnston, L. & Jendoubi, T. (2026). How Delivery Mode Reshapes Resource
#' Engagement: A Bayesian Differential Network Analysis. TNA Workshop 2026.
#' @seealso
#' [bayes_compare()], [bayes_cooccurrence()]
#' @examples
#' \donttest{
#' nets <- build_network(group_regulation_long, method = "relative",
#'                       actor = "Actor", action = "Action", time = "Time",
#'                       group = "Achiever")
#' fit <- bayes_compare(nets, seed = 1)
#' sens <- bayes_sensitivity(fit, prior = c(0.1, 1, 2),
#'                           mean_threshold = c(0.005, 0.02))
#' sens
#' plot(sens)
#' }
#' @export
bayes_sensitivity <- function(x, ..., seed = 1L) {
  vary <- list(...)
  # a grouped comparison of two networks holds one comparison: use it
  if (inherits(x, "net_bayes_group")) {
    if (length(x) != 1L) {
      stop(errorCondition(sprintf(
        "`x` holds %d comparisons; bayes_sensitivity() reruns one. Compare two groups.",
        length(x)), class = "nestimate_bad_input", call = NULL))
    }
    x <- x[[1L]]
  }
  is_cooc <- inherits(x, "net_bayes_cooc")
  if (!is_cooc && !inherits(x, "net_bayes")) {
    stop(errorCondition(
      "`x` must be a result of bayes_compare() (two networks) or bayes_cooccurrence().",
      class = "nestimate_bad_input", call = NULL))
  }
  if (inherits(x, "net_bayes") && !is.null(x$edge_betweenness)) {
    stop(errorCondition("Edge-betweenness comparisons are not supported.",
      class = "nestimate_bad_input", call = NULL))
  }
  if (length(vary) == 0L || is.null(names(vary)) || any(!nzchar(names(vary)))) {
    stop(errorCondition("Name the settings to vary, e.g. `prior = c(0.1, 1, 2)`.",
      class = "nestimate_bad_input", call = NULL))
  }
  .assert("`seed` must be a single number" = is.numeric(seed) && length(seed) == 1L)

  rate <- inherits(x, "net_bayes_rate")
  args <- if (is_cooc) {
    x$args
  } else {
    a <- list(x = x$x, y = x$y, actor = x$actor, prior = x$prior,
              draws = x$draws, ci = x$ci)
    if (rate) {
      # a numeric exposure is stored as type "numeric" with its two values
      a$exposure <- if (identical(x$exposure$type, "numeric")) {
        c(x$exposure$x, x$exposure$y)
      } else x$exposure$type %||% "sequences"
      a[c("ratio_threshold", "ratio_bound", "min_count")] <-
        list(x$ratio_threshold, x$ratio_bound, x$min_count)
    } else {
      a[c("mean_threshold", "bound_threshold")] <- list(x$mean_threshold, x$bound_threshold)
    }
    if (!is.null(x$actor)) {
      # a result saved before 1.3.12 holds no prior fields; its prior was ICC 1/21, spread 1.5
      a[c("min_actors", "prior_icc", "prior_spread")] <-
        list(x$min_actors, x$prior_icc %||% (1 / 21), x$prior_spread %||% 1.5)
    }
    a
  }
  fun <- if (is_cooc) bayes_cooccurrence else bayes_compare
  allowed <- c(setdiff(names(args), c("x", "y", "data", "field", "by", "group")), "actor")
  bad <- setdiff(names(vary), allowed)
  if (length(bad)) {
    stop(errorCondition(sprintf("Cannot vary %s. Settings that can be varied here: %s.",
                                paste0("`", bad, "`", collapse = ", "),
                                paste(sort(unique(allowed)), collapse = ", ")),
      class = "nestimate_bad_input", call = NULL))
  }

  decide <- function(fit) {
    if (is_cooc) {
      r <- fit$results
      stats::setNames(ifelse(r$sig, sign(log(r$ratio)), 0), paste(r$a, "-", r$b))
    } else {
      s <- fit$summary
      stats::setNames(ifelse(s$sig, sign(s$diff), 0), paste(s$from, "->", s$to))
    }
  }
  # one label per setting: a numeric exposure holds two values, written "12, 8"
  show <- function(v) if (is.null(v) || (length(v) == 1L && is.na(v))) "none" else
    paste(as.character(v), collapse = ", ")
  run <- function(a) {
    a$seed <- seed
    suppressMessages(do.call(fun, a))
  }

  fits <- list(run(args))
  base <- decide(fits[[1L]])
  labels <- "original"; params <- "original"; values <- "original"
  dec <- list(base)
  for (nm in names(vary)) {
    vals <- vary[[nm]]
    for (i in seq_along(vals)) {
      v <- vals[[i]]
      a <- args
      if (identical(nm, "actor") && (is.null(v) || is.na(v))) a["actor"] <- list(NULL) else a[[nm]] <- v
      fit <- run(a)
      fits[[length(fits) + 1L]] <- fit
      dec[[length(dec) + 1L]] <- decide(fit)
      params <- c(params, nm); values <- c(values, show(v))
      labels <- c(labels, paste(nm, "=", show(v)))
    }
  }

  keys <- unique(unlist(lapply(dec, names)))
  D <- vapply(dec, function(d) { out <- d[keys]; out[is.na(out)] <- 0; out }, numeric(length(keys)))
  D <- matrix(D, nrow = length(keys), dimnames = list(keys, labels))
  ever <- rowSums(D != 0) > 0
  D <- D[ever, , drop = FALSE]
  b <- D[, 1L]
  if (nrow(D) == 0L) b <- numeric(0)

  runs <- data.frame(
    setting = params, value = values,
    flagged = colSums(D != 0),
    retained = colSums(D != 0 & b != 0 & D == b),
    removed = colSums(b != 0 & D != b),
    added = colSums(D != 0 & b == 0),
    stringsAsFactors = FALSE)
  rownames(runs) <- NULL
  runs$original <- c(TRUE, rep(FALSE, nrow(runs) - 1L))
  runs$original_value <- c("", vapply(runs$setting[-1L], function(nm) {
    if (identical(nm, "actor")) show(args$actor) else show(args[[nm]])
  }, character(1)))

  edges <- data.frame(edge = rownames(D) %||% character(0), flagged_original = b != 0,
                      runs_flagged = as.numeric(rowSums(D != 0)),
                      runs = rep(ncol(D), nrow(D)), stringsAsFactors = FALSE)
  edges$robust <- edges$runs_flagged == edges$runs
  edges <- edges[order(-edges$runs_flagged, edges$edge), , drop = FALSE]
  rownames(edges) <- NULL

  names(fits) <- labels
  runs <- cbind(run = labels, runs, stringsAsFactors = FALSE)
  out <- list(runs = runs, edges = edges, decisions = D, fits = fits,
              comparison = if (is_cooc) "co-occurrence" else if (rate) "frequency" else "relative",
              groups = if (is_cooc) x$groups else c("x", "y"),
              seed = seed)
  class(out) <- "net_bayes_sensitivity"
  out
}


#' @rdname bayes_sensitivity
#' @export
print.net_bayes_sensitivity <- function(x, ...) {
  r <- x$runs; e <- x$edges
  unit <- if (identical(x$comparison, "co-occurrence")) "pairs" else "edges"
  cat(sprintf("Sensitivity Analysis, Bayesian %s comparison: %d runs, one setting changed per run\n",
              x$comparison, nrow(r)))
  cat(sprintf("  Flagged %s, original settings: %d  |  In every run: %d  |  In some runs only: %d\n\n",
              unit, r$flagged[1L], sum(e$robust), sum(!e$robust)))
  show <- r[-1L, , drop = FALSE]
  show <- data.frame(run = show$run, original = show$original_value, flagged = show$flagged,
                     retained = show$retained, removed = show$removed, added = show$added)
  print(show, row.names = FALSE)
  if (any(!e$robust)) {
    cat(sprintf("\n  %s not flagged in every run:\n", tools::toTitleCase(unit)))
    f <- e[!e$robust, , drop = FALSE]
    cat(paste0("    ", f$edge, " (", f$runs_flagged, " of ", f$runs, " runs)", collapse = "\n"), "\n")
  }
  cat("\n  Each run's comparison: summary(x, run = ) and plot(x, run = ).\n")
  invisible(x)
}


#' @rdname bayes_sensitivity
#' @export
summary.net_bayes_sensitivity <- function(object, what = c("runs", "edges"), run = NULL, ...) {
  if (!is.null(run)) {
    fit <- .bsens_get_run(object, run)
    tab <- summary(fit, ...)
    orig <- object$fits[[1L]]
    if (inherits(fit, "net_bayes_cooc")) {
      key <- paste(tab$a, "-", tab$b); okey <- paste(orig$results$a, "-", orig$results$b)
      osig <- orig$results$sig[match(key, okey)]
    } else {
      key <- paste(tab$from, "->", tab$to); okey <- paste(orig$summary$from, "->", orig$summary$to)
      osig <- orig$summary$sig[match(key, okey)]
    }
    osig[is.na(osig)] <- FALSE
    tab$sig_original <- osig
    return(tab)
  }
  what <- match.arg(what)
  if (identical(what, "runs")) object$runs else object$edges
}


#' One run of a sensitivity analysis, by name or number
#' @noRd
.bsens_get_run <- function(x, run) {
  if (is.null(x$fits)) {
    stop(errorCondition("This result keeps no fits; rerun bayes_sensitivity().",
      class = "nestimate_bad_input", call = NULL))
  }
  ok <- (is.character(run) && length(run) == 1L && run %in% names(x$fits)) ||
    (is.numeric(run) && length(run) == 1L && run >= 1 && run <= length(x$fits) && run == round(run))
  if (!ok) {
    stop(errorCondition(sprintf("`run` must be one of: %s (or a number from 1 to %d).",
                                paste0("\"", names(x$fits), "\"", collapse = ", "), length(x$fits)),
      class = "nestimate_bad_input", call = NULL))
  }
  x$fits[[run]]
}


#' @rdname bayes_sensitivity
#' @export
plot.net_bayes_sensitivity <- function(x, type = c("summary", "edges"), title = NULL,
                                       run = NULL, ...) {
  if (!is.null(run)) {
    fit <- .bsens_get_run(x, run)
    nm <- if (is.numeric(run)) names(x$fits)[run] else run
    i <- match(nm, x$runs$run)
    lab <- if (i == 1L) "Original settings" else {
      l <- .bsens_label(x$runs$setting[i], x$runs$value[i]); paste0(l$label, " = ", l$value)
    }
    return(plot(fit, title = title %||% lab, ...))
  }
  type <- match.arg(type)
  if (identical(type, "summary")) return(.bsens_plot_summary(x, title))
  .bsens_plot_edges(x, title)
}


#' Readable names for the settings of a sensitivity run
#' @noRd
.bsens_label <- function(setting, value) {
  nice <- c(prior = "Prior", ci = "Interval level", mean_threshold = "Minimum difference",
            bound_threshold = "Minimum distance from zero", ratio_threshold = "Minimum ratio",
            ratio_bound = "Minimum distance from 1", min_count = "Minimum count",
            min_actors = "Minimum actors", prior_icc = "Prior ICC", prior_spread = "Prior spread",
            min_pair = "Minimum units with both",
            min_size = "Minimum unit size", min_units = "Units per size group",
            actor = "Nesting", exposure = "Exposure", draws = "Draws", size = "Unit size")
  lab <- ifelse(setting %in% names(nice), nice[setting], setting)
  val <- ifelse(setting == "ci" & !is.na(suppressWarnings(as.numeric(value))),
                paste0(round(100 * suppressWarnings(as.numeric(value))), "%"), value)
  val <- ifelse(setting == "actor" & value == "none", "independent", val)
  list(label = unname(lab), value = unname(val))
}


#' Summary plot: edges dropped and added by each change
#' @noRd
.bsens_plot_summary <- function(x, title) {
  r <- x$runs[-1L, , drop = FALSE]
  if (nrow(r) == 0L) {
    stop(errorCondition("No settings were varied.", class = "nestimate_bad_input", call = NULL))
  }
  unit <- if (identical(x$comparison, "co-occurrence")) "pairs" else "edges"
  from <- .bsens_label(r$setting, r$original_value)
  to <- .bsens_label(r$setting, r$value)
  r$row <- sprintf("%s = %s (n = %d)", to$label, to$value, r$flagged)
  r$row <- factor(r$row, levels = rev(unique(r$row)))
  r$setting_label <- factor(from$label, levels = unique(from$label))
  d <- rbind(data.frame(row = r$row, setting_label = r$setting_label, n = -r$removed,
                        what = "Flagged under original settings only"),
             data.frame(row = r$row, setting_label = r$setting_label, n = r$added,
                        what = "Flagged under changed setting only"))
  d$what <- factor(d$what, levels = c("Flagged under original settings only",
                                      "Flagged under changed setting only"))
  lim <- max(1, abs(d$n)) * 1.2
  lab <- d[d$n != 0, , drop = FALSE]
  lab$text <- as.character(abs(lab$n))
  lab$hjust <- ifelse(lab$n < 0, 1.25, -0.25)
  none <- r[r$removed == 0 & r$added == 0, , drop = FALSE]
  ggplot2::ggplot(d, ggplot2::aes(x = .data$n, y = .data$row)) +
    ggplot2::geom_col(ggplot2::aes(fill = .data$what), width = 0.55) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey35", linewidth = 0.4) +
    ggplot2::geom_text(data = lab, ggplot2::aes(label = .data$text, hjust = .data$hjust),
                       size = 3.6, colour = "grey15") +
    ggplot2::geom_text(data = none, ggplot2::aes(x = 0, y = .data$row), label = "0",
                       hjust = -0.6, size = 3.6, colour = "grey15", inherit.aes = FALSE) +
    ggplot2::facet_grid(rows = ggplot2::vars(.data$setting_label), scales = "free_y", space = "free_y") +
    # neutrals: a hue here would read as a state, red/blue as a direction
    ggplot2::scale_fill_manual(values = c(`Flagged under original settings only` = "#999999",
                                          `Flagged under changed setting only` = "#000000"),
                               name = NULL, drop = FALSE) +
    ggplot2::scale_x_continuous(limits = c(-lim, lim), labels = function(v) abs(v)) +
    ggplot2::labs(
      x = sprintf("Number of %s", unit), y = NULL, title = title,
      caption = sprintf("Original settings: %s (n = %d %s flagged).",
                        paste(unique(paste0(from$label, " = ", from$value)), collapse = ", "),
                        x$runs$flagged[1L], unit)) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank(),
                   strip.text.y = ggplot2::element_blank(),
                   panel.spacing.y = ggplot2::unit(0.9, "lines"),
                   legend.position = "bottom", legend.direction = "vertical",
                   plot.title.position = "plot", plot.caption = ggplot2::element_text(hjust = 0),
                   plot.caption.position = "plot")
}


#' Grid plot: every edge flagged in any run, against every run
#' @noRd
.bsens_plot_edges <- function(x, title) {
  D <- x$decisions
  ord <- x$edges$edge
  d <- data.frame(edge = rep(rownames(D), ncol(D)), run = rep(colnames(D), each = nrow(D)),
                  value = as.vector(D), stringsAsFactors = FALSE)
  d$edge <- factor(d$edge, levels = rev(ord))
  rl <- vapply(seq_len(ncol(D)), function(i) {
    if (i == 1L) return("Original")
    l <- .bsens_label(x$runs$setting[i], x$runs$value[i]); paste0(l$label, " = ", l$value)
  }, character(1))
  d$run <- factor(rl[match(d$run, colnames(D))], levels = rl)
  d$decision <- factor(ifelse(d$value > 0, "higher", ifelse(d$value < 0, "lower", "not flagged")),
                       levels = c("higher", "lower", "not flagged"))
  g <- x$groups
  ggplot2::ggplot(d, ggplot2::aes(x = .data$run, y = .data$edge, fill = .data$decision)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.6) +
    ggplot2::scale_fill_manual(
      values = c(higher = "#4A6FE3", lower = "#D33F6A", `not flagged` = "#EEEEEE"),
      labels = c(higher = paste("Higher in", g[1L]), lower = paste("Higher in", g[2L]),
                 `not flagged` = "Not flagged"),
      name = NULL, drop = FALSE) +
    ggplot2::geom_vline(xintercept = 1.5, colour = "grey40", linewidth = 0.5) +
    ggplot2::labs(x = NULL, y = NULL, title = title) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 40, hjust = 1),
                   panel.grid = ggplot2::element_blank(), legend.position = "bottom")
}

