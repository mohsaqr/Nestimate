# ---- Adaptive consistency range ----

#' Half-width of the adaptive consistency range
#'
#' `0.49 - 0.44 * N / (N + 4400)` for `N` transitions, so that the lower
#' multiplier is `0.51 + 0.44 * N / (N + 4400)`: it starts at 0.51 and levels
#' off at 0.95. 0.44 is the distance between the two; 4400 makes the curve
#' start at 0.05 per 500 transitions (0.44 / 4400 = 0.05 / 500).
#' @noRd
.adaptive_half_width <- function(x, caller) {
  method <- .resolve_method_alias(x$method %||% "")
  if (!method %in% c("relative", "frequency")) {
    stop(errorCondition(sprintf(paste(
      "%s: `consistency_range = \"adaptive\"` needs the transition counts of",
      "a relative or frequency network; got method '%s'."), caller,
      x$method %||% ""), class = "nestimate_bad_input", call = NULL))
  }
  n_transitions <- sum(.network_transition_counts(x, caller))
  0.49 - 0.44 * n_transitions / (n_transitions + 4400)
}

#' Resolve `consistency_range` to its two multipliers
#'
#' A numeric range is returned as given. `"adaptive"` becomes
#' `c(1 - h, 1 + h)` with `h` from `.adaptive_half_width()`, and carries
#' `attr(, "adaptive") = TRUE`.
#' @noRd
.resolve_consistency_range <- function(consistency_range, x, caller) {
  if (!identical(consistency_range, "adaptive")) return(consistency_range)
  h <- .adaptive_half_width(x, caller)
  structure(c(1 - h, 1 + h), adaptive = TRUE)
}

#' Recommend the adaptive range when the range in use is wider than it
#'
#' Said for relative and frequency networks whose counts are available;
#' silent otherwise.
#' @noRd
.recommend_adaptive_range <- function(consistency_range, x, caller) {
  if (isTRUE(attr(consistency_range, "adaptive"))) return(invisible(FALSE))
  h <- tryCatch(.adaptive_half_width(x, caller),
                error = function(e) NA_real_)
  in_use <- diff(range(consistency_range)) / 2
  if (!is.finite(h) || h >= in_use) return(invisible(FALSE))
  message(.message_condition(sprintf(paste0(
    "%s: with %s transitions the adaptive consistency range is ",
    "[%.2f, %.2f], narrower than the range in use [%.2f, %.2f]. ",
    "`consistency_range = \"adaptive\"` is recommended for a dataset of ",
    "this size."), caller,
    format(sum(.network_transition_counts(x, caller)), big.mark = ","),
    1 - h, 1 + h, min(consistency_range), max(consistency_range)),
    class = "nestimate_adaptive_recommended", call = NULL))
  invisible(TRUE)
}

#' @noRd
.message_condition <- function(message, class, call = NULL) {
  structure(class = c(class, "message", "condition"),
            list(message = paste0(message, "\n"), call = call))
}


# ---- Within-sequence permutation of edges ----

#' Permutation Test of Edges Against the Order of States
#'
#' @description
#' `permutation_edges()` tests each edge of a transition network against the
#' ordering of states within sequences. The function shuffles the states inside
#' every sequence, which preserves state frequencies while removing their
#' order, and then recounts transitions. An edge is kept when its observed
#' count is reached in fewer than `ci_level` of the shuffles.
#'
#' The procedure has low specificity, and low sensitivity for short sequences.
#' It keeps many edges that are not stable, and it cannot separate an edge from
#' its reverse in a two-state sequence. Read it together with
#' [bootstrap_network()] and [bayes_certainty()], as [check_model()] does,
#' rather than as a standalone stability test. Every call gives a warning that
#' says so.
#'
#' @details
#' Shuffling within each sequence keeps the multiset of states in that sequence
#' fixed and breaks sequential dependencies. Comparing observed transition
#' counts against that null distribution shows whether pairs occur more often
#' than order-free counts alone would suggest.
#'
#' @param x A network object from [build_network()] using method `"relative"`
#'   or `"frequency"`, without scaling, windows, or boundary states, so its
#'   counts reflect consecutive states. At least one sequence must have three
#'   states, and no sequence may have a missing state between two observed ones.
#'   For `print()` and `plot()`, this argument is the result returned by
#'   `permutation_edges()`.
#' @param iter The number of within-sequence shuffles used to build the
#'   reference counts, with a default of `1000`. Larger values make the tail
#'   proportions finer at the cost of longer runtimes.
#' @param ci_level The significance threshold below which an edge's p-value
#'   must fall to be kept, with a default of `0.05`. Raising it keeps more edges;
#'   lowering it makes the filter stricter.
#' @param seed An optional random seed that makes the shuffles reproducible
#'   without altering the session's existing random stream. Leaving it as `NULL`
#'   uses the current stream.
#' @param ... Additional arguments that are ignored by `print()`, `summary()`,
#'   and `plot()`.
#' @param object The result object returned by `permutation_edges()`, passed to
#'   `summary()`.
#' @return
#' The function returns a permutation result object containing the tables,
#' matrices, and settings below.
#'
#' * `summary`: A table with one row per observed edge containing `from`, `to`,
#'   `weight`, `count` (observed transitions), `expected` (mean shuffle count),
#'   `lift` (`count / expected`), `p_value`
#'   (`(shuffles with a count at least as large + 1) / (iter + 1)`), and `sig`.
#' * `counts`, `expected`, `p_values`: State-by-state matrices holding those
#'   same quantities.
#' * `significant`: The network weights with edges that were not kept set to
#'   zero.
#' * `original`, `iter`, `ci_level`, `n_sequences`, `n_transitions`: The input
#'   network and the run settings.
#'
#' `summary()` returns the `summary` table. `plot()` returns a `ggplot` showing
#' the `lift` values of the kept edges.
#' @seealso
#' [check_model()], [bootstrap_network()], [bayes_certainty()], and
#' [permutation()] for comparing two networks.
#' @examples
#' net <- build_network(group_regulation_long, method = "relative",
#'                      actor = "Actor", action = "Action", time = "Time")
#' shuffled <- suppressWarnings(permutation_edges(net, iter = 20, seed = 1))
#' head(summary(shuffled))
#' @export
permutation_edges <- function(x, iter = 1000L, ci_level = 0.05, seed = NULL) {
  result <- .permutation_edges(x, iter = iter, ci_level = ci_level,
                               seed = seed, caller = "permutation_edges()")
  warning(warningCondition(paste(
    "permutation_edges() has low specificity, and low sensitivity for",
    "short sequences: it keeps many edges that are not stable. It is not a",
    "stability test on its own; read it together with bootstrap_network()",
    "and bayes_certainty(), as check_model() does."),
    class = "nestimate_permutation_alone", call = NULL))
  result
}

#' The test of permutation_edges(), without its warning
#' @noRd
.permutation_edges <- function(x, iter, ci_level, seed, caller) {
  if (inherits(x, "cograph_network") && !inherits(x, "netobject")) {
    x <- .as_netobject(x)
  }
  .assert(
    inherits(x, "netobject"),
    is.numeric(iter), length(iter) == 1, iter >= 2,
    is.numeric(ci_level), length(ci_level) == 1, ci_level > 0, ci_level < 1
  )
  iter <- as.integer(iter)
  method <- .resolve_method_alias(x$method %||% "")
  if (!method %in% c("relative", "frequency")) {
    stop(errorCondition(sprintf(paste(
      "%s shuffles the order of states and counts transitions; it needs a",
      "relative or frequency network, got method '%s'."), caller,
      x$method %||% ""), class = "nestimate_bad_input", call = NULL))
  }
  states <- x$nodes$label
  n_states <- length(states)
  counts <- .network_transition_counts(x, caller)[states, states, drop = FALSE]

  seqs <- .as_sequences(x)$states
  code <- matrix(match(seqs, states), nrow(seqs))
  value <- as.vector(t(code))
  id <- as.vector(t(row(code)))
  observed <- !is.na(value)
  value <- value[observed]
  id <- id[observed]
  first <- which(c(id[-1L] == id[-length(id)], FALSE))
  count_pairs <- function(v) {
    tabulate((v[first] - 1L) * n_states + v[first + 1L], n_states * n_states)
  }
  obs <- count_pairs(value)
  if (!isTRUE(all.equal(obs, as.vector(t(counts)), check.attributes = FALSE))) {
    stop(errorCondition(sprintf(paste(
      "%s counts consecutive states, and that does not reproduce this",
      "network's transition counts (a window, a boundary state or another",
      "setting changed the counting). Rebuild the network without it."),
      caller), class = "nestimate_bad_input", call = NULL))
  }
  if (max(tabulate(id)) < 3L) {
    stop(errorCondition(sprintf(paste(
      "%s needs sequences of at least three states: shuffling a sequence of",
      "two only swaps them, so an edge cannot be told from its reverse."),
      caller), class = "nestimate_bad_input", call = NULL))
  }

  .local_seed(seed)
  null <- vapply(seq_len(iter), function(b) {
    count_pairs(value[order(id, stats::runif(length(value)))])
  }, integer(n_states * n_states))
  expected <- rowMeans(null)
  p <- (rowSums(null >= obs) + 1) / (iter + 1)
  sig <- p < ci_level & obs > 0

  to_mat <- function(v) {
    matrix(v, n_states, n_states, byrow = TRUE,
           dimnames = list(states, states))
  }
  weights <- x$weights[states, states, drop = FALSE]
  summary_df <- data.frame(
    from = rep(states, each = n_states), to = rep(states, times = n_states),
    weight = as.vector(t(weights)), count = obs, expected = expected,
    lift = obs / expected, p_value = p, sig = sig,
    stringsAsFactors = FALSE)
  summary_df <- summary_df[obs > 0, , drop = FALSE]
  rownames(summary_df) <- NULL

  structure(list(
    summary = summary_df,
    counts = to_mat(obs), expected = to_mat(expected), p_values = to_mat(p),
    significant = weights * to_mat(sig),
    original = x, iter = iter, ci_level = ci_level,
    n_sequences = nrow(code), n_transitions = sum(obs)
  ), class = "net_edge_permutation")
}

#' @rdname permutation_edges
#' @export
print.net_edge_permutation <- function(x, ...) {
  cat("Permutation Test of Edges (order of states shuffled within sequences)\n")
  cat(sprintf("  Shuffles : %d  |  Sequences : %d  |  Transitions : %s\n",
              x$iter, x$n_sequences, format(x$n_transitions, big.mark = ",")))
  cat(sprintf("  Edges    : %d kept / %d observed  |  Level: %g\n",
              sum(x$summary$sig), nrow(x$summary), x$ci_level))
  cat("  Not a stability test on its own: see check_model().\n")
  invisible(x)
}

#' @rdname permutation_edges
#' @export
summary.net_edge_permutation <- function(object, ...) {
  object$summary
}

#' @rdname permutation_edges
#' @export
plot.net_edge_permutation <- function(x, ...) {
  d <- x$summary[x$summary$sig, , drop = FALSE]
  if (nrow(d) == 0L) {
    stop(errorCondition("No edges to plot: the test kept none.",
                        class = "nestimate_bad_input", call = NULL))
  }
  d$edge <- paste(d$from, "\u2192", d$to)
  d$edge <- factor(d$edge, levels = d$edge[order(d$lift)])
  ggplot2::ggplot(d, ggplot2::aes(x = .data$lift, y = .data$edge)) +
    ggplot2::geom_vline(xintercept = 1, linetype = "dotted") +
    ggplot2::geom_segment(ggplot2::aes(x = 1, xend = .data$lift,
                                       yend = .data$edge),
                          linewidth = 0.4, colour = "grey50") +
    ggplot2::geom_point(colour = "#4A6FE3", size = 2.5) +
    ggplot2::labs(x = "Lift (observed count / count expected from shuffling)",
                  y = NULL) +
    ggplot2::theme_minimal(base_size = 12)
}


# ---- The three tests and their votes ----

#' Assess the Stability of Network Edges
#'
#' @description
#' `check_model()` evaluates every edge in a transition network with three
#' checks: bootstrapping, Bayesian certainty, and permutation. It reports which
#' checks support each edge and marks edges as stable when more than half of
#' the applied checks support them.
#'
#' @details
#' ## When to use the checks
#'
#' Bootstrapping and Bayesian certainty test whether an edge weight stays
#' inside `consistency_range`. Permutation tests whether transitions occur more
#' often than expected when state order is shuffled inside each sequence. It is
#' therefore not evidence of stability by itself.
#'
#' Relative networks receive all three checks, so an edge is stable when at
#' least two support it. Bayesian certainty is defined for relative networks
#' only, so frequency networks use only bootstrapping and permutation. For a
#' frequency network, an edge is stable only when both checks support it.
#'
#' ## How each check works
#'
#' * **Bootstrap**: The function resamples sequences with replacement and
#'   re-estimates the network in each draw. An edge is supported when its
#'   weight falls outside `consistency_range` in fewer than `ci_level` of the
#'   resamples. See [bootstrap_network()].
#' * **Certainty**: The function computes the posterior distribution of each
#'   transition probability analytically from the transition counts. An edge is
#'   supported when the posterior probability outside `consistency_range` is
#'   below `ci_level`. See [bayes_certainty()].
#' * **Permutation**: The function shuffles states within each sequence,
#'   keeping state frequencies intact while removing order. An edge is
#'   supported when it appears more often than expected under random order at
#'   level `ci_level`. See [permutation_edges()].
#'
#' ## Reading the plots
#'
#' `plot(x)` draws every edge supported by at least one check, using colour to
#' show agreement. Dark blue marks edges supported by all run checks (labelled
#' `"Both methods"` for a frequency network). Medium blue marks two checks, sky
#' blue marks bootstrap only or certainty only, and orange marks permutation
#' only.
#'
#' When `tests` is set, `plot(x, tests = ...)` draws edges supported by all
#' named checks. Permutation-only selections use orange, and other selections
#' use dark blue. With `nonsig = TRUE`, unsupported edges are drawn in a
#' reddish pink. A ring around each state shows the share of that state's
#' outgoing weight on edges supported by all run checks.
#'
#' @param x A network object estimated by [build_network()] using the
#'   `"relative"` or `"frequency"` method. For `print()` and `plot()`, pass the
#'   result returned by `check_model()`.
#' @param iter The number of bootstrap resamples and permutation runs to
#'   execute. The default is `1000L`. Larger values slow the check down and give
#'   more precise proportions.
#' @param ci_level The threshold used by each check when deciding whether an
#'   edge is supported. The default is `0.05`. Lower values require stronger
#'   evidence before a check supports an edge.
#' @param consistency_range Two multipliers of the estimated weight that set
#'   the interval in which an edge weight is treated as consistent. The default
#'   is `c(0.75, 1.25)`, meaning within 25 percent of the estimate. Passing
#'   `"adaptive"` computes the range from the number of transitions, so that it
#'   narrows as the data grow, as described in [bootstrap_network()].
#' @param seed An optional random seed passed to the resampling and permutation
#'   steps. The default is `NULL`, which draws from the current random state of
#'   the session. Supplying a seed makes the check reproducible.
#' @param ... Extra arguments forwarded by `plot()` to `cograph::splot()`.
#'   `print()` and `summary()` ignore these arguments.
#' @param object The result object returned by `check_model()` that you want to
#'   inspect.
#' @param tests Selects which checks to highlight in `plot()`. By default, all
#'   run checks appear together in one comparison. Pass `"bootstrap"`,
#'   `"certainty"`, or `"permutation"` for one check, or a vector such as
#'   `c("bootstrap", "certainty")` for edges supported by all named checks.
#'   Numbers from `1` up to the number of run checks select the first `tests`
#'   checks in the order bootstrap, certainty, permutation. For a frequency
#'   network, `2` means the bootstrap and the permutation.
#' @param type Chooses `"network"` (the default) or `"heatmap"` for the
#'   comparison view. In the heatmap, rows show the starting state and columns
#'   show the destination state. This argument has no effect when `tests` is
#'   supplied.
#' @param nonsig Controls whether `plot()` also draws edges that are not
#'   supported by the selected comparison. The default is `FALSE`. Setting it to
#'   `TRUE` adds those edges to the network plot.
#' @param title An optional title for the plot. When omitted, the network view
#'   builds a title from the selected check label and the count of kept edges,
#'   and the heatmap has none.
#' @return
#' A list containing:
#'
#' * `summary`: A data frame with one row per observed edge, also returned by
#'   `summary()`. Its columns are `from`, `to`, `weight`, `bootstrap`,
#'   `certainty` (`NA` for frequency networks), `permutation`, `votes` (count
#'   of supporting checks), `tests` (count of checks run), and `stable` (`TRUE`
#'   when `votes > tests / 2`). The three check columns are `TRUE` when the
#'   check supports the edge.
#' * `kept`: The count of edges supported by each check.
#' * `votes`: A table of edge counts grouped by the number of supporting
#'   checks, ordered from highest to lowest.
#' * `bootstrap`: The full object returned by [bootstrap_network()].
#' * `certainty`: The full object returned by [bayes_certainty()], or `NULL`
#'   for frequency networks.
#' * `permutation`: The full object returned by [permutation_edges()].
#' * `original`: The input network object `x`.
#' * `consistency_range`: The two multipliers that were used.
#' * `iter`: The iteration count stored as an integer.
#' * `ci_level`: The significance threshold passed to the checks.
#'
#' `plot()` returns the plotted network object invisibly for network plots, or
#' a `ggplot` object when `type = "heatmap"`.
#' @seealso
#' [bootstrap_network()], [bayes_certainty()], [permutation_edges()]
#' @examples
#' net <- build_network(group_regulation_long, method = "relative",
#'                      actor = "Actor", action = "Action", time = "Time")
#' check <- check_model(net, iter = 20, consistency_range = "adaptive",
#'                      seed = 1)
#' check
#' head(summary(check))
#' plot(check, type = "heatmap")
#' \donttest{
#' if (requireNamespace("cograph", quietly = TRUE)) {
#'   plot(check)
#'   plot(check, tests = "bootstrap")
#'   plot(check, tests = c("bootstrap", "certainty", "permutation"))
#' }
#' }
#' @export
check_model <- function(x, iter = 1000L, ci_level = 0.05,
                        consistency_range = c(0.75, 1.25), seed = NULL) {
  if (inherits(x, "cograph_network") && !inherits(x, "netobject")) {
    x <- .as_netobject(x)
  }
  .assert(inherits(x, "netobject"))
  method <- .resolve_method_alias(x$method %||% "")
  if (!method %in% c("relative", "frequency")) {
    stop(errorCondition(sprintf(paste(
      "check_model() needs a relative or frequency network; got method",
      "'%s'."), x$method %||% ""), class = "nestimate_bad_input", call = NULL))
  }

  boot <- bootstrap_network(x, iter = iter, ci_level = ci_level,
                            consistency_range = consistency_range, seed = seed)
  cert <- if (identical(method, "relative")) {
    bayes_certainty(x, ci_level = ci_level,
                    consistency_range = consistency_range)
  }
  perm <- .permutation_edges(x, iter = iter, ci_level = ci_level, seed = seed,
                             caller = "check_model()")

  edges <- perm$summary[c("from", "to", "weight")]
  key <- paste(edges$from, edges$to, sep = "\r")
  vote <- function(s) s$sig[match(key, paste(s$from, s$to, sep = "\r"))] %in% TRUE
  edges$bootstrap <- vote(summary(boot))
  edges$certainty <- if (is.null(cert)) NA else vote(summary(cert))
  edges$permutation <- perm$summary$sig
  ballots <- edges[c("bootstrap", if (!is.null(cert)) "certainty", "permutation")]
  edges$votes <- as.integer(rowSums(ballots))
  edges$tests <- ncol(ballots)
  edges$stable <- edges$votes > edges$tests / 2

  structure(list(
    summary = edges,
    kept = colSums(ballots),
    votes = table(votes = factor(edges$votes, levels = rev(0:ncol(ballots)))),
    bootstrap = boot, certainty = cert, permutation = perm,
    original = x, consistency_range = boot$consistency_range,
    iter = as.integer(iter), ci_level = ci_level
  ), class = "net_model_check")
}

#' @rdname check_model
#' @export
print.net_model_check <- function(x, ...) {
  n_tests <- x$summary$tests[1L]
  line <- function(label, n) cat(sprintf("    %-14s %d\n", label, n), sep = "")
  cat(sprintf("Edge stability: %d of %d edges are stable\n",
              sum(x$summary$stable), nrow(x$summary)))
  cat("\n  Edges supported by each method\n")
  line(.capitalise(names(x$kept)), x$kept)
  cat("\n  Edges by number of supporting methods\n")
  line(names(x$votes), as.integer(x$votes))
  cat(sprintf("\n  Consistency range %.2f to %.2f%s; level %g; %d iterations\n",
              x$consistency_range[1L], x$consistency_range[2L],
              if (isTRUE(attr(x$consistency_range, "adaptive"))) " (adaptive)" else "",
              x$ci_level, x$iter))
  invisible(x)
}

#' First letter in upper case
#' @noRd
.capitalise <- function(x) {
  paste0(toupper(substr(x, 1L, 1L)), substring(x, 2L))
}

#' @rdname check_model
#' @export
summary.net_model_check <- function(object, ...) {
  object$summary
}

#' @rdname check_model
#' @export
plot.net_model_check <- function(x, tests = NULL, type = c("network", "heatmap"),
                                 nonsig = FALSE, title = NULL, ...) {
  type <- match.arg(type)
  d <- x$summary
  states <- x$original$nodes$label
  run <- names(x$kept)
  n_tests <- length(run)
  # the comparison: an edge one test keeps alone is named by that test
  key <- c("All three methods" = "#1F3A93", "Two methods" = "#3563D9",
           "Bootstrap only" = "#2A9FD0", "Certainty only" = "#2A9FD0",
           "Permutation only" = "#E69F00")
  if (n_tests == 2L) {
    key <- key[c(1L, 3L, 5L)]
    names(key)[1L] <- "Both methods"
  }
  alone <- .capitalise(paste(run[max.col(d[run], ties.method = "first")], "only"))
  group <- ifelse(d$votes == n_tests, names(key)[1L],
                  ifelse(d$votes == 2L, "Two methods", alone))
  not_kept <- "#D33F6A"
  .assert(is.logical(nonsig), length(nonsig) == 1, !is.na(nonsig))
  network <- !is.null(tests) || type == "network"
  if (network && !requireNamespace("cograph", quietly = TRUE)) {
    message("The network views need the cograph package; drawing the heatmap.")
    network <- FALSE
  }
  to_matrix <- function(value, rows, fill = 0) {
    m <- matrix(fill, length(states), length(states),
                dimnames = list(states, states))
    m[cbind(d$from[rows], d$to[rows])] <- value
    m
  }

  if (network) {
    if (is.null(tests)) {
      keep <- d$votes > 0L
      what <- "Edges supported by at least one method"
    } else {
      if (is.numeric(tests) && length(tests) == 1L &&
          tests %in% seq_len(n_tests)) {
        tests <- run[seq_len(tests)]
      }
      tests <- unique(tests)
      if (!is.character(tests) || !all(tests %in% run)) {
        stop(errorCondition(sprintf(paste(
          "`tests` must be a number from 1 to %d or name tests that were",
          "run: %s."), n_tests, paste0("\"", run, "\"", collapse = ", ")),
          class = "nestimate_bad_input", call = NULL))
      }
      keep <- rowSums(d[tests]) == length(tests)
      # one colour and one legend entry for the tests asked for
      all_run <- length(tests) == n_tests
      what <- if (all_run) names(key)[1L] else
        .capitalise(paste(tests, collapse = " + "))
      shade <- if (identical(tests, "permutation"))
        key[["Permutation only"]] else key[[1L]]
      key <- stats::setNames(shade, what)
      group <- rep(what, nrow(d))
    }
    drawn <- if (nonsig) rep(TRUE, nrow(d)) else keep
    if (!any(drawn)) {
      stop(errorCondition("No edges to plot: none is kept.",
                          class = "nestimate_bad_input", call = NULL))
    }
    colour <- ifelse(keep & d$votes > 0L, key[group], not_kept)
    key <- key[names(key) %in% group[keep & d$votes > 0L]]
    unanimous <- d$votes == n_tests
    total <- tapply(d$weight, factor(d$from, states), sum)
    agreed <- tapply(d$weight * unanimous, factor(d$from, states), sum)
    ring <- as.numeric(ifelse(is.na(total) | total == 0, 0, agreed / total))
    title <- title %||% sprintf("%s (%d)", what, sum(keep))
    net <- cograph::splot(
      to_matrix(d$weight[drawn], drawn), tna_styling = TRUE,
      edge_color = to_matrix(colour[drawn], drawn, NA),
      donut_fill = ring, donut_color = "#1F3A93",
      title = title, ...)
    counts <- table(factor(group[keep & d$votes > 0L], levels = names(key)))
    graphics::legend(
      "bottom", horiz = TRUE, bty = "n", lwd = 3,
      col = c(unname(key), if (nonsig) not_kept),
      legend = c(sprintf("%s (%d)", names(key), as.integer(counts)),
                 if (nonsig) sprintf("Not supported (%d)", sum(!(keep & d$votes > 0L)))),
      cex = 0.85, xpd = NA)
    return(invisible(net))
  }

  d$from <- factor(d$from, levels = rev(states))
  d$to <- factor(d$to, levels = states)
  d$group <- factor(ifelse(d$votes == 0L, "None", group),
                    levels = c(names(key), "None"))
  ggplot2::ggplot(d, ggplot2::aes(x = .data$to, y = .data$from,
                                  fill = .data$group)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.4) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", .data$weight)),
                       colour = ifelse(d$group %in% c("Permutation only", "None"),
                                       "black", "white"),
                       size = 3.5) +
    ggplot2::scale_fill_manual(values = c(key, None = "grey92"),
                               name = "Supported by") +
    ggplot2::labs(x = "to", y = "from", title = title) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   legend.position = "top",
                   axis.text.x = ggplot2::element_text(angle = 40, hjust = 1))
}

