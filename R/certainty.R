# ---- Analytic Dirichlet certainty (Bayesian counterpart of bootstrap_network) ----
#
# bayes_certainty() is the analytic sibling of bootstrap_network(). Where the
# bootstrap quantifies edge uncertainty by resampling sequences, bayes_certainty()
# derives it in closed form: the outgoing transitions from each state follow a
# Dirichlet-Multinomial posterior (Jeffreys prior), so each edge probability is
# marginally Beta-distributed. Posterior mean, sd, credible interval and the
# stability decision all have closed forms -- no resampling.
#
# It returns the EXACT net_bootstrap object layout (same slots, same summary
# columns, same pruned model) and carries class c("net_certainty",
# "net_bootstrap") so every net_bootstrap method works on it as a drop-in.
#
# Caveat (documented): the Dirichlet posterior treats transitions as
# independent, so on strongly heterogeneous data (latent classes) it reports
# more certainty than the sequence bootstrap. Use bootstrap_network() when the
# population is a mixture and sequences are long.

#' Estimate the Bayesian certainty of transition network edges
#'
#' @description
#' `bayes_certainty()` estimates the Bayesian certainty of each edge in a
#' transition-probability network in closed form. It returns each edge's
#' posterior mean, standard deviation, credible interval, and certainty
#' decision in the layout of [bootstrap_network()]. The function solves the
#' problem of gauging how tightly observed transition counts pin down an edge
#' without resampling sequences.
#'
#' The model treats the outgoing transitions from each state as a
#' Dirichlet-Multinomial process. With a Dirichlet prior of concentration
#' `prior`, the posterior for state `i` is `Dirichlet(c_i + prior)`, where
#' `c_i` holds its transition counts, so each edge probability is marginally
#' Beta. The input is a network built with `method = "relative"`, or a group of
#' such networks.
#'
#' With `inference = "stability"`, an edge is certain when the posterior mass
#' outside a band around its weight (`consistency_range`) is below `ci_level`.
#' With `inference = "threshold"`, an edge is certain when the posterior mass
#' below `edge_threshold` is below `ci_level`. Certainty describes how
#' precisely the observed counts pin down an edge, not whether the edge
#' survives resampling sequences ([bootstrap_network()]) or holds across split
#' halves ([network_reliability()]). Certainty and bootstrap stability agree on
#' homogeneous data.
#'
#' [certainty()] is the same function under its earlier name.
#'
#' @details
#' Nothing is resampled. Posterior means, variances, and quantiles come from
#' closed-form Beta formulas (`stats::qbeta()` and `stats::pbeta()`), so a call
#' finishes in milliseconds.
#'
#' ## Accounting for actors
#'
#' Without `actor`, every transition is treated as an independent observation.
#' When learners or groups differ in their transition habits (a mixture of
#' latent classes), pooling them overstates precision, and the over-confidence
#' grows with the number of transitions each actor contributes.
#'
#' When `actor` is supplied, each state's outgoing counts are divided by a
#' **design effect** before adding `prior` (Brier, 1980; Koehler & Wilson,
#' 1986). For a given state, form the contingency table of actors by
#' destination states, omitting actors who never leave the state and
#' destinations never reached from it. Let `n_u` be actor `u`'s departures from
#' the state, `N` be the sum of `n_u`, `K` be the number of reached
#' destinations, and `X^2` be the Pearson chi-square statistic of the table.
#' The **intraclass correlation** `rho` (how strongly transitions cluster
#' within actors) solves
#'
#' `X^2 = (K - 1) * sum_u((1 - n_u / N) * (1 + (n_u - 1) * rho))`
#'
#' and is truncated to `[0, 1]`. The design effect is then
#'
#' `sum_u(n_u * (1 + (n_u - 1) * rho)) / N`
#'
#' which reduces to `X^2` divided by its degrees of freedom when actors have
#' equal `n_u`. When actors behave alike, `rho` is `0` (or near it), the design
#' effect is `1` (or near it), and the results stay unchanged.
#'
#' Dividing the counts by the design effect keeps the observed proportions
#' intact while reducing the counts to the effective number of independent
#' transitions. Because smaller counts give `prior` more relative pull, a large
#' design effect with many states pulls the posterior mean toward `1 / k`,
#' where `k` is the number of states, and can even narrow an interval. States
#' left by fewer than `min_actors` actors are not nested: their design effect
#' remains `1` and their edges carry `nested = FALSE`.
#'
#' Two approximations apply to this adjustment. First, `rho` is plugged in as a
#' point estimate, so uncertainty in `rho` itself is not propagated into the
#' credible intervals. Second, the formula treats each actor's departure count
#' `n_u` as fixed, whereas in a Markov chain an actor's transition habits also
#' affect how often that actor visits the state, which can make the estimated
#' design effect too large or too small.
#'
#' @section State table columns:
#' When `table = "states"` is requested with `actor`, the returned table
#' contains these columns:
#'
#' * `state`: The state label.
#' * `transitions`: The observed transition count out of the state.
#' * `units`: The number of actors leaving the state.
#' * `icc`: The moment estimate of the intraclass correlation (`0` when actors
#'   behave alike, `NA` when the state is not nested).
#' * `design_effect`: The factor that divides the state's counts (`1` when the
#'   state is not nested).
#' * `effective_transitions`: The adjusted count, equal to
#'   `transitions / design_effect`.
#' * `nested`: Whether the state was adjusted for actors (`FALSE` when fewer
#'   than `min_actors` actors leave the state).
#'
#' @param x The input network for `bayes_certainty()` or the result object for
#'   `print()`. For `bayes_certainty()`, pass a network built with
#'   [build_network()] using `method = "relative"` (or its aliases `"tna"` or
#'   `"transition"`) and no scaling, or a group of such networks handled one by
#'   one. A bare network carrying sequences is recounted from those sequences and
#'   used only if they reproduce its weights; otherwise, and for a multi-cluster
#'   multi-level model from [build_mcml()], the function stops. A `tna` model or
#'   `group_tna` (package `tna`) is rebuilt as a network from its own sequences
#'   first; another method or a scaled network is not accepted.
#' @param prior The Dirichlet concentration added to every cell of the count
#'   matrix, including zero cells and self-loops. It must be a positive number,
#'   and it defaults to `0.5` (the Jeffreys prior). Larger values pull posterior
#'   probabilities more strongly toward equal shares across states.
#' @param ci_level The tail level in `(0, 1)` for equal-tailed credible
#'   intervals and for the certainty decision. The default is `0.05`, which gives
#'   a 95% interval and marks an edge certain when its posterior mass (`p_value`)
#'   is below `ci_level`. It uses this name to match [bootstrap_network()].
#' @param inference The decision rule for edge certainty. `"stability"` (the
#'   default) uses the posterior mass outside the band `consistency_range` times
#'   the edge weight, whereas `"threshold"` uses the posterior mass below
#'   `edge_threshold`.
#' @param consistency_range For `inference = "stability"`, the two positive
#'   multiplicative bounds of the band around each edge weight, in either order.
#'   The default is `c(0.75, 1.25)`, and `"adaptive"` sets the band from the data
#'   as in [bootstrap_network()].
#' @param edge_threshold For `inference = "threshold"`, the weight an edge must
#'   exceed. The default is `NULL`, which uses the 10th percentile of non-zero
#'   weights (or `0` when there are none), and the argument is ignored for
#'   `"stability"`.
#' @param actor The name of one column identifying the actor each sequence
#'   belongs to, such as `"Actor"` or `"Group"`, looked up in metadata and then
#'   in sequence data. The default is `NULL`, which treats every transition as
#'   independent; naming the sequence-identifier column nests transitions within
#'   sequences.
#' @param min_actors When `actor` is supplied, the smallest number of actors
#'   leaving a state needed to estimate its design effect, at least `2`. States
#'   with fewer actors keep a design effect of `1`, and the default is `3`.
#' @param ... Additional arguments for `print()`, which are ignored.
#' @param object A certainty result object passed to `summary()`.
#' @param table Which table `summary()` returns: `"edges"` (the default) gives
#'   one row per non-zero edge, and `"states"` gives one row per state when
#'   `actor` was supplied.
#' @return
#' For a single network, the function returns a certainty result object that
#' also supports [bootstrap_network()] methods. Plotting with
#' `cograph::splot()` draws it, `print()` lists up to five certain edges with
#' the largest absolute posterior means and intervals plus settings (returning
#' its input invisibly), and `summary()` returns a data frame.
#'
#' For `table = "edges"`, `summary()` returns one row per non-zero edge with
#' columns `from`, `to`, `weight`, `mean`, `sd`, `p_value`, `sig`, `ci_lower`,
#' and `ci_upper`, plus `cr_lower` and `cr_upper` for `inference = "stability"`
#' and `nested` when `actor` is supplied. For `table = "states"`, it returns
#' the state table described above.
#'
#' The result object contains these fields:
#'
#' * `original`: The input network.
#' * `mean`, `sd`, `p_values`, `ci_lower`, `ci_upper`, `cr_lower`, `cr_upper`:
#'   Matrices of posterior summaries and band bounds.
#' * `significant`: Matrix holding weights of certain edges and `0` elsewhere.
#' * `summary`: The edge summary data frame.
#' * `model`: A network containing only the certain edges.
#' * `method`, `params`, `ci_level`, `inference`, `consistency_range`,
#'   `edge_threshold`: Method and inference settings from the call.
#' * `prior`: The Dirichlet concentration used.
#' * `ci_method`: Always `"analytic"`.
#' * `iter`: Always `NA` because no resampling iterations are run.
#' * `actor`, `min_actors`, `design_effect`: Actor nesting inputs and results
#'   (`NULL` for `design_effect` without `actor`; read with
#'   `summary(x, table = "states")`).
#'
#' For a grouped network input, the result is a named list of per-network
#' objects printed like a grouped bootstrap result. Its `summary()` stacks the
#' per-network edge or state tables with a `group` column first.
#' @references
#' Brier, S. S. (1980). Analysis of contingency tables under cluster sampling.
#' _Biometrika_, 67(3), 591-596.
#'
#' Koehler, K. J. & Wilson, J. R. (1986). Chi-square tests for comparing
#' vectors of proportions for several cluster samples. _Communications in
#' Statistics - Theory and Methods_, 15(10), 2977-2990.
#'
#' Johnston, L. & Jendoubi, T. (2026). How Delivery Mode Reshapes Resource
#' Engagement: A Bayesian Differential Network Analysis. TNA Workshop 2026.
#' @seealso
#' `bootstrap_network`, `bayes_compare`, `network_reliability`
#' @examples
#' seqs <- data.frame(V1 = c("A","B","A","C","B"), V2 = c("B","C","B","A","C"),
#'                    V3 = c("C","A","C","B","A"))
#' net <- build_network(seqs, method = "relative")
#' cert <- bayes_certainty(net)
#' cert
#' summary(cert)
#'
#' # students nested in teams: intervals widen with how much teams differ
#' teams <- build_network(group_regulation_long, method = "relative",
#'                        action = "Action", actor = "Actor", time = "Time")
#' nested <- bayes_certainty(teams, actor = "Group")
#' nested
#' summary(nested, table = "states")
#'
#' @importFrom stats qbeta pbeta quantile
#' @export
bayes_certainty <- function(x,
                      prior = 0.5,
                      ci_level = 0.05,
                      inference = c("stability", "threshold"),
                      consistency_range = c(0.75, 1.25),
                      edge_threshold = NULL,
                      actor = NULL,
                      min_actors = 3L) {
  # a tna model or group_tna is rebuilt as a Nestimate network (R/tna_input.R)
  x <- .tna_input(x, "bayes_certainty()", need_data = TRUE, actor = actor)
  .refuse_shaped_network(x, "bayes_certainty()")
  inference <- match.arg(inference)

  # ---- netobject_group dispatch ----
  if (inherits(x, "netobject_group")) {
    results <- lapply(x, function(net) {
      bayes_certainty(net, prior = prior, ci_level = ci_level, inference = inference,
                consistency_range = consistency_range,
                edge_threshold = edge_threshold, actor = actor,
                min_actors = min_actors)
    })
    class(results) <- c("net_certainty_group", "net_bootstrap_group", "list")
    return(results)
  }

  if (inherits(x, "mcml")) {
    .stop_mcml_input("bayes_certainty()", "reads one transition network")
  }
  if (inherits(x, "cograph_network")) x <- .as_netobject(x)
  .assert(
    inherits(x, "netobject"),
    is.numeric(prior), length(prior) == 1, prior > 0,
    is.numeric(ci_level), length(ci_level) == 1, ci_level > 0, ci_level < 1,
    "`consistency_range` must be two positive numbers or \"adaptive\"" =
      identical(consistency_range, "adaptive") ||
      (is.numeric(consistency_range) && length(consistency_range) == 2 &&
         all(consistency_range > 0))
  )
  if (!is.null(actor) && (!is.character(actor) || length(actor) != 1L || is.na(actor))) {
    stop(errorCondition("`actor` must be NULL or a single column name.",
                        class = "nestimate_bad_input", call = NULL))
  }
  if (!is.numeric(min_actors) || length(min_actors) != 1L || !is.finite(min_actors) ||
      min_actors < 2) {
    stop(errorCondition("`min_actors` must be a single number of at least 2.",
                        class = "nestimate_bad_input", call = NULL))
  }

  method <- .resolve_method_alias(x$method)
  if (method != "relative") {
    stop(errorCondition(
      paste0(
        "bayes_certainty() needs a transition-probability network ",
        "(method = \"relative\"); got '",
        x$method,
        "'. The ",
        "Dirichlet-Multinomial models per-state outgoing probabilities."),
      class = "nestimate_bad_input", call = NULL))
  }
  x$frequency_matrix <- .network_transition_counts(x, "bayes_certainty()")
  consistency_range <- .resolve_consistency_range(
    consistency_range, x, "bayes_certainty()")
  if (!is.null(x$scaling) && !identical(x$scaling, "none")) {
    stop(errorCondition(
      paste0(
        "bayes_certainty() needs an unscaled transition network; got scaling = '",
        x$scaling,
        "'. The Dirichlet posterior is on the row-probability ",
        "scale, so the consistency band would compare it against transformed ",
        "weights. Rebuild with build_network(method = \"relative\") and no ",
        "scaling."),
      class = "nestimate_bad_input", call = NULL))
  }

  states <- x$nodes$label
  n <- length(states)
  counts <- x$frequency_matrix[states, states, drop = FALSE]
  W <- x$weights[states, states, drop = FALSE]
  dn <- list(states, states)

  # ---- Nested in actors: each row's counts scaled to its effective size ----
  design <- NULL
  if (!is.null(actor)) {
    design <- .ct_design_effects(x, states, actor, min_actors)
    counts <- counts / design$design_effect
  }

  # ---- Beta posterior per edge (Dirichlet rows) ----
  a <- counts + prior
  rowA <- matrix(rowSums(a), n, n, dimnames = dn)   # row-constant concentration
  b <- rowA - a
  mean_mat <- a / rowA
  sd_mat <- sqrt(a * b / (rowA^2 * (rowA + 1)))
  ci_lower <- matrix(qbeta(ci_level / 2, a, b), n, n, dimnames = dn)
  ci_upper <- matrix(qbeta(1 - ci_level / 2, a, b), n, n, dimnames = dn)

  # ---- Stability / threshold decision (analytic p = posterior mass) ----
  if (inference == "stability") {
    cr_lo <- pmin(W * consistency_range[1], W * consistency_range[2])
    cr_hi <- pmax(W * consistency_range[1], W * consistency_range[2])
    p_out <- pbeta(cr_lo, a, b) + (1 - pbeta(cr_hi, a, b))   # mass outside band
    p_values <- matrix(p_out, n, n, dimnames = dn)
    cr_lower <- matrix(cr_lo, n, n, dimnames = dn)
    cr_upper <- matrix(cr_hi, n, n, dimnames = dn)
  } else {
    if (is.null(edge_threshold)) {
      nz <- W[W != 0]
      edge_threshold <- if (length(nz)) unname(quantile(nz, 0.10)) else 0
    }
    p_values <- matrix(pbeta(edge_threshold, a, b), n, n, dimnames = dn)  # mass below
    cr_lower <- matrix(0, n, n, dimnames = dn)
    cr_upper <- matrix(0, n, n, dimnames = dn)
  }

  sig_mask <- (p_values < ci_level) & (W != 0)
  significant <- W * sig_mask

  stats <- list(mean = mean_mat, sd = sd_mat, p_values = p_values,
                ci_lower = ci_lower, ci_upper = ci_upper,
                cr_lower = cr_lower, cr_upper = cr_upper)

  # ---- Summary + pruned model (reuse the bootstrap builders) ----
  summary_df <- .build_bootstrap_summary(
    stats = stats, original_matrix = W, states = states,
    directed = x$directed, ci_level = ci_level, inference = inference
  )
  if (!is.null(design)) {
    summary_df$nested <- design$nested[match(summary_df$from, design$state)]
  }
  pruned_edges <- .extract_edges_from_matrix(significant, directed = x$directed)
  model <- list(
    weights = significant, nodes = x$nodes, edges = pruned_edges,
    directed = x$directed, method = x$method, params = x$params,
    scaling = x$scaling, threshold = x$threshold, n_nodes = n,
    n_edges = nrow(pruned_edges), level = ci_level,
    meta = list(source = "nestimate", layout = NULL,
                tna = list(method = x$method)),
    node_groups = NULL
  )
  class(model) <- c("netobject", "cograph_network")

  result <- list(
    original          = x,
    mean              = mean_mat,
    sd                = sd_mat,
    p_values          = p_values,
    significant       = significant,
    ci_lower          = ci_lower,
    ci_upper          = ci_upper,
    cr_lower          = cr_lower,
    cr_upper          = cr_upper,
    summary           = summary_df,
    model             = model,
    method            = x$method,
    params            = x$params,
    iter              = NA_integer_,
    ci_level          = ci_level,
    inference         = inference,
    consistency_range = consistency_range,
    edge_threshold    = edge_threshold,
    ci_method         = "analytic",
    prior             = prior,
    actor             = actor,
    min_actors        = min_actors,
    design_effect     = design
  )
  class(result) <- c("net_certainty", "net_bootstrap")
  .declare_source_fill(result, x)
}

#' @rdname bayes_certainty
#' @export
certainty <- bayes_certainty


#' @rdname bayes_certainty
#' @export
print.net_certainty <- function(x, ...) {
  method_labels <- c(
    relative = "Transition Network (relative)",
    tna      = "Transition Network (relative)"
  )
  lbl <- method_labels[.resolve_method_alias(x$method)]
  label <- if (is.na(lbl)) sprintf("Network (%s)", x$method) else unname(lbl)
  dir_label <- if (x$original$directed) "directed" else "undirected"
  ci_pct <- sprintf("%d%%", round((1 - x$ci_level) * 100))
  n_orig <- x$original$n_edges
  n_sig <- x$model$n_edges

  s <- x$summary
  if (!is.null(s) && nrow(s) > 0L) {
    sig_s <- s[s$sig, , drop = FALSE]
    if (nrow(sig_s) > 0L) {
      sig_s <- sig_s[order(abs(sig_s$mean), decreasing = TRUE), , drop = FALSE]
      top <- head(sig_s, 5L)
      lbl   <- paste0(top$from, " \u2192 ", top$to)
      width <- .edge_label_width(lbl)
      .cat_edge_table_header(width, ci_pct)
      lbl2  <- .pad_label(lbl, width)
      stars <- ifelse(top$p_value < 0.001, "***",
                      ifelse(top$p_value < 0.01, "** ", "*  "))
      cat(sprintf("  %s  %6.3f  [%5.3f, %5.3f]  %s\n",
                  lbl2, top$mean, top$ci_lower, top$ci_upper, stars),
          sep = "")
      if (nrow(sig_s) > 5L)
        cat(sprintf("  ... and %d more certain edges\n", nrow(sig_s) - 5L))
      cat("\n")
    }
  }

  cat(sprintf("Certainty (Dirichlet)  [%s | %s]\n", label, dir_label))
  cat(sprintf("  Prior      : Dirichlet(%.2f)  |  Nodes : %d\n",
              x$prior, x$original$n_nodes))
  if (!is.null(x$actor)) {
    de <- x$design_effect
    nested <- de$nested
    cat(sprintf("  Nested in  : %s  |  Design effect %s  |  %d of %d states nested\n",
                x$actor,
                if (any(nested)) sprintf("%.2f to %.2f", min(de$design_effect[nested]),
                                         max(de$design_effect[nested])) else "1 (none nested)",
                sum(nested), nrow(de)))
    left <- de$state[!nested & de$transitions > 0]
    if (length(left)) {
      cat(sprintf("  Not nested : %s (fewer than %d actors; transitions taken as independent)\n",
                  paste(left, collapse = ", "), x$min_actors))
    }
  }
  cat(sprintf("  Edges      : %d certain / %d total\n", n_sig, n_orig))
  cat(sprintf("  CI         : %s  |  Inference: %s", ci_pct, x$inference))
  if (x$inference == "stability") {
    cat(sprintf("  |  CR [%.2f, %.2f]",
                x$consistency_range[1L], x$consistency_range[2L]))
  } else {
    cat(sprintf("  |  Threshold: %g", x$edge_threshold))
  }
  cat("\n")
  invisible(x)
}


#' @rdname bayes_certainty
#' @export
summary.net_certainty <- function(object, table = c("edges", "states"), ...) {
  table <- match.arg(table)
  if (identical(table, "edges")) return(NextMethod())
  if (is.null(object$design_effect)) {
    stop(errorCondition(
      "`table = \"states\"` needs a certainty nested in actors: rerun with `actor`.",
      class = "nestimate_bad_input", call = NULL))
  }
  object$design_effect
}

#' @rdname bayes_certainty
#' @export
summary.net_certainty_group <- function(object, table = c("edges", "states"), ...) {
  table <- match.arg(table)
  do.call(rbind, lapply(names(object), function(nm) {
    df <- summary(object[[nm]], table = table)
    df$group <- rep(nm, nrow(df))
    df[c("group", setdiff(names(df), "group"))]
  }))
}

#' Design effect of every state for bayes_certainty(actor = )
#'
#' For each state, the actors x destinations table of departures gives a
#' Pearson chi-square X2. Under a Dirichlet-multinomial with intraclass
#' correlation rho its expectation is approximately
#' `(K - 1) * sum((1 - n_u / N) * (1 + (n_u - 1) * rho))` (Brier, 1980;
#' Koehler & Wilson, 1986), so rho is estimated by moments and truncated to
#' the interval from 0 to 1; the design effect of the pooled proportion is
#' `sum(n_u * (1 + (n_u - 1) * rho)) / N`, X2 / df for equal sizes. No prior
#' and no iteration: under identical actors the estimate is 1 or close to
#' it. A state left by fewer than `min_actors` actors keeps design effect 1.
#' @noRd
.ct_design_effects <- function(x, states, actor, min_actors) {
  k <- length(states)
  u <- .bc_unit_counts(x, states, actor, "the network", caller = "bayes_certainty()")
  rows <- lapply(seq_len(k), function(r) {
    N <- u$units[, (r - 1L) * k + seq_len(k), drop = FALSE]
    n_u <- rowSums(N)
    out <- data.frame(state = states[r], transitions = sum(n_u), units = sum(n_u > 0),
                      icc = NA_real_, design_effect = 1, effective_transitions = sum(n_u),
                      nested = FALSE, stringsAsFactors = FALSE)
    if (out$units < min_actors) return(out)
    rho <- .ct_moment_icc(N)
    deff <- sum(n_u * (1 + (n_u - 1) * rho)) / sum(n_u)
    out$icc <- rho
    out$design_effect <- deff
    out$effective_transitions <- sum(n_u) / deff
    out$nested <- TRUE
    out
  })
  do.call(rbind, rows)
}

#' Moment estimate of the intraclass correlation of an actors x destinations table
#' @noRd
.ct_moment_icc <- function(N) {
  N <- N[rowSums(N) > 0, colSums(N) > 0, drop = FALSE]
  n <- rowSums(N)
  total <- sum(n)
  destinations <- ncol(N)
  # one destination, or one actor: nothing varies between actors
  if (destinations < 2L || nrow(N) < 2L) return(0)
  expected <- outer(n, colSums(N) / total)
  x2 <- sum((N - expected)^2 / expected)
  w <- 1 - n / total
  spread <- sum(w * (n - 1))
  # every actor left the state once: clustering cannot be seen
  if (spread <= 0) return(0)
  rho <- (x2 / (destinations - 1) - sum(w)) / spread
  min(max(rho, 0), 1)
}
