# ==============================================================================
# compare_networks(): descriptive N-way network comparison with optional
# inference. One tidy object, one colour contract (see compare_networks_plot.R).
# ==============================================================================

#' Compare two or more networks
#'
#' @description
#' `compare_networks()` compares two or more networks cell by cell, node by
#' node, and across global metrics. It returns a comparison object that holds
#' every pairwise result in one place. You can compare every pair of networks,
#' or compare every network against one reference. The function accepts any mix
#' of network objects, groups of networks, transition network models, and
#' square weight matrices, provided they share the same nodes in the same
#' order. Each table includes a `pair` column, so one call to a table helper
#' returns results for every pair. By default, the comparison is descriptive.
#' Setting `test` adds permutation, Bayesian, or bootstrap evidence to the same
#' tables.
#'
#' Every difference is `diff = a - b`, subtracting network `b` from network `a`
#' in a pair of point estimates. Similarity metrics such as Pearson, cosine,
#' and Jaccard in the global table show how alike two weight matrices are.
#' Neither a similarity metric nor a large `diff` shows whether a difference
#' exceeds sampling variation. To test that, rerun with `test = "permutation"`
#' (or `test = "bayes"` for relative or frequency networks) and read the `sig`
#' column. Use `adjust` when you read many edges at once. `plot()` draws one
#' view of the comparison per call.
#'
#' @details
#' ## Cells and guarding
#'
#' Every cell of the weight matrix becomes a row in the edge table, including
#' the diagonal and absent edges with weight `0`. When both networks in a pair
#' are undirected, only cells with `from <= to` are kept. Any difference
#' smaller than `sqrt(.Machine$double.eps)` is treated as no difference
#' (`higher = "equal"`).
#'
#' Ratios are guarded against `Inf` and `NaN` without adding pseudo-counts.
#' `ratio` is `NA` when `weight_b` is `0`. `rel_diff`, computed as
#' `abs(diff) / (abs(a) + abs(b))`, is `NA` when both weights are `0`.
#' `log_ratio`, computed as `log1p(a) - log1p(b)`, is `NA` when either weight
#' is negative.
#'
#' ## Inference
#'
#' * `"permutation"`: Runs pairwise permutation tests and adds `perm_effect`,
#'   `perm_p`, and `perm_sig` to the edge and node tables. It also adds two
#'   global rows with permutation p-values: `M` (sum of absolute differences
#'   across all cells) and `S` (largest absolute difference). With `actor`,
#'   whole actors are shuffled and the global table gains `"ICC"`,
#'   `"Design effect (edges)"`, and `"Design effect (M)"` under the category
#'   `"Nesting"`.
#' * `"bayes"`: Runs pairwise Bayesian comparisons with prior `0.5` and `iter`
#'   draws, adding `bayes_diff` (the posterior mean difference),
#'   `bayes_ci_lower`, `bayes_ci_upper`, `bayes_pd` (the probability of
#'   direction), `bayes_p` (`2 * (1 - pd)`), and `bayes_sig` to the edge table.
#'   For frequency networks, `bayes_diff` is the posterior median log rate
#'   ratio, and its interval and `rope` are on that scale. For relative
#'   networks, `bayes_sig` requires the credible interval to exclude `0`, the
#'   absolute posterior mean difference to exceed `0.01`, and the bound nearest
#'   `0` to exceed `0.001` in absolute value; frequency networks use rate-ratio
#'   rules. With `rope`, it also adds `bayes_p_rope` (normal-approximation
#'   probability inside `[-rope, rope]`) and `bayes_decision`, which is
#'   `"different"` when the credible interval lies wholly outside the region,
#'   `"equivalent"` when it lies wholly inside, and `"undecided"` otherwise.
#' * `"bootstrap"`: Runs pairwise vertex bootstraps and adds structural rows
#'   (density, mean weight, centralization, and reciprocity for directed
#'   networks) to the global table with `boot_observed_a`, `boot_observed_b`,
#'   `boot_se`, `boot_ci_lower`, `boot_ci_upper`, `boot_z`, `boot_p`, and
#'   `boot_sig`. Bootstrap uses weights only, so plain matrices work, whereas
#'   permutation and Bayesian tests require networks from [build_network()]
#'   that keep their data, or tna models. A tna model is rebuilt from its
#'   sequences when these reproduce its weights.
#' * Summary columns: `sig` and `evidence` take permutation results when
#'   available (edge and node tables), and otherwise Bayesian results (edge
#'   table only).
#'
#' ## Networks on different scales
#'
#' Weights are compared as estimated unless `scaling` is set. A message notes
#' that differences are unreliable when networks mix weight types (counts
#' versus probabilities, or probabilities versus correlations), hold raw counts
#' or co-occurrences with different totals, or, for weights of unknown origin,
#' differ more than tenfold in maximum weight. Raw counts grow with the amount
#' of data. Prefer networks built with the same normalization such as
#' `"relative"`, or use `scaling = "row"` for transition counts, which gives
#' the differences of relative networks, and `scaling = "frobenius"` for
#' co-occurrence, which keeps the matrix symmetric.
#'
#' ## Reading the figures
#'
#' Every view that shows a difference follows one colour contract: `"#4A6FE3"`
#' marks `network_a` (the reference when set) as higher, `"#D33F6A"` marks
#' `network_b` as higher, and grey marks no difference, always plotting
#' `diff = a - b`. Line style repeats the sign on the edge, node and inference
#' views: solid lines mean `a` is higher and dashed lines mean `b` is higher.
#' Printed labels keep their signs. On the edge and node views, a circle marks
#' the value of `a` and a square the value of `b`. When a permutation or
#' Bayesian test is run, these three views fade non-significant differences
#' rather than deleting them. Significant differences are starred on the edge
#' and node views (`**` for `p < 0.01`, `***` for `p < 0.001`, `*` otherwise)
#' and carry their p-values on the inference view. The heatmap outlines
#' non-significant cells with a dotted border.
#'
#' @param ... Two or more networks to compare, supplied as a mix of networks
#'   from [build_network()], network groups (compared individually while keeping
#'   their names), networks from the cograph and psychnets packages,
#'   [build_mcml()] models, models and group models from the tna package, square
#'   numeric matrices, or one unnamed list of these inputs. Name arguments to
#'   label the networks, as in `early = a, late = b`; an unnamed network takes
#'   its estimation method as a name, and an unnamed matrix is called
#'   `network_1`, `network_2` and so on by its position. For `plot()`, extra
#'   arguments are passed to `cograph::splot()` in the `"networks"` and
#'   `"difference"` views (such as `layout`, `node_size`, or `minimum`) and
#'   ignored elsewhere; `print()` ignores them.
#' @param reference The network against which every other network is compared,
#'   given by name or index. It always serves as `network_a` in its pairs, so
#'   `diff = reference - other`. The default is `NULL`, which compares all pairs.
#' @param scaling A rescaling applied to every weight matrix before comparison.
#'   `"none"` (the default) keeps the weights as estimated. `"minmax"`, `"max"`,
#'   `"rank"`, `"zscore"`, `"robust"` (median and median absolute deviation),
#'   `"log"`, `"log1p"`, `"softmax"`, and `"quantile"` (empirical percentile)
#'   transform all cells of a matrix together. `"frobenius"` divides by the
#'   Frobenius norm, and `"row"` scales each row so absolute weights sum to `1`.
#'   `"log"` requires strictly positive weights, and `"log1p"` requires weights
#'   of at least `-1`. Statistical tests are defined on unscaled estimates, so
#'   `scaling` must remain `"none"` when `test` is used. See *Networks on
#'   different scales*.
#' @param measures Centrality measures included in the node table, defaulting
#'   to `c("InStrength", "OutStrength", "Betweenness")`. You may supply any
#'   subset of `"OutStrength"`, `"InStrength"`, `"ClosenessIn"`,
#'   `"ClosenessOut"`, `"Closeness"`, `"Betweenness"`, `"BetweennessRSP"`,
#'   `"Diffusion"`, and `"Clustering"`, or `"all"` for all nine. `NULL` or
#'   `character(0)` skips the node table, and unknown names are dropped with a
#'   warning.
#' @param labels Replacement names for the networks, one per network after
#'   expanding groups, overriding argument names. The default is `NULL`. In
#'   `plot()`, `labels` controls whether the edge and node views print signed
#'   differences and the inference view prints p-values (default `TRUE`);
#'   heatmaps always print their values.
#' @param test Inference methods to add, chosen from `"none"` (default),
#'   `"permutation"`, `"bayes"`, and `"bootstrap"`. Each method populates its own
#'   columns (see *Details*). Permutation and Bayesian tests require networks
#'   that carry their underlying data and share one estimation method, and the
#'   Bayesian test requires `"relative"` or `"frequency"` networks. Permutation
#'   and bootstrap tests are not allowed on latency networks.
#' @param iter The number of permutations, posterior draws, or bootstrap
#'   replicates per pair, at least `2`. The default is `1000L`.
#' @param alpha The significance level for permutation and bootstrap tests,
#'   strictly between `0` and `1` (default `0.05`). Bayesian credible intervals
#'   cover `1 - alpha`.
#' @param adjust The multiplicity adjustment for permutation p-values,
#'   accepting any method supported by `p.adjust()` (default `"none"`). It is
#'   applied within each pair and separately to the edge and node tables.
#' @param paired Whether networks contain paired observations so permutations
#'   swap members within each pair instead of shuffling all labels (default
#'   `FALSE`). Paired networks must have the same number of sequences, and
#'   `paired = TRUE` cannot be combined with `actor`.
#' @param rope The half-width of a region of practical equivalence on the
#'   difference scale for the Bayesian test (default `NULL`). When set, it adds
#'   `bayes_p_rope` and `bayes_decision` to the edge table.
#' @param seed An integer seed passed unchanged to every pairwise test for
#'   reproducibility (default `NULL`). The results are those of [permutation()],
#'   [bayes_compare()] and [vertex_compare()] called with the same seed.
#' @param actor Column name or nested hierarchy of column names identifying the
#'   actor for each sequence, such as `"student_id"` or `c("Group", "Student")`
#'   from outermost to innermost (default `NULL`). It requires
#'   `test = "permutation"` and shuffles whole actors or nested units;
#'   see *Nested data and actor* and *ICC and design effect* in the permutation
#'   documentation. Use it when groups contain distinct actors so shuffling
#'   sequences is not too liberal; when the groups vary within the same actors,
#'   such as pre-test and post-test sessions of the same students, `actor`
#'   shuffles within each actor and the plain test is also valid. With several
#'   columns, labels are shuffled at the level where they are assigned, within
#'   the units above it, and the ICC is that of the innermost level.
#' @param x A comparison object returned by `compare_networks()`, passed to
#'   `print()` and `plot()`.
#' @param digits The number of decimal places shown in printed and plotted
#'   values (default `2L`).
#' @param type The plot view to draw, one per call.
#'   * `"networks"` (default): Draws each network once.
#'   * `"difference"`: Draws the signed difference network of each pair. With
#'     `test = "permutation"`, it draws the graph of that pair's [permutation()]
#'     result, with the significant differences starred.
#'   * `"edges"`: Draws a ranked dumbbell of the largest edge differences.
#'   * `"nodes"`: Draws the same dumbbell for the centralities.
#'   * `"global"`: Shows the 22 comparison metrics as points, plus the inference
#'     rows when `test` was run. Bootstrap intervals are drawn, and p-values are
#'     printed when one pair is shown.
#'   * `"heatmap"`: Draws the signed difference matrix.
#'   * `"scatter"`: Plots the weights of one network against those of the other.
#'   * `"inference"`: Draws a forest of the edge differences, with credible
#'     intervals when the Bayesian test ran and the p-value printed per edge. It
#'     requires `test` to have been run.
#' @param pair Which pairwise comparisons to plot (default `NULL` for all
#'   pairs). You can pass pair labels such as `"A vs B"`, two network names in
#'   either order such as `c("A", "B")`, one network name to select all pairs
#'   containing it, or pair indices; for `"networks"`, this selects the
#'   participating networks.
#' @param combined Whether multi-pair views appear in one figure (default
#'   `TRUE`, faceting ggplot views and tiling base plots on one page). When
#'   `FALSE`, ggplot views return a named list of single-pair plots and base
#'   views draw one panel per page.
#' @param top_n The number of edges shown per pair in `"edges"` and
#'   `"inference"` plots, ordered by largest absolute difference (default `20L`).
#' @param measure Centrality measures shown in the `"nodes"` plot (default
#'   `NULL`, meaning all measures present in the comparison object).
#' @param what Deprecated alias for `type`, kept for backward compatibility.
#' @return
#' The function returns a comparison object. `print()` prints one line per pair
#' (Pearson correlation, mean and maximum absolute difference, and largest
#' change) and returns the object invisibly. `summary()` returns one row per
#' pair, [edge_differences()], [node_differences()], [global_differences()] and
#' [network_metrics()] return the full tables, and `plot()` draws one view per
#' call. The object contains:
#'
#' * `networks`: Input networks converted to network objects with scaled
#'   weights.
#' * `matrices`: Scaled weight matrices.
#' * `pairs`: Pair metadata with `pair`, `network_a`, and `network_b`.
#' * `edges`: Edge comparison rows with `pair`, `network_a`, `network_b`,
#'   `from`, `to`, `weight_a`, `weight_b`, `diff`, `abs_diff`, `rel_diff`,
#'   `ratio`, `log_ratio`, `rank_a`, `rank_b` (within-network cell rank,
#'   smallest `1`, ties averaged), `rank_diff` (`rank_a - rank_b`),
#'   `percentile_diff` (the cell's empirical percentile among the cells of `a`
#'   minus that in `b`), `status` (`"both"`, `"only_a"`, `"only_b"`, or
#'   `"neither"`, a weight counting as absent when its absolute value is at
#'   most `sqrt(.Machine$double.eps)`), `higher` (the name of the higher
#'   network, or `"equal"`), and inference columns.
#' * `nodes`: Node centrality comparison rows with `pair`, `network_a`,
#'   `network_b`, `node`, `measure`, `value_a`, `value_b`, `diff`, `abs_diff`,
#'   `rank_a`, `rank_b` (the node's rank on the measure within its network,
#'   smallest `1`, ties averaged), `higher`, and inference columns, or `NULL`
#'   when `measures` is empty.
#' * `global`: Pairwise global metrics (22 descriptive metrics across five
#'   categories plus inference rows) with `pair`, `network_a`, `network_b`,
#'   `category`, `metric`, `key`, `value`, and inference columns.
#' * `network_metrics`: Per-network structural metrics with `network`,
#'   `metric`, and `value`.
#' * `differences`: Pairwise difference objects from [subtract_networks()], one
#'   per pair.
#' * `permutations`: Pairwise permutation outputs, named by pair, when
#'   `test = "permutation"`.
#' * Settings fields: `scaling`, `reference`, `measures`, `test`, `iter`,
#'   `alpha`, `adjust`, `paired`, `rope`, `actor`, `directed`, `n_networks`,
#'   and `n_pairs`.
#'
#' For `plot()`, ggplot views (`"edges"`, `"nodes"`, `"global"`, `"heatmap"`,
#' `"scatter"`, `"inference"`) return a plot or, with `combined = FALSE`, an
#' invisible named list of single-pair plots. Base graphics views (`"networks"`
#' and `"difference"`) draw with `cograph::splot()` when cograph is installed,
#' and otherwise with a built-in circular drawer that ignores `...`. They
#' return `NULL` invisibly.
#' @seealso
#' [compare_model()] (two-network predecessor), [permutation()],
#' [bayes_compare()], [vertex_compare()], [subtract_networks()].
#' @examples
#' # Regulation networks for the three courses, compared pairwise.
#' courses <- build_network(group_regulation_long, method = "relative",
#'                          actor = "Actor", action = "Action", time = "Time",
#'                          group = "Course")
#' cmp <- compare_networks(courses)
#' cmp
#' summary(cmp)
#' # `pair` takes the two network names, in either order.
#' edge_differences(cmp, pair = c("A", "B"))
#' global_differences(cmp, pair = c("A", "B"))
#' plot(cmp)                                    # each network once
#' plot(cmp, type = "difference")               # signed difference per pair
#' plot(cmp, type = "edges", pair = c("A", "B"))
#' \donttest{
#' # High against low achievers, with a permutation test on every edge.
#' achievers <- build_network(group_regulation_long, method = "relative",
#'                            actor = "Actor", action = "Action",
#'                            time = "Time", group = "Achiever")
#' cmp_perm <- compare_networks(achievers, test = "permutation",
#'                              iter = 20, seed = 1)
#' summary(cmp_perm)
#' plot(cmp_perm, type = "inference", top_n = 10)
#' }
#' @export
compare_networks <- function(...,
                             reference = NULL,
                             scaling = c("none", "minmax", "max", "rank",
                                         "zscore", "robust", "log", "log1p",
                                         "softmax", "quantile", "frobenius",
                                         "row"),
                             measures = c("InStrength", "OutStrength",
                                          "Betweenness"),
                             labels = NULL,
                             test = "none",
                             iter = 1000L,
                             alpha = 0.05,
                             adjust = "none",
                             paired = FALSE,
                             rope = NULL,
                             seed = NULL,
                             actor = NULL) {
  scaling <- match.arg(scaling)
  .cn_assert(
    "`test` must be a character vector" = is.character(test) && length(test) >= 1L,
    "`iter` must be a single integer >= 2" =
      is.numeric(iter) && length(iter) == 1L && is.finite(iter) && iter >= 2,
    "`alpha` must be a single number in (0, 1)" =
      is.numeric(alpha) && length(alpha) == 1L && alpha > 0 && alpha < 1,
    "`adjust` must be a single string" =
      is.character(adjust) && length(adjust) == 1L,
    "`paired` must be TRUE or FALSE" = isTRUE(paired) || isFALSE(paired),
    "`rope` must be NULL or a single positive number" =
      is.null(rope) || (is.numeric(rope) && length(rope) == 1L && rope > 0),
    "`seed` must be NULL or a single number" =
      is.null(seed) || (is.numeric(seed) && length(seed) == 1L),
    "`actor` must be NULL or one or more distinct column names" =
      is.null(actor) || (is.character(actor) && length(actor) >= 1L &&
                           !anyNA(actor) && all(nzchar(actor)) &&
                           anyDuplicated(actor) == 0L)
  )
  test <- match.arg(test, c("none", "permutation", "bayes", "bootstrap"),
                    several.ok = TRUE)
  test <- setdiff(test, "none")
  if (!is.null(actor) && !"permutation" %in% test) {
    .cn_stop(paste0("`actor` applies to the permutation backend; use ",
                    "`test = \"permutation\"`."), "actor_needs_permutation")
  }
  iter <- as.integer(iter)
  measures <- .cn_resolve_measures(measures)

  collected <- .cn_collect(list(...), labels)
  nets <- collected$networks
  net_names <- names(nets)
  n_networks <- length(nets)
  if (n_networks < 2L) {
    .cn_stop("`compare_networks()` needs at least two networks.", "too_few")
  }

  raw_mats <- lapply(nets, `[[`, "weights")
  .cn_validate_matrices(raw_mats, net_names)
  directed <- vapply(nets, function(z) isTRUE(z$directed), logical(1))
  names(directed) <- net_names

  if (length(test) > 0L && scaling != "none") {
    .cn_stop(paste0("Inference is defined on the networks as estimated; use ",
                    "scaling = \"none\" together with `test`."),
             "scaling_inference")
  }
  .cn_check_scaling_domain(raw_mats, scaling)
  mats <- lapply(raw_mats, .apply_compare_scaling, scaling = scaling)
  # every other scaling puts the networks on one scale
  if (scaling %in% c("none", "log", "log1p")) .cn_note_scales(nets)
  # a scaled network keeps its edges; their weights are the scaled matrix's
  nets <- Map(function(net, W) {
    net$weights <- W
    if (scaling != "none" && is.data.frame(net$edges) && nrow(net$edges) > 0L) {
      net$edges$weight <- W[cbind(net$edges$from, net$edges$to)]
    }
    net
  }, nets, mats)

  pairs <- .cn_pairs(net_names, reference)
  pair_rows <- split(pairs, seq_len(nrow(pairs)))
  # every pair gets `seed` itself, as permutation() does for its own pairs
  seeds <- rep(list(seed), nrow(pairs))

  if (any(test %in% c("permutation", "bootstrap"))) {
    .stop_latency_resampling(nets, "compare_networks()")
  }
  if (length(test) > 0L) {
    .cn_check_test_support(nets, pairs, test)
  }

  edges <- do.call(rbind, lapply(pair_rows, function(pr) {
    .cn_edge_table(mats[[pr$network_a]], mats[[pr$network_b]], pr,
                   both_undirected = !directed[[pr$network_a]] &&
                     !directed[[pr$network_b]])
  }))
  rownames(edges) <- NULL

  global <- do.call(rbind, lapply(pair_rows, function(pr) {
    .cn_global_table(mats[[pr$network_a]], mats[[pr$network_b]], pr)
  }))
  rownames(global) <- NULL

  network_metrics <- do.call(rbind, Map(function(nm, W, d) {
    sm <- .summary_metrics_from_weights(W, directed = d)
    # Zero out floating-point noise (e.g. centralization ~1e-16) so the
    # column prints in fixed notation next to the integer counts.
    data.frame(network = nm, metric = sm$metric, value = .cn_zap(sm$value),
               stringsAsFactors = FALSE)
  }, net_names, mats, directed))
  rownames(network_metrics) <- NULL

  nodes <- NULL
  if (length(measures) > 0L) {
    cents <- Map(function(W, d) {
      cm <- .perm_centralities_mat(W, rownames(W), d, measures)
      dim(cm) <- c(nrow(W), length(measures))
      dimnames(cm) <- list(rownames(W), measures)
      cm
    }, mats, directed)
    nodes <- do.call(rbind, lapply(pair_rows, function(pr) {
      .cn_node_table(cents[[pr$network_a]], cents[[pr$network_b]], pr,
                     measures)
    }))
    rownames(nodes) <- NULL
  }

  differences <- lapply(pair_rows, function(pr) {
    subtract_networks(nets[[pr$network_a]], nets[[pr$network_b]])
  })
  names(differences) <- pairs$pair

  result <- list(
    networks = nets,
    matrices = mats,
    pairs = pairs,
    edges = edges,
    nodes = nodes,
    global = global,
    network_metrics = network_metrics,
    differences = differences,
    scaling = scaling,
    reference = if (is.null(reference)) NULL else pairs$network_a[1L],
    measures = measures,
    test = if (length(test) == 0L) "none" else test,
    iter = iter,
    alpha = alpha,
    adjust = adjust,
    paired = paired,
    rope = rope,
    actor = actor,
    directed = directed,
    n_networks = n_networks,
    n_pairs = nrow(pairs)
  )

  if (length(test) > 0L) {
    result <- .cn_add_inference(result, nets, pair_rows, seeds, test,
                                iter, alpha, adjust, paired, rope, measures,
                                actor)
  }

  structure(result, class = "net_network_comparison")
}


# ---- Conditions ----------------------------------------------------------

# .assert() whose error also carries `nestimate_compare_error`, the class of
# every other compare_networks() refusal.
.cn_assert <- function(...) {
  withCallingHandlers(
    eval.parent(substitute(stopifnot(...))),
    error = function(e) {
      stop(errorCondition(conditionMessage(e),
                          class = c("nestimate_compare_error",
                                    "nestimate_bad_input"), call = NULL))
    })
}

.cn_stop <- function(msg, class) {
  # every compare_networks() refusal is about its input, so it is also a
  # nestimate_bad_input, as everywhere else in the package
  stop(errorCondition(msg, class = c(paste0("nestimate_compare_", class),
                                     "nestimate_compare_error",
                                     "nestimate_bad_input"),
                      call = NULL))
}

.cn_warn <- function(msg, class) {
  warning(warningCondition(msg, class = c(paste0("nestimate_compare_", class),
                                          "nestimate_compare_warning"),
                           call = NULL))
}


# ---- Scales ----------------------------------------------------------------

# What a network's weights measure, read from the weights first: raw sums
# (counts, co-occurrence, decayed counts) exceed 1, transition probabilities
# sum to 1 by row. "other" is a bounded weight of unknown meaning.
.cn_scale_kind <- function(net) {
  W <- net$weights
  method <- if (is.character(net$method)) net$method[1L] else ""
  if (method %in% c("ising", "mgm")) return("regression coefficients")
  unscaled <- is.null(net$scaling) || identical(net$scaling, "none")
  # counts of a few events can all be 0 or 1
  if (method %in% c("frequency", "co_occurrence", "reverse") && unscaled) {
    return("raw")
  }
  # known before the rows are looked at: correlations can sum to 1 too
  if (method %in% c("cor", "pcor", "glasso") && unscaled) {
    return("correlations")
  }
  if (any(abs(W) > 1 + .cn_tol)) return("raw")
  if (!unscaled) {
    return(paste(c("scaled", net$scaling), collapse = " "))
  }
  sums <- rowSums(W)
  if (all(W >= 0) && any(W > 0) &&
      all(abs(sums - 1) < 1e-6 | sums == 0)) return("probabilities")
  if (identical(method, "latency")) return("reply speeds")
  "other"
}

# Say that the networks are on different scales: different kinds of weight,
# raw sums with unequal totals (they grow with the amount of data), or weights
# of unknown meaning whose largest values differ tenfold. A network without
# edges has no scale. Class nestimate_different_scales.
.cn_note_scales <- function(nets) {
  nets <- Filter(function(net) any(net$weights != 0), nets)
  if (length(nets) < 2L) return(invisible(FALSE))
  kinds <- vapply(nets, .cn_scale_kind, character(1))
  largest <- vapply(nets, function(net) max(abs(net$weights)), numeric(1))
  total <- vapply(nets, function(net) sum(abs(net$weights)), numeric(1))
  unequal <- function(v) diff(range(v)) > .cn_tol * max(v)
  known <- unique(kinds[kinds != "other"])
  raw <- kinds == "raw"
  different <- length(known) > 1L || (any(raw) && !all(raw)) ||
    (all(raw) && unequal(total)) ||
    (any(kinds == "other") && max(largest) > 10 * min(largest))
  if (!different) return(invisible(FALSE))
  shown <- utils::head(seq_along(nets), 6L)
  totals <- paste(names(nets)[shown], vapply(total[shown], function(v)
    format(signif(v, 3), big.mark = ",", scientific = FALSE), character(1)),
    sep = " = ", collapse = ", ")
  # base R has no messageCondition(); add the class to a simpleMessage
  cond <- simpleMessage(paste0(
    "The networks are on different scales, so the difference measures are ",
    "not reliable (sum of weights: ", totals,
    if (length(nets) > 6L) ", ...", "). Compare networks built with the same ",
    "normalised method, such as \"relative\", or rescale them with `scaling`: ",
    "\"row\" for transition counts, \"frobenius\" for co-occurrence.\n"))
  class(cond) <- c("nestimate_different_scales", class(cond))
  message(cond)
  invisible(TRUE)
}


# ---- Input collection ------------------------------------------------------

.cn_resolve_measures <- function(measures) {
  if (is.null(measures) || length(measures) == 0L) return(character(0))
  .cn_assert("`measures` must be a character vector" = is.character(measures))
  if (length(measures) == 1L && identical(tolower(measures), "all")) {
    return(.centrality_all_measures())
  }
  valid <- .centrality_builtin_measures()
  bad <- setdiff(measures, valid)
  if (length(bad) > 0L) {
    .cn_warn(paste0("Unknown centrality measure(s) ignored: ",
                    paste(bad, collapse = ", "), ". Valid: ",
                    paste(valid, collapse = ", "), "."),
             "unknown_measure")
  }
  intersect(measures, valid)
}

# Flatten `...` into a named list of netobjects. Groups contribute their
# members; an unnamed plain list is recursed once.
.cn_collect <- function(dots, labels) {
  arg_names <- names(dots) %||% rep("", length(dots))
  arg_names[is.na(arg_names)] <- ""
  units <- Map(.cn_expand, dots, arg_names, seq_along(dots))
  units <- unlist(units, recursive = FALSE)
  nets <- lapply(units, `[[`, "net")
  auto_names <- vapply(units, `[[`, character(1), "name")
  if (!is.null(labels)) {
    if (!is.character(labels) || length(labels) != length(nets)) {
      .cn_stop(sprintf("`labels` must be a character vector of length %d (one per network); got length %d.",
                       length(nets), length(labels)), "labels_length")
    }
    auto_names <- labels
  }
  names(nets) <- make.unique(auto_names, sep = "_")
  list(networks = nets)
}

# One argument -> list of list(net = netobject, name = character)
.cn_expand <- function(obj, arg_name, position, depth = 0L) {
  is_group <- inherits(obj, "netobject_group") || inherits(obj, "group_tna")
  if (inherits(obj, "mcml")) {
    obj <- as_tna(obj)
    is_group <- inherits(obj, "netobject_group")
  }
  if (is_group) {
    member_names <- names(obj) %||% paste0(arg_name %||% "group", "_",
                                            seq_along(obj))
    member_names[!nzchar(member_names)] <- paste0("group_", which(!nzchar(member_names)))
    return(unlist(Map(function(member, nm) {
      list(list(net = .cn_as_netobject(member, nm), name = nm))
    }, unclass(obj), member_names), recursive = FALSE))
  }
  plain_list <- is.list(obj) && !is.data.frame(obj) &&
    is.null(attr(obj, "class"))
  if (plain_list) {
    if (depth > 0L) {
      .cn_stop("Nested lists of networks are not supported; pass networks directly.",
               "bad_input")
    }
    inner_names <- names(obj) %||% rep("", length(obj))
    inner_names[!nzchar(inner_names)] <- paste0("network_", which(!nzchar(inner_names)))
    return(unlist(Map(.cn_expand, obj, inner_names, seq_along(obj),
                      MoreArgs = list(depth = depth + 1L)),
                  recursive = FALSE))
  }
  nm <- if (nzchar(arg_name)) arg_name else NULL
  net <- .cn_as_netobject(obj, nm)
  nm <- nm %||% .cn_default_name(net, position)
  list(list(net = net, name = nm))
}

.cn_default_name <- function(net, position) {
  m <- net$method
  if (is.character(m) && length(m) == 1L && nzchar(m) &&
      !m %in% c("matrix", "difference")) {
    return(m)
  }
  paste0("network_", position)
}

# Coerce one input to a netobject.
.cn_as_netobject <- function(obj, name = NULL) {
  if (inherits(obj, "netobject")) return(obj)
  if (inherits(obj, "psychnet") || inherits(obj, "cograph_network")) {
    net <- as_netobject(obj)
    # A bare cograph_network without a `directed` field declares no
    # direction; the conversion fills in TRUE, so its symmetry decides, as
    # for a matrix (compare_model() and subtract_networks() do the same).
    if (inherits(obj, "cograph_network") && is.null(obj$directed)) {
      net$directed <- !isSymmetric(unname(.weights_of(net$weights)))
    }
    return(net)
  }
  # the shared converter (R/tna_input.R), limited to the model types this
  # function has rebuilt since it first took tna models
  if (inherits(obj, "tna")) {
    return(.tna_to_netobject(obj, types = .tna_types_basic))
  }
  if (is.matrix(obj) && is.numeric(obj)) {
    if (nrow(obj) != ncol(obj)) {
      .cn_stop(sprintf("Network %s: matrix must be square (got %d x %d).",
                       name %||% "", nrow(obj), ncol(obj)), "bad_input")
    }
    if (anyNA(obj)) {
      .cn_stop(sprintf("Weights contain NA in network %s.", name %||% "(matrix)"),
               "na_weights")
    }
    W <- .weights_of(obj)
    return(.wrap_netobject(W, method = "matrix",
                           directed = !isSymmetric(unname(W))))
  }
  .cn_stop(paste0("Unsupported input", if (!is.null(name)) paste0(" `", name, "`"),
                  " of class <", paste(class(obj), collapse = "/"),
                  ">. Accepted: netobject, netobject_group, cograph_network, ",
                  "psychnet, mcml, tna, group_tna, square numeric matrix."),
           "bad_input")
}

.cn_validate_matrices <- function(mats, names) {
  dims <- vapply(mats, nrow, integer(1))
  if (length(unique(dims)) != 1L) {
    .cn_stop(paste0("All networks must have the same number of nodes; got ",
                    paste(sprintf("%s = %d", names, dims), collapse = ", "), "."),
             "dim_mismatch")
  }
  ref_nodes <- rownames(mats[[1L]])
  same <- vapply(mats, function(W) identical(rownames(W), ref_nodes) &&
                   identical(colnames(W), ref_nodes), logical(1))
  if (!all(same)) {
    .cn_stop(paste0("Node labels must be identical (same set and order) in ",
                    "every network; differs for: ",
                    paste(names[!same], collapse = ", "), "."),
             "node_mismatch")
  }
  has_na <- vapply(mats, anyNA, logical(1))
  if (any(has_na)) {
    .cn_stop(paste0("Weights contain NA in: ",
                    paste(names[has_na], collapse = ", "), "."),
             "na_weights")
  }
  invisible(TRUE)
}

.cn_check_scaling_domain <- function(mats, scaling) {
  if (scaling == "log" && any(vapply(mats, function(W) any(W <= 0), logical(1)))) {
    .cn_stop("scaling = \"log\" needs strictly positive weights.", "scaling_domain")
  }
  if (scaling == "log1p" && any(vapply(mats, function(W) any(W < -1), logical(1)))) {
    .cn_stop("scaling = \"log1p\" needs weights >= -1.", "scaling_domain")
  }
  invisible(TRUE)
}

.cn_pairs <- function(names, reference) {
  if (is.null(reference)) {
    idx <- utils::combn(length(names), 2L)
    a <- names[idx[1L, ]]
    b <- names[idx[2L, ]]
  } else {
    .cn_assert("`reference` must be a single name or index" = length(reference) == 1L)
    ref <- if (is.character(reference)) match(reference, names) else
      as.integer(reference)
    if (is.na(ref) || ref < 1L || ref > length(names)) {
      .cn_stop(paste0("`reference` \"", reference, "\" is not one of: ",
                      paste(names, collapse = ", "), "."),
               "reference_unknown")
    }
    a <- rep(names[ref], length(names) - 1L)
    b <- names[-ref]
  }
  data.frame(pair = paste(a, "vs", b), network_a = a, network_b = b,
             stringsAsFactors = FALSE)
}


# ---- Tables ------------------------------------------------------------------

.cn_tol <- sqrt(.Machine$double.eps)

# Replace |v| < 1e-10 by exactly 0: such values are floating-point residue
# (e.g. a centralization of 1e-16) and would force a whole printed column
# into scientific notation. Real values are untouched.
.cn_zap <- function(v) {
  v[!is.na(v) & abs(v) < 1e-10] <- 0
  v
}

# Colour channel: which side is higher.
.cn_higher <- function(diff, name_a, name_b) {
  lev <- c(name_a, name_b, "equal")
  out <- ifelse(diff > .cn_tol, name_a, ifelse(diff < -.cn_tol, name_b, "equal"))
  factor(out, levels = lev)
}

.cn_edge_table <- function(A, B, pr, both_undirected = FALSE) {
  nodes <- rownames(A)
  n <- length(nodes)
  from_i <- rep(seq_len(n), each = n)
  to_i <- rep(seq_len(n), times = n)
  keep <- if (both_undirected) from_i <= to_i else rep(TRUE, n * n)
  a <- as.vector(t(A))[keep]
  b <- as.vector(t(B))[keep]
  d <- a - b
  both_zero <- abs(a) <= .cn_tol & abs(b) <= .cn_tol
  a_zero <- abs(a) <= .cn_tol
  b_zero <- abs(b) <= .cn_tol
  status <- ifelse(!a_zero & !b_zero, "both",
            ifelse(!a_zero & b_zero, "only_a",
            ifelse(a_zero & !b_zero, "only_b", "neither")))
  rank_a <- rank(a, ties.method = "average")
  rank_b <- rank(b, ties.method = "average")
  data.frame(
    pair = pr$pair, network_a = pr$network_a, network_b = pr$network_b,
    from = nodes[from_i[keep]], to = nodes[to_i[keep]],
    weight_a = a, weight_b = b,
    diff = d, abs_diff = abs(d),
    rel_diff = ifelse(both_zero, NA_real_, abs(d) / (abs(a) + abs(b))),
    ratio = ifelse(b_zero, NA_real_, a / b),
    log_ratio = ifelse(a < 0 | b < 0, NA_real_, log1p(a) - log1p(b)),
    rank_a = rank_a, rank_b = rank_b, rank_diff = rank_a - rank_b,
    percentile_diff = stats::ecdf(a)(a) - stats::ecdf(b)(b),
    status = factor(status, levels = c("both", "only_a", "only_b", "neither")),
    higher = .cn_higher(d, pr$network_a, pr$network_b),
    stringsAsFactors = FALSE
  )
}

.cn_global_labels <- function() {
  data.frame(
    category = c(rep("Weight Deviations", 6L), rep("Correlations", 4L),
                 rep("Dissimilarities", 5L), rep("Similarities", 5L),
                 rep("Pattern Similarities", 2L)),
    metric = c("Mean Abs. Diff.", "Median Abs. Diff.", "RMS Diff.",
               "Max Abs. Diff.", "Rel. Mean Abs. Diff.", "CV Ratio",
               "Pearson", "Spearman", "Kendall", "Distance",
               "Euclidean", "Manhattan", "Canberra", "Bray-Curtis", "Frobenius",
               "Cosine", "Jaccard", "Dice", "Overlap", "RV",
               "Rank Agreement", "Sign Agreement"),
    key = c("mean_abs_diff", "median_abs_diff", "rms_diff", "max_abs_diff",
            "rel_mean_abs", "cv_ratio",
            "pearson", "spearman", "kendall", "distance_cor",
            "euclidean", "manhattan", "canberra", "bray_curtis", "frobenius",
            "cosine", "jaccard", "dice", "overlap", "rv",
            "rank_agreement", "sign_agreement"),
    stringsAsFactors = FALSE
  )
}

.cn_global_table <- function(A, B, pr) {
  lab <- .cn_global_labels()
  sim <- .network_similarity(A, B)
  data.frame(
    pair = pr$pair, network_a = pr$network_a, network_b = pr$network_b,
    category = lab$category, metric = lab$metric, key = lab$key,
    value = .cn_zap(unname(sim[lab$key])),
    stringsAsFactors = FALSE
  )
}

.cn_node_table <- function(CA, CB, pr, measures) {
  nodes <- rownames(CA)
  do.call(rbind, lapply(measures, function(m) {
    a <- unname(CA[, m])
    b <- unname(CB[, m])
    d <- a - b
    data.frame(
      pair = pr$pair, network_a = pr$network_a, network_b = pr$network_b,
      node = nodes, measure = m,
      value_a = a, value_b = b, diff = d, abs_diff = abs(d),
      rank_a = rank(a, ties.method = "average"),
      rank_b = rank(b, ties.method = "average"),
      higher = .cn_higher(d, pr$network_a, pr$network_b),
      stringsAsFactors = FALSE
    )
  }))
}


# ---- Inference -------------------------------------------------------------

.cn_supports <- function(net, backend) {
  method <- .resolve_method_alias(net$method %||% "")
  has_data <- is.data.frame(net$data) && ncol(net$data) > 0L
  # What permutation() reads: a transition network's sequences as a data
  # frame, an association network's observations as a data frame or a
  # matrix (cor, pcor, glasso and ising keep a numeric matrix).
  count_method <- .resampling_method(method, net$params)
  permutable <- if (count_method %in% c("relative", "frequency",
                                        "co_occurrence")) {
    has_data
  } else {
    (is.data.frame(net$data) || is.matrix(net$data)) && NCOL(net$data) > 0L
  }
  switch(backend,
    permutation = permutable,
    bayes = has_data && method %in% c("relative", "frequency") &&
      !is.null(net$frequency_matrix),
    bootstrap = TRUE
  )
}

.cn_check_test_support <- function(nets, pairs, test) {
  problems <- unlist(lapply(test, function(bk) {
    ok <- vapply(nets, .cn_supports, logical(1), backend = bk)
    if (all(ok)) return(character(0))
    sprintf("%s: %s", bk, paste(names(nets)[!ok], collapse = ", "))
  }))
  methods <- vapply(nets, function(z) .resolve_method_alias(z$method %||% ""),
                    character(1))
  if (any(test %in% c("permutation", "bayes")) && length(unique(methods)) > 1L) {
    problems <- c(problems, paste0("permutation/bayes need one estimation method; got ",
                                   paste(unique(methods), collapse = ", ")))
  }
  if (length(problems) > 0L) {
    .cn_stop(paste0("Requested inference is not supported by every network ",
                    "(need build_network() output with data; Bayesian needs ",
                    "relative/frequency counts):\n  ",
                    paste(problems, collapse = "\n  ")),
             "test_unsupported")
  }
  invisible(TRUE)
}

# rbind two data.frames, filling columns missing on either side with NA.
.cn_rbind_fill <- function(a, b) {
  cols <- union(names(a), names(b))
  fill <- function(d) {
    missing <- setdiff(cols, names(d))
    d[missing] <- NA
    d[cols]
  }
  out <- rbind(fill(a), fill(b))
  rownames(out) <- NULL
  out
}

# Row-major cell vector of a nodes x nodes matrix, aligned with .cn_edge_table
.cn_cells <- function(M, nodes, keep) as.vector(t(M[nodes, nodes]))[keep]

.cn_add_inference <- function(result, nets, pair_rows, seeds, test, iter,
                              alpha, adjust, paired, rope, measures,
                              actor = NULL) {
  edges <- result$edges
  nodes_tab <- result$nodes
  global <- result$global
  node_labels <- rownames(result$matrices[[1L]])
  edge_keep <- function(pr) {
    both_undirected <- !result$directed[[pr$network_a]] &&
      !result$directed[[pr$network_b]]
    n <- length(node_labels)
    if (both_undirected) rep(seq_len(n), each = n) <= rep(seq_len(n), times = n)
    else rep(TRUE, n * n)
  }

  if ("permutation" %in% test) {
    runs <- Map(function(pr, sd) {
      permutation(nets[[pr$network_a]], nets[[pr$network_b]], iter = iter,
                  alpha = alpha, paired = paired, adjust = adjust,
                  measures = if (length(measures) > 0L) measures else NULL,
                  seed = sd, actor = actor)
    }, pair_rows, seeds)
    edge_add <- do.call(rbind, Map(function(pr, r) {
      keep <- edge_keep(pr)
      data.frame(perm_effect = .cn_cells(r$effect_size, node_labels, keep),
                 perm_p = .cn_cells(r$p_values, node_labels, keep))
    }, pair_rows, runs))
    result$permutations <- stats::setNames(
      runs, vapply(pair_rows, function(pr) pr$pair, character(1L)))
    edges$perm_effect <- edge_add$perm_effect
    edges$perm_p <- edge_add$perm_p
    edges$perm_sig <- edges$perm_p < alpha
    if (!is.null(nodes_tab)) {
      node_add <- do.call(rbind, Map(function(pr, r) {
        st <- r$centralities$stats
        key <- paste(st$state, st$centrality)
        want <- paste(nodes_tab$node[nodes_tab$pair == pr$pair],
                      nodes_tab$measure[nodes_tab$pair == pr$pair])
        idx <- match(want, key)
        data.frame(perm_effect = st$effect_size[idx], perm_p = st$p_value[idx])
      }, pair_rows, runs))
      nodes_tab$perm_effect <- node_add$perm_effect
      nodes_tab$perm_p <- node_add$perm_p
      nodes_tab$perm_sig <- nodes_tab$perm_p < alpha
    }
    global_add <- do.call(rbind, Map(function(pr, r) {
      g <- r$global
      data.frame(pair = pr$pair, network_a = pr$network_a,
                 network_b = pr$network_b,
                 category = "Global Test (permutation)",
                 metric = c("M (total absolute difference)", "S (max edge)"),
                 key = c("perm_M", "perm_S"),
                 value = g$observed, perm_p = g$p_value,
                 stringsAsFactors = FALSE)
    }, pair_rows, runs))
    global$perm_p <- NA_real_
    global <- .cn_rbind_fill(global, global_add)
    if (!is.null(actor)) {
      # nesting diagnostics of each pair's actor-level permutation
      nesting <- do.call(rbind, Map(function(pr, r) {
        cl <- r$clustering
        data.frame(pair = pr$pair, network_a = pr$network_a,
                   network_b = pr$network_b, category = "Nesting",
                   metric = c("ICC", "Design effect (edges)",
                              "Design effect (M)"),
                   key = c("icc", "deff_edges", "deff_global"),
                   value = c(cl$icc, cl$deff_edges, cl$deff_global),
                   stringsAsFactors = FALSE)
      }, pair_rows, runs))
      global <- .cn_rbind_fill(global, nesting)
    }
    global$perm_sig <- ifelse(is.na(global$perm_p), NA, global$perm_p < alpha)
  }

  if ("bayes" %in% test) {
    runs <- Map(function(pr, sd) {
      bayes_compare(nets[[pr$network_a]], nets[[pr$network_b]], prior = 0.5,
                    draws = iter, ci = 1 - alpha, seed = sd)
    }, pair_rows, seeds)
    edge_add <- do.call(rbind, Map(function(pr, r) {
      keep <- edge_keep(pr)
      bdiff <- .cn_cells(r$diff, node_labels, keep)
      es <- .cn_cells(r$effect_size, node_labels, keep)
      post_sd <- ifelse(abs(es) > .cn_tol, bdiff / es, NA_real_)
      out <- data.frame(
        bayes_diff = bdiff,
        bayes_ci_lower = .cn_cells(r$ci_lower, node_labels, keep),
        bayes_ci_upper = .cn_cells(r$ci_upper, node_labels, keep),
        bayes_pd = .cn_cells(r$p_difference, node_labels, keep),
        bayes_p = .cn_cells(r$p_bayes, node_labels, keep),
        bayes_sig = .cn_cells(r$sig, node_labels, keep)
      )
      if (!is.null(rope)) {
        out$bayes_p_rope <- stats::pnorm(rope, bdiff, post_sd) -
          stats::pnorm(-rope, bdiff, post_sd)
        inside <- out$bayes_ci_lower >= -rope & out$bayes_ci_upper <= rope
        outside <- out$bayes_ci_lower > rope | out$bayes_ci_upper < -rope
        out$bayes_decision <- factor(
          ifelse(outside, "different", ifelse(inside, "equivalent", "undecided")),
          levels = c("different", "equivalent", "undecided"))
      }
      out
    }, pair_rows, runs))
    edges <- cbind(edges, edge_add)
  }

  if ("bootstrap" %in% test) {
    runs <- Map(function(pr, sd) {
      vertex_compare(nets[[pr$network_a]], nets[[pr$network_b]], iter = iter,
                     ci_level = alpha, seed = sd,
                     labels = c(pr$network_a, pr$network_b))
    }, pair_rows, seeds)
    global_add <- do.call(rbind, Map(function(pr, r) {
      s <- r$summary
      data.frame(pair = pr$pair, network_a = pr$network_a,
                 network_b = pr$network_b,
                 category = "Structure (bootstrap)",
                 metric = s$statistic, key = paste0("boot_", s$statistic),
                 value = s$diff,
                 boot_observed_a = s[[2L]], boot_observed_b = s[[3L]],
                 boot_se = s$se_diff, boot_ci_lower = s$ci_lower,
                 boot_ci_upper = s$ci_upper, boot_z = s$z, boot_p = s$p_value,
                 stringsAsFactors = FALSE)
    }, pair_rows, runs))
    global <- .cn_rbind_fill(global, global_add)
    global$boot_sig <- ifelse(is.na(global$boot_p), NA, global$boot_p < alpha)
  }

  # Unified evidence channel for plots
  if ("permutation" %in% test) {
    edges$sig <- edges$perm_sig
    edges$evidence <- "permutation"
    if (!is.null(nodes_tab)) {
      nodes_tab$sig <- nodes_tab$perm_sig
      nodes_tab$evidence <- "permutation"
    }
  } else if ("bayes" %in% test) {
    edges$sig <- edges$bayes_sig
    edges$evidence <- "bayes"
  }

  result$edges <- edges
  result$nodes <- nodes_tab
  result$global <- global
  result
}


# ---- print, summary, table verbs -------------------------------------------

.cn_header <- function(x) {
  test_txt <- if (identical(x$test, "none")) "descriptive" else
    sprintf("%s, iter = %d, alpha = %s, adjust = %s%s",
            paste(x$test, collapse = " + "), x$iter, format(x$alpha), x$adjust,
            if (is.null(x$actor)) "" else
              sprintf(", actor = %s", paste(x$actor, collapse = " > ")))
  net_lines <- vapply(names(x$networks), function(nm) {
    sprintf("%s (%d nodes, %s)", nm, nrow(x$matrices[[nm]]),
            if (x$directed[[nm]]) "directed" else "undirected")
  }, character(1))
  paste0(
    sprintf("Network comparison (%s): %d networks, %d pairs, scaling = %s\n",
            test_txt, x$n_networks, x$n_pairs, x$scaling),
    if (!is.null(x$reference)) sprintf("  reference: %s\n", x$reference) else "",
    "  networks: ", paste(net_lines, collapse = ", ")
  )
}

#' @rdname compare_networks
#' @export
print.net_network_comparison <- function(x, digits = 2L, ...) {
  digits <- .cn_check_digits(digits)
  cat(.cn_header(x), "\n\n", sep = "")
  s <- .cn_summary(x)
  show <- data.frame(
    pair = s$pair,
    pearson = .cn_fmt(s$pearson, digits),
    `mean|diff|` = .cn_fmt(s$mean_abs_diff, digits),
    `max|diff|` = .cn_fmt(s$max_abs_diff, digits),
    `largest change` = sprintf("%s (%s higher)", s$top_edge, s$top_edge_higher),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  if ("n_sig_edges" %in% names(s)) show$`sig edges` <- s$n_sig_edges
  print(show, row.names = FALSE, right = FALSE)
  cat("\nTables: summary(x), edge_differences(x), node_differences(x), ",
      "global_differences(x), network_metrics(x). Plot: plot(x, type = ...)\n",
      sep = "")
  invisible(x)
}

# One row per pair (backs summary() and print()).
.cn_summary <- function(object) {
  e <- object$edges
  g <- object$global
  per_pair <- lapply(split(e, factor(e$pair, levels = object$pairs$pair)),
                     function(d) {
    top <- order(-d$abs_diff, d$from, d$to)[1L]
    data.frame(
      n_cells = nrow(d),
      n_differing = sum(d$abs_diff > .cn_tol),
      share_higher_a = mean(d$higher == d$network_a[1L]),
      share_higher_b = mean(d$higher == d$network_b[1L]),
      mean_abs_diff = mean(d$abs_diff),
      max_abs_diff = max(d$abs_diff),
      top_edge = paste(d$from[top], "->", d$to[top]),
      top_edge_higher = as.character(d$higher[top]),
      stringsAsFactors = FALSE
    )
  })
  out <- cbind(object$pairs, do.call(rbind, per_pair))
  pick <- function(key) {
    v <- g$value[g$key == key]
    v[match(object$pairs$pair, g$pair[g$key == key])]
  }
  out$pearson <- pick("pearson")
  out$spearman <- pick("spearman")
  out$cosine <- pick("cosine")
  out$jaccard <- pick("jaccard")
  out <- out[c("pair", "network_a", "network_b", "n_cells", "n_differing",
               "share_higher_a", "share_higher_b", "mean_abs_diff",
               "max_abs_diff", "pearson", "spearman", "cosine", "jaccard",
               "top_edge", "top_edge_higher")]
  if ("sig" %in% names(e)) {
    out$n_sig_edges <- vapply(split(e$sig, factor(e$pair, levels = object$pairs$pair)),
                              function(v) sum(v, na.rm = TRUE), integer(1))
    if (!is.null(object$nodes) && "sig" %in% names(object$nodes)) {
      nd <- object$nodes
      out$n_sig_nodes <- vapply(split(nd$sig, factor(nd$pair, levels = object$pairs$pair)),
                                function(v) sum(v, na.rm = TRUE), integer(1))
    }
  }
  if ("perm_p" %in% names(g)) {
    out$m_stat <- pick("perm_M")
    out$m_p <- g$perm_p[g$key == "perm_M"][match(object$pairs$pair, g$pair[g$key == "perm_M"])]
    out$s_stat <- pick("perm_S")
    out$s_p <- g$perm_p[g$key == "perm_S"][match(object$pairs$pair, g$pair[g$key == "perm_S"])]
  }
  rownames(out) <- NULL
  out
}

#' Tabulate network comparison results
#'
#' @description
#' [edge_differences()] and its sibling functions extract tables from a network
#' comparison object created by [compare_networks()]. Each function returns a
#' data frame for a different unit of analysis, such as the pair, the cell, or
#' the node. Numeric columns are rounded to `digits` decimals, while p-values
#' and probabilities of direction are left unrounded. All functions except
#' [network_metrics()] filter pairs using the same `pair` rule as the plotting
#' method.
#'
#' @param pair Selects which network comparisons to keep. The default is
#'   `NULL`, which keeps all pairs. You can supply printed pair labels such as
#'   `"A vs B"`, two network names in either order such as `c("A", "B")`, one
#'   network name such as `"A"` to keep every pair involving that network, or
#'   indices into the pair table such as `1` or `c(1, 3)`. The selection must
#'   match at least one comparison.
#' @param digits Sets how many decimal places numeric columns keep during table
#'   creation. The default is `2`. When passed to the print method, it sets how
#'   many decimals are displayed, defaulting to the value stored on the table.
#' @param ... Ignored by the extraction and print methods. For subsetting with
#'   `[`, supplies row and column indices.
#' @param x,object A network comparison object from [compare_networks()] when
#'   extracting tables. For printing and subsetting with `[`, a table returned by
#'   one of these functions; subsetting preserves the table's decimal setting.
#' @param measure Selects which centrality measures to keep in
#'   [node_differences()]. The default is `NULL`, which keeps all measures
#'   present in the comparison. A measure that the comparison does not hold is
#'   refused.
#' @return
#' Each function returns a data frame table. Printing a table displays whole
#' numbers without decimals, values that round to zero as `0`, other numeric
#' values with `digits` decimals, and p-values or probability-of-direction
#' columns with three decimals or `<0.001`, then returns the table invisibly.
#'
#' * `summary()`: One row per pair with `pair`, `network_a`, `network_b`,
#'   `n_cells` (all compared cells, including the diagonal and cells that are
#'   `0` in both networks), `n_differing` (cells whose absolute difference
#'   exceeds `sqrt(.Machine$double.eps)`), `share_higher_a`, `share_higher_b`
#'   (the shares of the `n_cells` cells in which `a`, or `b`, is higher by more
#'   than that tolerance), `mean_abs_diff`, `max_abs_diff`, `pearson`,
#'   `spearman`, `cosine`, `jaccard`, `top_edge` (the cell with the largest
#'   absolute difference), and `top_edge_higher`. The permutation and the
#'   Bayesian test add `n_sig_edges`. The permutation test also adds `m_stat`,
#'   `m_p`, `s_stat`, `s_p`, and, when there is a node table, `n_sig_nodes`.
#' * [edge_differences()]: One row per pair and cell with `pair`, `network_a`,
#'   `network_b`, `from`, `to`, `weight_a`, `weight_b`, `diff`, `abs_diff`,
#'   `rel_diff`, `ratio`, `log_ratio`, `rank_a`, `rank_b`, `rank_diff`,
#'   `percentile_diff`, `status`, `higher`, and the inference columns when
#'   `test` was used.
#' * [node_differences()]: One row per pair, node, and measure with `pair`,
#'   `network_a`, `network_b`, `node`, `measure`, `value_a`, `value_b`, `diff`,
#'   `abs_diff`, `rank_a`, `rank_b`, `higher`, and the inference columns. This
#'   table exists only when [compare_networks()] was called with `measures`.
#' * [global_differences()]: One row per pair and metric with `pair`,
#'   `network_a`, `network_b`, `category`, `metric`, `key`, `value`, and
#'   inference rows and columns.
#' * [network_metrics()]: One row per network and structural metric with
#'   `network`, `metric`, and `value`.
#' @seealso
#' [compare_networks()] describes every column in its Details and Value.
#' @examples
#' achievers <- build_network(group_regulation_long, method = "relative",
#'                            actor = "Actor", action = "Action",
#'                            time = "Time", group = "Achiever")
#' cmp <- compare_networks(achievers)
#' summary(cmp)
#' edge_differences(cmp)
#' edge_differences(cmp, digits = 4)
#' node_differences(cmp, measure = "InStrength")
#' global_differences(cmp)
#' network_metrics(cmp)
#' @name comparison_tables
NULL

#' @rdname comparison_tables
#' @export
summary.net_network_comparison <- function(object, pair = NULL, digits = 2L,
                                           ...) {
  .cn_check_object(object)
  .cn_tidy(.cn_pair_filter(.cn_summary(object), object, pair), digits)
}

#' @rdname comparison_tables
#' @export
edge_differences <- function(x, pair = NULL, digits = 2L) {
  .cn_check_object(x)
  .cn_tidy(.cn_pair_filter(x$edges, x, pair), digits)
}

#' @rdname comparison_tables
#' @export
node_differences <- function(x, pair = NULL, measure = NULL, digits = 2L) {
  .cn_check_object(x)
  if (is.null(x$nodes)) {
    .cn_stop("No node table: `compare_networks()` was called with no `measures`.",
             "no_nodes")
  }
  tab <- .cn_pair_filter(x$nodes, x, pair)
  if (!is.null(measure)) {
    unknown <- setdiff(measure, x$measures)
    if (length(unknown) > 0L) {
      .cn_stop(paste0("Unknown measure(s): ", paste(unknown, collapse = ", "),
                      ". Available: ", paste(x$measures, collapse = ", "), "."),
               "unknown_measure")
    }
    tab <- tab[tab$measure %in% measure, , drop = FALSE]
  }
  .cn_tidy(tab, digits)
}

#' @rdname comparison_tables
#' @export
global_differences <- function(x, pair = NULL, digits = 2L) {
  .cn_check_object(x)
  .cn_tidy(.cn_pair_filter(x$global, x, pair), digits)
}

#' @rdname comparison_tables
#' @export
network_metrics <- function(x, digits = 2L) {
  .cn_check_object(x)
  .cn_tidy(x$network_metrics, digits)
}

.cn_check_object <- function(x) {
  .cn_assert("`x` must be a net_network_comparison (from compare_networks())" =
              inherits(x, "net_network_comparison"))
  invisible(TRUE)
}

.cn_check_digits <- function(digits) {
  .cn_assert("`digits` must be a single non-negative integer" =
              is.numeric(digits) && length(digits) == 1L && !is.na(digits) &&
              digits >= 0)
  as.integer(digits)
}

# Round numeric columns to `digits` (p-value columns untouched), drop row
# names, and tag the frame so print() shows exact zeros as "0" rather than
# "0.00". The object is still a plain data.frame for every other purpose.
.cn_tidy <- function(tab, digits = 2L) {
  digits <- .cn_check_digits(digits)
  is_p <- grepl("(^|_)p($|_)|_pd$", names(tab))
  num <- vapply(tab, is.numeric, logical(1)) & !is_p
  tab[num] <- lapply(tab[num], round, digits = digits)
  rownames(tab) <- NULL
  attr(tab, "digits") <- digits
  class(tab) <- c("net_table", "data.frame")
  tab
}

#' @rdname comparison_tables
#' @export
print.net_table <- function(x, digits = attr(x, "digits") %||% 2L, ...) {
  digits <- .cn_check_digits(digits)
  shown <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  is_p <- grepl("(^|_)p($|_)|_pd$", names(shown))
  num <- vapply(shown, is.numeric, logical(1))
  fmt_value <- function(v) {
    whole <- !is.na(v) & abs(v - round(v)) < .cn_tol
    out <- .cn_fmt(v, digits)
    out[whole] <- format(round(v[whole]), scientific = FALSE, trim = TRUE)
    out
  }
  shown[num & !is_p] <- lapply(shown[num & !is_p], fmt_value)
  shown[num & is_p] <- lapply(shown[num & is_p], function(v)
    ifelse(is.na(v), NA_character_,
           ifelse(v < 0.001, "<0.001", formatC(v, digits = 3L, format = "f"))))
  shown[] <- lapply(shown, function(v) { v <- as.character(v); v[is.na(v)] <- "NA"; v })
  print.data.frame(shown, row.names = FALSE, right = TRUE)
  invisible(x)
}

#' @rdname comparison_tables
#' @export
`[.net_table` <- function(x, ...) {
  # `[.data.frame` keeps the class but drops other attributes, so subset()
  # would print the rows at 2 decimals whatever `digits` the table was made
  # with; carry the setting over to any data-frame result
  out <- NextMethod()
  if (is.data.frame(out)) attr(out, "digits") <- attr(x, "digits")
  out
}

# Format numbers for print/plot labels: anything that rounds to zero at
# `digits` prints as "0" (never "-0.00"), others with `digits` decimals;
# `signed = TRUE` adds a leading sign. Rounding happens before the zero test
# so a value of -0.0004 is reported as 0 rather than as a signed zero.
.cn_fmt <- function(v, digits = 2L, signed = FALSE) {
  fmt <- paste0("%", if (signed) "+" else "", ".", digits, "f")
  r <- round(v, digits)
  ifelse(is.na(v), NA_character_,
         ifelse(abs(r) < .cn_tol, "0", sprintf(fmt, r)))
}

.cn_pair_filter <- function(tab, x, pair) {
  if (is.null(pair)) return(tab)
  .cn_pair_subset(tab, x, pair)
}

# Resolve `pair` to pair names. Accepts, in this order:
#   * NULL                      -> every pair
#   * the composed names        -> "A vs B", or several of them
#   * two network names         -> c("A", "C"), in either order
#   * one network name          -> every pair that network takes part in
#   * indices into x$pairs      -> 1, or c(1, 3)
# Composed names win, so a network named like a pair can never be ambiguous.
.cn_match_pairs <- function(x, pair) {
  if (is.null(pair)) return(x$pairs$pair)
  known <- x$pairs$pair
  nets <- names(x$networks)
  if (is.numeric(pair)) {
    idx <- as.integer(pair)
    if (anyNA(idx) || any(idx < 1L) || any(idx > length(known))) {
      .cn_stop(paste0("`pair` index out of range; there are ", length(known),
                      " pairs: ", paste(known, collapse = ", "), "."),
               "unknown_pair")
    }
    return(known[idx])
  }
  if (!is.character(pair)) {
    .cn_stop("`pair` must be pair name(s), network name(s), or index/indices.",
             "unknown_pair")
  }
  if (all(pair %in% known)) return(unique(pair))
  if (all(pair %in% nets)) {
    hit <- (x$pairs$network_a %in% pair & x$pairs$network_b %in% pair) |
      (length(pair) == 1L &
         (x$pairs$network_a %in% pair | x$pairs$network_b %in% pair))
    if (any(hit)) return(known[hit])
    .cn_stop(paste0("No comparison of ", paste(pair, collapse = " and "),
                    ". Available: ", paste(known, collapse = ", "), "."),
             "unknown_pair")
  }
  unknown <- setdiff(pair, c(known, nets))
  .cn_stop(paste0("Unknown pair(s): ", paste(unknown, collapse = ", "),
                  ". Available pairs: ", paste(known, collapse = ", "),
                  "; networks: ", paste(nets, collapse = ", "), "."),
           "unknown_pair")
}

# Filter a table to one or more pairs, however `pair` was written.
.cn_pair_subset <- function(tab, x, pair) {
  tab[tab$pair %in% .cn_match_pairs(x, pair), , drop = FALSE]
}
