# ---- Bootstrap Network Estimation ----

#' Bootstrap a network estimate
#'
#' @description
#' `bootstrap_network()` resamples the cases used to estimate a network,
#' re-estimates the network on each resample with the same method and settings,
#' and reports each edge's bootstrap mean, standard deviation, confidence
#' interval, and p-value, together with a pruned network of passing edges. It
#' accepts any network from [build_network()], built-in or registered
#' estimators, grouped networks (an `mcml` included), and mixed window networks
#' from [wtna()]. Resampling draws sequences for transition networks (or actors
#' and sessions for one-hot data), rows for other networks, and whole actors
#' when `actor` is set.
#'
#' Two tests produce the p-value. Under `inference = "stability"`, the test
#' counts replicates outside a consistency range around the original weight
#' (default `0.75` to `1.25`), so a significant edge is one that resamples
#' reproduce within that band. Under `inference = "threshold"`, the test counts
#' replicates whose absolute weight falls below `edge_threshold`, so a
#' significant edge stays above it. In both tests, the p-value is
#' `(count + 1) / (replicates + 1)`, so it can never be `0` and cannot fall
#' below `1 / (iter + 1)`. Edges with a p-value below `ci_level` stay in the
#' pruned network. The stability test asks whether a weight is reproduced
#' within a range, not whether it differs from zero. Because the stability band
#' scales with the original weight, a weak edge must match within a narrow
#' range, so read the confidence interval beside the p-value. Bootstrap
#' measures variation within one sample; use [permutation()] to compare groups.
#'
#' @details
#' ## How to read a bootstrap result
#'
#' Start with the pruned network and the per-edge table together. The p-value
#' shows whether replicates stayed inside the consistency band or above the
#' threshold, and the confidence interval shows the plausible range of the
#' weight.
#'
#' ## Nested data and actor resampling
#'
#' The two tests and the inclusive boundary rule follow `tna::bootstrap()`.
#' When sequences are nested inside actors (such as sessions in students or
#' students in teams), setting `actor` resamples whole actors with replacement
#' so all of an actor's sequences stay together (Davison & Hinkley, 1997,
#' section 3.8; Field & Welsh, 2007). A replicate can contain an actor twice or
#' not at all. The number of sequences per replicate then varies across
#' replicates.
#'
#' With nested actor columns (`actor = c("Group", "Student")`), every column is
#' checked, but only the outermost level is resampled. Resampling inside
#' already drawn clusters would double-count within-cluster variation and
#' inflate uncertainty. Reporting therefore reflects the outermost level.
#'
#' With `actor`, the output also summarizes nesting:
#'
#' * Intraclass correlation (ICC) measures the share of total variance lying
#'   between actors (Shrout & Fleiss, 1979), near `0` when nesting is weak. It
#'   is computed as in [permutation()].
#' * Design effect is the ratio of nested-resample variance to independent
#'   sequence-resample variance (Kish, 1965), both drawn in the same run,
#'   reported as the median across edges.
#'
#' Choose `actor` when you want results to generalize beyond the observed
#' actors rather than only describe their sequences. Even a small ICC can widen
#' intervals when clusters are large, following Kish's approximation
#' `1 + (m - 1) * ICC` for clusters of `m` equally informative units. In one
#' dataset of student sessions, within-student transition correlation was about
#' `0.01` with roughly `59` transitions per student (size-weighted mean;
#' Rao-Scott design effect of the transition table about `1.5`, see
#' [mosaic_test()]), and the printed sequence-level values were ICC `0.05` and
#' design effect `1.24`; actor resampling widened intervals by about a quarter
#' and left `18` significant edges instead of `22`.
#'
#' ## Latency networks
#'
#' Latency networks resample sequences and recompute edge weights from the
#' drawn sequences' replies. A percentile cap resolved from replies is
#' re-resolved in each replicate, whereas a cap in seconds or pooled across
#' groups stays fixed. A replicate whose resolved cap is `0` seconds stops
#' resampling; supply the cap in seconds instead. Per-unit caps
#' (`latency_scope` other than `"global"`) and `actor` are not supported for
#' latency resampling; to resample within groups, build the network with
#' `group` and bootstrap the group.
#'
#' With the default `aggregate = "mean"`, stability testing uses the speed
#' score `(weight - floor) / (1 - floor)`, which runs from `0` (replies at or
#' past the cap) to `1` (instant replies), because raw mean bands pass almost
#' every edge. Edges with replies from fewer than `5` sequences receive a
#' p-value of `1`. Summaries add `n_replies`, `n_sequences`, and `cv`
#' (coefficient of variation of resampled speed scores). Latency bootstrapping
#' is experimental, and every call says so in a message (once for a group of
#' networks). In simulation against known speeds with a percentile cap, the 95%
#' intervals covered `0.91-0.95` of the true weights from `30` sequences
#' onward, and an edge called stable was within `25%` of its true score in
#' `97-100%` of datasets from `300` sequences onward.
#'
#' ## Estimation paths and edge lists
#'
#' Transition networks (`"relative"`, `"frequency"`, `"co_occurrence"`, and
#' `wtna`) use a fast path that computes per-sequence counts once, sums drawn
#' sequences per replicate, and reapplies normalization, scaling, and
#' thresholding. Under `params = list(concat = k)`, merged blocks of up to `k`
#' rows are resampled with internal joins preserved, and with `actor` each
#' merged block must belong to one actor. Other estimators (association
#' methods, `"attention"`, `"ngram"`, `"gap"`, `"reverse"`, and registered
#' estimators) re-estimate from scratch on resampled rows. Replicates that fail
#' estimation or drop a node are omitted from p-values with a count warning,
#' and remaining replicates supply the statistics (all p-values become `1` if
#' every replicate fails).
#'
#' Networks built from edge lists lack sequences, so resampling treats each
#' transition as independent and warns with alternatives (rebuilding sequences
#' for [build_mcml()], case-dropping, centrality stability, or
#' [permutation()]). For `mcml` networks using a non-`"sum"` method (such as
#' `"mean"` or `"max"`), each replicate re-applies that method to resampled
#' rows and does not support `actor`.
#'
#' @param x The network to bootstrap, or the result of `bootstrap_network()`
#'   for `print()` methods. It accepts a network with stored data from
#'   [build_network()], a bare network object (converted first), a grouped
#'   network (where every network is bootstrapped, including the macro and
#'   cluster networks of an `mcml`), or a mixed window network (where both
#'   components are bootstrapped). A `tna` model or `group_tna` is first rebuilt
#'   from its own sequences, and its `actor` metadata must be present when
#'   `actor` is requested. A network must contain its data, have more than one
#'   sequence or a valid one-hot grouping, have at least one observed transition
#'   for sequence networks, and not be built with `level`; anything else stops
#'   with an error.
#' @param iter The number of bootstrap replicates to draw, at least `2`. The
#'   default is `1000L`. Increasing `iter` lowers the smallest possible p-value
#'   (`1 / (iter + 1)`) and tightens quantile estimates.
#' @param ci_level The significance level between `0` and `1`, with default
#'   `0.05`. Confidence intervals cover `1 - ci_level`, and an edge counts as
#'   significant when its p-value is below `ci_level`. Lowering `ci_level`
#'   demands stronger evidence for significance and widens the intervals.
#' @param inference The test used to compute p-values. `"stability"` (the
#'   default) counts replicates outside the consistency range around the original
#'   weight, whereas `"threshold"` counts replicates whose absolute weight is
#'   below `edge_threshold`. Switching to `"threshold"` tests magnitude against a
#'   cutoff instead of proportional reproduction.
#' @param consistency_range Two multipliers of the original weight that define
#'   the consistency band for `inference = "stability"`, defaulting to
#'   `c(0.75, 1.25)`. For negative weights, the bounds swap so the range still
#'   runs from lower to upper, and `"threshold"` ignores this argument. Setting
#'   `"adaptive"` (for relative and frequency networks) computes the lower bound
#'   as `0.51 + 0.44 * N / (N + 4400)` from the number of transitions `N` and
#'   mirrors it around `1` for the upper bound. The adaptive band narrows as `N`
#'   grows: `0.51-1.49` for very few transitions, `0.59-1.41` at `1,000`,
#'   `0.74-1.26` at `5,000`, `0.87-1.13` at `20,000`, approaching `0.95-1.05`. A
#'   numeric range wider than the adaptive band triggers a recommendation message
#'   to use `"adaptive"`.
#' @param edge_threshold The minimum absolute weight a replicate must reach
#'   under `inference = "threshold"`. The default is `NULL`, which uses the 10th
#'   percentile of non-zero absolute original weights. `"stability"` does not use
#'   this argument.
#' @param seed A single number that makes resampling reproducible while leaving
#'   the session's random stream unchanged. For grouped networks, each network
#'   uses the same seed unless the groups share one scale
#'   (`scaling_scope = "all"`), where one stream runs over all groups; for mixed
#'   window networks, the seed is set once before both components. The default is
#'   `NULL`.
#' @param boundary Controls whether a replicate landing exactly on a
#'   consistency-range bound counts as outside under `inference = "stability"`.
#'   `"inclusive"` (the default) counts boundary hits as outside (`<=` or `>=`),
#'   while `"strict"` counts only strictly outside values (`<` or `>`).
#' @param ci_method The method used to build confidence intervals for edge
#'   weights. `"percentile"` (the default) uses empirical bootstrap quantiles
#'   (Efron), while `"basic"` reflects those quantiles around the observed weight
#'   as `(2 * theta_hat - q_{1 - alpha/2}, 2 * theta_hat - q_{alpha/2})` (Davison
#'   & Hinkley 1997, eq. 5.6). Basic intervals correct first-order bootstrap bias
#'   but can fall outside natural weight limits, such as below `0` near a
#'   boundary.
#' @param actor One or more column names identifying the actor for each
#'   sequence (outermost first for nested levels, such as
#'   `c("Group", "Student")`), looked up in metadata or wide sequence data.
#'   Supplying `actor` resamples whole actors with replacement instead of
#'   individual sequences, and for nested columns only the outermost level is
#'   resampled and reported for actor count, ICC, and design effect. The default
#'   is `NULL` (sequence-level resampling). It applies to fast-path transition
#'   networks (`"relative"`, `"frequency"`, `"co_occurrence"`), and columns must
#'   exist, have no missing values, name distinct levels nested outermost first
#'   with at least two outermost actors, and map one actor per sequence.
#' @param equal_actors Controls whether every group in a grouped network is
#'   resampled at the same actor count. `"none"` (the default) resamples each
#'   group's own actors, whereas `"mean"` draws as many whole actors with
#'   replacement in every replicate as the smallest group has. Under `"mean"`,
#'   intervals describe a common actor count, design-effect references are
#'   omitted, and the actors are those of `actor`, or of the column the network
#'   was built with when `actor` is `NULL`. Under `actor_weight` they must be the
#'   weighting actors. This option applies only to grouped networks counted from
#'   sequences; a single network or another method stops with an error.
#' @param ... Extra arguments ignored by `print()` and `summary()`, or
#'   forwarded to `cograph::splot()` and `cograph::plot_net_bootstrap_group()` by
#'   `plot()`.
#' @param object The result of `bootstrap_network()`, passed to `summary()`
#'   methods.
#' @return
#' Returns the bootstrap result. `print()` lists up to five strongest
#' significant edges by absolute bootstrap mean with their intervals,
#' iterations, significant-to-total edge counts, interval level, test settings,
#' and (when present) equal-actor counts and outermost nesting metrics.
#' `summary()` returns the per-edge `summary` table, `plot()` draws the network
#' with `cograph::splot()` (it needs the cograph package) and returns `x`
#' invisibly, and `net_prune(..., method = "bootstrap")` removes
#' non-significant edges.
#'
#' * `original`: The original network object.
#' * `mean`, `sd`: Matrices of bootstrap means and standard deviations for each
#'   edge weight.
#' * `p_values`: Matrix of bootstrap p-values.
#' * `significant`: Matrix of original weights where `p_value < ci_level`, and
#'   `0` elsewhere (including self-loops).
#' * `ci_lower`, `ci_upper`: Matrices of lower and upper confidence-interval
#'   bounds.
#' * `cr_lower`, `cr_upper`: Matrices of consistency-range bounds (used by
#'   `"stability"` only).
#' * `summary`: Data frame with one row per non-zero original edge (or
#'   unordered pair when undirected) and columns `from`, `to`, `weight`,
#'   `mean`, `sd`, `p_value`, `sig`, `ci_lower`, `ci_upper`, plus `cr_lower`
#'   and `cr_upper` under `"stability"`.
#' * `model`: Pruned network object whose weights equal `significant` (setting
#'   non-significant edges and self-loops to `0`, unlike [net_prune()] which
#'   keeps self-loops).
#' * `method`, `params`, `iter`, `ci_level`, `inference`, `ci_method`: Stored
#'   estimation and bootstrap settings.
#' * `consistency_range`, `edge_threshold`: Stored test settings.
#' * `actor`, `n_actors`: The `actor` column names (outermost first) and
#'   outermost actor count, or `NULL` when no actors are resampled.
#' * `equal_actors`: Present only with `equal_actors = "mean"`, a list
#'   containing `n_actors` drawn in every replicate of every group.
#' * `latency_cap`: Present only for latency networks, `"resolved"` if
#'   re-resolved per replicate or `"held"` if kept fixed.
#' * `meta`: Drawing defaults for `cograph::splot()`, including state colors
#'   and latency edge-width rules.
#' * `clustering`: Present only with `actor` and without `equal_actors`, a
#'   one-row data frame with `n_sequences`, `n_actors`, `icc`, `icc_ci_lower`,
#'   `icc_ci_upper`, and `deff_edges`.
#' * `clustering_edges`: Present only with `actor` and without `equal_actors`,
#'   a data frame with one row per `summary` edge and columns `from`, `to`,
#'   `icc`, `sd_actor`, `sd_sequence`, and `deff`.
#'
#' Grouped networks, an `mcml` included, return a named list of such results;
#' `print()` reports per-group counts, nesting metrics, and shared significant
#' edges when edge spaces overlap, `summary()` returns the stacked table with a
#' leading `group` column (stored in the `"summary"` attribute), and `plot()`
#' calls `cograph::plot_net_bootstrap_group()`. Mixed window networks return an
#' object holding `transition` and `cooccurrence` results, and `summary()`
#' returns a list of their two tables. `print()` methods return their input
#' invisibly.
#' @references
#' Davison, A. C., & Hinkley, D. V. (1997). _Bootstrap Methods and Their
#' Application_. Cambridge University Press.
#'
#' Field, C. A., & Welsh, A. H. (2007). Bootstrapping clustered data. _Journal
#' of the Royal Statistical Society: Series B_, 69(3), 369-390.
#'
#' Kish, L. (1965). _Survey Sampling_. Wiley.
#'
#' Shrout, P. E., & Fleiss, J. L. (1979). Intraclass correlations: Uses in
#' assessing rater reliability. _Psychological Bulletin_, 86(2), 420-428.
#' @seealso
#' `bayes_certainty` for the closed-form Bayesian counterpart (same result
#' layout, no resampling); `build_network`.
#' @examples
#' net <- build_network(data.frame(V1 = c("A","B","C"), V2 = c("B","C","A")),
#'   method = "relative")
#' boot <- bootstrap_network(net, iter = 10)
#' \donttest{
#' set.seed(1)
#' seqs <- data.frame(
#'   V1 = sample(LETTERS[1:4], 30, TRUE), V2 = sample(LETTERS[1:4], 30, TRUE),
#'   V3 = sample(LETTERS[1:4], 30, TRUE), V4 = sample(LETTERS[1:4], 30, TRUE)
#' )
#' net <- build_network(seqs, method = "relative")
#' boot <- bootstrap_network(net, iter = 20)
#' print(boot)
#' summary(boot)
#'
#' # Students nested in teams: resample whole teams
#' teams <- build_network(group_regulation_long, method = "relative",
#'                        actor = "Actor", action = "Action", time = "Time",
#'                        group = "Achiever")
#' bootstrap_network(teams, iter = 20, actor = "Group", seed = 1)
#' }
#'
#' @importFrom stats quantile sd
#' @export
bootstrap_network <- function(x,
                              iter = 1000L,
                              ci_level = 0.05,
                              inference = "stability",
                              consistency_range = c(0.75, 1.25),
                              edge_threshold = NULL,
                              seed = NULL,
                              boundary = c("inclusive", "strict"),
                              ci_method = c("percentile", "basic"),
                              actor = NULL,
                              equal_actors = c("none", "mean")) {
  equal_actors <- match.arg(equal_actors)
  # a tna model or group_tna is rebuilt as a Nestimate network (R/tna_input.R)
  x <- .tna_input(x, "bootstrap_network()", need_data = TRUE, actor = actor)
  boundary <- match.arg(boundary)
  ci_method <- match.arg(ci_method)

  # ---- wtna_mixed dispatch: bootstrap both components ----
  if (inherits(x, "wtna_mixed")) {
    if (!is.null(seed)) .local_seed(seed)
    result <- list(
      transition   = bootstrap_network(x$transition,   iter = iter,
                                       ci_level = ci_level, inference = inference,
                                       consistency_range = consistency_range,
                                       edge_threshold = edge_threshold,
                                       boundary = boundary,
                                       ci_method = ci_method, actor = actor),
      cooccurrence = bootstrap_network(x$cooccurrence, iter = iter,
                                       ci_level = ci_level, inference = inference,
                                       consistency_range = consistency_range,
                                       edge_threshold = edge_threshold,
                                       boundary = boundary,
                                       ci_method = ci_method, actor = actor)
    )
    class(result) <- "wtna_boot_mixed"
    return(result)
  }

  # ---- mcml dispatch: convert to netobject_group via as_tna ----
  if (inherits(x, "mcml")) {
    x <- as_tna(x)
  }

  if (!identical(equal_actors, "none") && !inherits(x, "netobject_group")) {
    stop(errorCondition(paste0(
      "`equal_actors` draws every group down to the smallest group's actor ",
      "count; give a grouped network (`build_network(group = )`)."),
      class = "nestimate_bad_input", call = NULL))
  }

  # ---- netobject_group dispatch: bootstrap each element ----
  .stop_multilevel_resampling(list(x), "bootstrap_network()")
  if (inherits(x, "netobject_group")) {
    .stop_single_unit_group(x)
    # groups on one scale (`scaling_scope = "all"`) are resampled together:
    # replicate b of every group is scaled on the scale they share
    joint <- identical(attr(x, "scaling_scope", exact = TRUE), "all") &&
      !is.null(x[[1L]][["scaling"]])
    # equal actor counts: every group draws as many actors as the smallest
    size <- NULL
    if (identical(equal_actors, "mean")) {
      actor <- .equal_actor_column(x[[1L]], actor, "bootstrap_network()")
      size <- .equal_actor_size(x, actor)
    }
    direct <- joint || !is.null(size)
    if (direct) {
      .check_bootstrap_args(iter, ci_level, inference, consistency_range)
      iter <- as.integer(iter)
      inference <- match.arg(inference, c("stability", "threshold"))
      .check_permutation_block(actor, paired = FALSE)
      # one stream for all groups: restarting it per group would give groups
      # of equal size the same draws, which a shared scale then couples
      if (!is.null(seed)) {
        .assert(is.numeric(seed), length(seed) == 1)
        .local_seed(seed)
      }
    }
    one_group <- function(net) {
      if (!direct) {
        return(bootstrap_network(net, iter = iter, ci_level = ci_level,
                                 inference = inference,
                                 consistency_range = consistency_range,
                                 edge_threshold = edge_threshold, seed = seed,
                                 boundary = boundary, ci_method = ci_method,
                                 actor = actor))
      }
      # each group from `seed`, as when bootstrapped one by one
      if (!joint && !is.null(seed)) .local_seed(seed)
      .bootstrap_draws(net, iter = iter, actor = actor, raw = joint,
                       size = size)
    }
    # the experimental note of a latency bootstrap is said once for the group
    said <- FALSE
    # so is the recommendation of the adaptive consistency range
    advised <- FALSE
    advise_once <- function(m) {
      if (advised) invokeRestart("muffleMessage")
      advised <<- TRUE
    }
    results <- withCallingHandlers(lapply(x, one_group),
                                   nestimate_experimental = function(m) {
      if (said) invokeRestart("muffleMessage")
      said <<- TRUE
    }, nestimate_adaptive_recommended = advise_once)
    if (direct) {
      draws <- if (joint) .finish_draws_jointly(results, unclass(x)) else
        results
      results <- withCallingHandlers(Map(function(net, d) {
        .bootstrap_assemble(net, d, iter = iter, ci_level = ci_level,
                            inference = inference,
                            consistency_range = consistency_range,
                            edge_threshold = edge_threshold,
                            boundary = boundary, ci_method = ci_method,
                            actor = actor)
      }, x, draws), nestimate_adaptive_recommended = advise_once)
      if (!is.null(size)) {
        results <- lapply(results, function(r) {
          r$equal_actors <- list(n_actors = size)
          r
        })
      }
    }
    class(results) <- c("net_bootstrap_group", "list")
    # every group's edges in one table, kept beside the groups (an attribute,
    # so the object still iterates as its groups); summary() returns it
    attr(results, "summary") <- .bootstrap_group_table(results)
    return(results)
  }

  # Accept netobject or cograph_network
  if (inherits(x, "cograph_network")) x <- .as_netobject(x)
  if (!inherits(x, "netobject")) {
    stop(errorCondition(
      "'x' must be a netobject from build_network().",
      class = "nestimate_bad_input", call = NULL)) # nocov
  }
  if (is.null(x$data)) {
    stop(errorCondition(
      "netobject does not contain $data. Rebuild with build_network().",
      class = "nestimate_bad_input", call = NULL))
  }

  # Note: edgelist-derived data has no actor / session grouping, so
  # row-resampling uses individual transitions as the unit -- which may
  # under-represent within-actor correlation. Case-dropping and actor-
  # level sequence reconstruction are both more robust alternatives.
  if (identical(attr(x$data, "source"), "edgelist")) {
    warning(warningCondition(paste0(
      "Bootstrapping a network built from edgelist input (no per-actor ",
      "sequence data). Each transition is treated as an independent case, ",
      "which has limitations when transitions are correlated within ",
      "actors or sessions.\n",
      "Better alternatives:\n",
      "  * Rebuild as a sequence-based network: build_network(data, ",
      "method = \"tna\", actor = <...>, action = <...>, time = <...>) ",
      "then feed the result to build_mcml(). This reconstructs per-actor ",
      "sequences (via prepare()) so bootstrap and case-dropping operate at ",
      "the actor level natively.\n",
      "  * Use case-dropping rather than bootstrap:\n",
      "      - casedrop_reliability(x)  - model-level edge-weight reliability\n",
      "      - centrality_stability(x)  - per-centrality CS coefficient\n",
      "  * permutation(x, y) for comparing two networks."),
      class = "nestimate_edgelist_resampling", call = NULL))
  }

  # ---- Input validation ----
  .check_bootstrap_args(iter, ci_level, inference, consistency_range)
  iter <- as.integer(iter)
  inference <- match.arg(inference, c("stability", "threshold"))
  .check_permutation_block(actor, paired = FALSE)

  if (!is.null(seed)) {
    .assert(is.numeric(seed), length(seed) == 1)
    .local_seed(seed)
  }

  draws <- .bootstrap_draws(x, iter = iter, actor = actor,
                            peers = .held_scale_peers(x))
  .bootstrap_assemble(x, draws, iter = iter, ci_level = ci_level,
                      inference = inference,
                      consistency_range = consistency_range,
                      edge_threshold = edge_threshold, boundary = boundary,
                      ci_method = ci_method, actor = actor)
}


#' Draw the bootstrap replicates of one network
#'
#' The resampling half of bootstrap_network(): replicates of the network's
#' weights, built as the network was (its estimator, actor weighting,
#' scaling and threshold). With `raw = TRUE` the replicates are left
#' unscaled and unthresholded, for a grouped network scaled on one scale
#' (the caller finishes every group's replicate b together). A network on a
#' shared scale bootstrapped alone is finished with `peers`, the other
#' groups' observed unscaled weights.
#' @return list(boot_matrices, reference, units, trans_2d, block_ids,
#'   latency_boot); the replicate matrices are iter x n_states^2,
#'   flattened column-major.
#' @noRd
.bootstrap_draws <- function(x, iter, actor, peers = list(), raw = FALSE,
                             size = NULL) {
  joint <- !is.null(x[["shared_scale"]]) && !is.null(x[["scaling"]])
  shaped <- x
  if (raw || joint) {
    # `[<-` with list(): `$<-` NULL would drop the element
    x["scaling"] <- list(NULL)
    x$threshold <- 0
  }
  data <- x$data
  params <- x$params
  scaling <- x$scaling
  threshold <- x$threshold
  level <- x$level
  reference <- units <- trans_2d <- block_ids <- NULL
  # ---- Resolve method and get estimator ----
  method <- .resolve_method_alias(x$method)
  estimator <- get_estimator(method)
  directed <- estimator$directed

  states <- x$nodes$label
  n_states <- length(states)

  .stop_single_unit(x)

  # ---- Dispatch bootstrap ----
  # Fast precomputed path only works when data has usable columns
  has_data <- is.data.frame(data) && ncol(data) > 0L && nrow(data) > 0L
  count_method <- .resampling_method(method, params)
  counts_relative <- .counts_are_relative(count_method, params)
  # An mcml layer whose pairs were combined by a mean, median, maximum,
  # minimum, geometric mean or density (as_tna() records it) is not a sum of
  # per-unit counts: each resample combines its own rows the same way.
  aggregation <- .param_get(params, "aggregation", "sum")
  latency_boot <- NULL
  if (identical(method, "latency")) {
    if (!is.null(actor)) {
      stop(errorCondition(paste0(
        "`actor` is not supported for a latency network: its sequences are ",
        "resampled. To resample within groups, build it with `group` and ",
        "bootstrap the grouped network."),
        class = "nestimate_actor_unsupported", call = NULL))
    }
    .latency_experimental_message()
    latency_boot <- .bootstrap_latency(x, iter)
    boot_matrices <- latency_boot$weights
  } else if (!identical(aggregation, "sum") && has_data &&
      count_method %in% c("relative", "frequency")) {
    if (!is.null(actor)) {
      stop(errorCondition(
        sprintf(paste0("`actor` is not supported for a network whose ",
                       "transitions were combined by method = \"%s\"."),
                aggregation),
        class = "nestimate_actor_unsupported", call = NULL))
    }
    boot_matrices <- .bootstrap_aggregated(
      .resampling_transition_data(data, x$metadata, params),
      method = count_method, params = params, states = states,
      scaling = scaling, threshold = threshold, iter = iter,
      is_relative = counts_relative,
      include_zeros = .scaling_includes_zeros(method)
    )
  } else if (count_method %in% c("relative", "frequency", "co_occurrence")) {
    if (!has_data) {
      stop(errorCondition(
        paste0(
          "Bootstrap requires the original data stored in the netobject. ",
          "For wtna/cna networks, use wtna() directly instead of ",
          "build_network(method='cna')."),
        class = "nestimate_bad_input", call = NULL))
    }
    transition_data <- .resampling_transition_data(data, x$metadata, params)
    trans_2d <- .precompute_per_sequence(transition_data, count_method, params,
                                         states)
    .stop_no_transition(trans_2d, "bootstrap_network()")
    # Several actor columns are nested levels: every level is checked, and
    # only the outermost is resampled (Davison & Hinkley, 1997, section 3.8:
    # resampling inside the clusters as well overstates the variance).
    if (length(actor) > 1L) {
      .check_actor_levels(lapply(actor, function(col) {
        .permutation_block_ids(x, col, nrow(trans_2d), "x")
      }), actor)
    }
    block_ids <- if (is.null(actor)) NULL else
      .permutation_block_ids(x, actor[[1L]], nrow(trans_2d), "x")
    # Cluster bootstrap: resample whole units (summed counts), top level only
    units <- if (is.null(block_ids)) trans_2d else
      rowsum(trans_2d, block_ids, reorder = FALSE)
    if (!is.null(block_ids) && nrow(units) < 2L) {
      stop(errorCondition(
        sprintf("`actor = \"%s\"` has %d actor; resampling needs at least 2.",
                actor[[1L]], nrow(units)),
        class = "nestimate_bad_actor", call = NULL))
    }
    aw <- x$actor_weight
    if (is.null(aw)) {
      # the network's own scaling domain: a wtna network resampled as counts
      # still scales its non-zero cells only, as build_network() did
      boot_matrices <- .bootstrap_counts(
        units, method = count_method, states = states, scaling = scaling,
        threshold = threshold, iter = iter, is_relative = counts_relative,
        include_zeros = .scaling_includes_zeros(method), size = size
      )
      # sequence-level reference drawn in the same run, for the design
      # effect (not at equal actor counts, where it has no equal size)
      reference <- if (is.null(block_ids) || !is.null(size)) NULL else .bootstrap_counts(
        trans_2d, method = count_method, states = states, scaling = scaling,
        threshold = threshold, iter = iter, is_relative = counts_relative,
        include_zeros = .scaling_includes_zeros(method)
      )
    } else {
      # Whole weighting actors are resampled (or blocks that contain them),
      # each draw a new actor, and every replicate is reweighted (under
      # "icc" with rho estimated again from the replicate): drawing every
      # unit once rebuilds the network.
      weight_ids <- .weight_actor_ids(x, aw$actor, nrow(trans_2d), "x")
      kind <- .count_kind(count_method, params, n_states)
      boot_matrices <- .bootstrap_counts_weighted(
        trans_2d, .weighting_units(weight_ids, block_ids, actor, aw$actor),
        weight_ids, aw, kind, states = states, scaling = scaling,
        threshold = threshold, iter = iter,
        include_zeros = .scaling_includes_zeros(method), size = size
      )
      # the reference draws sequences, each joining its own actor, so the
      # same estimator is compared with and without the clustering
      reference <- if (is.null(block_ids) || !is.null(size)) NULL else .bootstrap_counts_weighted(
        trans_2d, as.list(seq_len(nrow(trans_2d))), weight_ids, aw, kind,
        states = states, scaling = scaling, threshold = threshold,
        iter = iter, include_zeros = .scaling_includes_zeros(method),
        new_actor_per_draw = FALSE
      )
    }
  } else {
    .stop_block_unsupported(actor, method)
    .stop_no_transition_refit(x, method, "bootstrap_network()")
    boot_matrices <- .bootstrap_association(
      data = data, estimator = estimator, params = params, states = states,
      scaling = scaling, threshold = threshold, iter = iter,
      level = level, id_col = params$id,
      include_zeros = .scaling_includes_zeros(method)
    )
  }


  draws <- list(boot_matrices = boot_matrices, reference = reference,
                units = units, trans_2d = trans_2d, block_ids = block_ids,
                latency_boot = latency_boot)
  if (joint && !raw) draws <- .finish_draws_jointly(list(draws), list(shaped), peers)[[1L]]
  draws
}


#' Scale every group's replicate b on one shared scale
#'
#' Each group keeps its own dimensions. A replicate that failed in any group
#' (an association fit returns NA) has no shared scale, so it is NA in every
#' group and left out of all their statistics.
#' @param draws List of .bootstrap_draws(raw = TRUE) results, one per network.
#' @param nets The networks (their scaling and thresholds).
#' @param peers Unscaled weights held at their observed values.
#' @return `draws`, with `boot_matrices` and `reference` finished.
#' @noRd
.finish_draws_jointly <- function(draws, nets, peers = list()) {
  dims <- vapply(nets, function(net) nrow(net$weights), integer(1L))
  include_zeros <- .scaling_includes_zeros(nets[[1L]]$method)
  finish <- function(boots) {
    iter <- nrow(boots[[1L]])
    per_replicate <- lapply(seq_len(iter), function(b) {
      mats <- Map(function(B, k) matrix(B[b, ], k, k), boots, dims)
      if (any(vapply(mats, anyNA, logical(1L)))) {
        return(lapply(mats, function(m) rep(NA_real_, length(m))))
      }
      lapply(.finish_shuffled(mats, nets, peers, include_zeros), as.vector)
    })
    lapply(seq_along(boots), function(g) {
      matrix(unlist(lapply(per_replicate, `[[`, g), use.names = FALSE),
             nrow = iter, byrow = TRUE)
    })
  }
  boots <- finish(lapply(draws, `[[`, "boot_matrices"))
  has_reference <- !vapply(draws, function(d) is.null(d$reference), logical(1L))
  references <- if (all(has_reference)) finish(lapply(draws, `[[`, "reference"))
  Map(function(d, g) {
    d$boot_matrices <- boots[[g]]
    if (!is.null(references)) d$reference <- references[[g]]
    d
  }, draws, seq_along(draws))
}


#' Statistics, summary and result object of a bootstrap
#'
#' The second half of bootstrap_network(): from the replicates of
#' .bootstrap_draws() to the `net_bootstrap`.
#' @noRd
.bootstrap_assemble <- function(x, draws, iter, ci_level, inference,
                                consistency_range, edge_threshold, boundary,
                                ci_method, actor) {
  method <- .resolve_method_alias(x$method)
  # "adaptive" becomes its two multipliers here, where every path ends; a
  # numeric range wider than the adaptive one is said to be so
  consistency_range <- .resolve_consistency_range(
    consistency_range, x, "bootstrap_network()")
  if (identical(inference, "stability")) {
    .recommend_adaptive_range(consistency_range, x, "bootstrap_network()")
  }
  # a row-wise scaling can make an undirected network directed; networks
  # built without the new settings keep the estimator's flag, as before
  directed <- get_estimator(method)$directed ||
    (.is_shaped(x) && isTRUE(x$directed))
  params <- x$params
  scaling <- x$scaling
  threshold <- x$threshold
  level <- x$level
  original <- x
  states <- original$nodes$label
  n_states <- length(states)
  boot_matrices <- draws$boot_matrices
  reference <- draws$reference
  units <- draws$units
  trans_2d <- draws$trans_2d
  block_ids <- draws$block_ids
  latency_boot <- draws$latency_boot

  # ---- Auto edge_threshold for threshold inference ----
  if (inference == "threshold" && is.null(edge_threshold)) {
    abs_weights <- abs(as.vector(original$weights))
    nz_weights <- abs_weights[abs_weights > 0]
    edge_threshold <- if (length(nz_weights) > 0) {
      quantile(nz_weights, probs = 0.10)
    } else {
      0
    }
  }

  # ---- Compute statistics ----
  stats <- .compute_bootstrap_stats(
    boot_matrices = boot_matrices,
    original_matrix = original$weights,
    states = states,
    directed = directed,
    iter = iter,
    ci_level = ci_level,
    inference = inference,
    consistency_range = consistency_range,
    edge_threshold = edge_threshold,
    boundary = boundary,
    ci_method = ci_method
  )
  # a mean latency network is tested on its speed score (the weight with the
  # floor taken off), and needs replies in several sequences
  if (!is.null(latency_boot$scores) && identical(inference, "stability")) {
    stats <- .latency_stability(stats, latency_boot, original$weights,
                                params$latency_floor, consistency_range,
                                boundary, ci_level)
  }

  # ---- Build summary data frame ----
  summary_df <- .build_bootstrap_summary(
    stats = stats,
    original_matrix = original$weights,
    states = states,
    directed = directed,
    ci_level = ci_level,
    inference = inference
  )
  if (!is.null(latency_boot)) {
    edge <- cbind(summary_df$from, summary_df$to)
    summary_df$n_replies <- original$n_replies[edge]
    summary_df$n_sequences <- matrix(latency_boot$n_sequences, n_states,
                                     n_states, dimnames = dimnames(original$weights))[edge]
    if (!is.null(stats$cv)) summary_df$cv <- stats$cv[edge]
  }

  # ---- Build pruned model ----
  pruned_matrix <- stats$significant
  pruned_edges <- .extract_edges_from_matrix(pruned_matrix, directed = directed)

  model <- list(
    weights = pruned_matrix,
    nodes = original$nodes,
    edges = pruned_edges,
    directed = directed,
    method = method,
    params = params,
    scaling = scaling,
    threshold = threshold,
    n_nodes = n_states,
    n_edges = nrow(pruned_edges),
    level = level,
    meta = c(list(source = "nestimate", layout = NULL,
                  tna = list(method = method)), .splot_contract(method)),
    node_groups = NULL
  )
  class(model) <- c("netobject", "cograph_network")

  # ---- Assemble result ----
  result <- list(
    original          = original,
    mean              = stats$mean,
    sd                = stats$sd,
    p_values          = stats$p_values,
    significant       = stats$significant,
    ci_lower          = stats$ci_lower,
    ci_upper          = stats$ci_upper,
    cr_lower          = stats$cr_lower,
    cr_upper          = stats$cr_upper,
    summary           = summary_df,
    model             = model,
    method            = method,
    params            = params,
    iter              = iter,
    ci_level          = ci_level,
    inference         = inference,
    consistency_range = consistency_range,
    edge_threshold    = edge_threshold,
    ci_method         = ci_method,
    actor             = actor,
    n_actors          = if (is.null(actor)) NULL else nrow(units)
  )
  if (!is.null(latency_boot)) {
    result$latency_cap <- latency_boot$cap
    # drawn as the network itself is (cograph's rendering contract)
    result$meta <- .splot_contract(method)
  }
  # the design effect needs its reference, which equal actor counts skip
  if (!is.null(actor) && !is.null(reference)) {
    clus <- .build_bootstrap_clustering(stats$sd, reference, trans_2d,
                                        block_ids, summary_df, states)
    result$clustering <- clus$overall
    result$clustering_edges <- clus$edges
  }
  class(result) <- "net_bootstrap"
  .declare_source_fill(result, original)
}


#' Validate bootstrap_network()'s numeric arguments
#' @noRd
.check_bootstrap_args <- function(iter, ci_level, inference,
                                  consistency_range) {
  .assert(
    is.numeric(iter), length(iter) == 1, iter >= 2,
    is.numeric(ci_level), length(ci_level) == 1, ci_level > 0, ci_level < 1,
    is.character(inference), length(inference) == 1,
    "`consistency_range` must be two numbers or \"adaptive\"" =
      identical(consistency_range, "adaptive") ||
      (is.numeric(consistency_range) && length(consistency_range) == 2)
  )
  invisible(NULL)
}


#' Tidy nesting diagnostics of a blocked bootstrap
#'
#' Design effect = variance over unit-level replicates / variance over
#' sequence-level replicates (Kish, 1965); ICC as in permutation().
#' @noRd
.build_bootstrap_clustering <- function(sd_blocked, reference, trans_2d,
                                        block_ids, summary_df, states) {
  n_states <- length(states)
  sd_unblocked <- matrix(apply(reference, 2, stats::sd, na.rm = TRUE),
                         n_states, n_states, dimnames = list(states, states))
  icc <- .block_icc(trans_2d, block_ids, rep("x", length(block_ids)))
  icc_edges <- matrix(icc$per_edge, n_states, n_states, byrow = TRUE,
                      dimnames = list(states, states))
  at <- cbind(summary_df$from, summary_df$to)
  edges <- data.frame(
    from = summary_df$from, to = summary_df$to,
    icc = icc_edges[at],
    sd_actor = sd_blocked[at], sd_sequence = sd_unblocked[at],
    deff = (sd_blocked[at] / sd_unblocked[at])^2,
    stringsAsFactors = FALSE
  )
  overall <- data.frame(
    n_sequences = nrow(trans_2d),
    n_actors = length(unique(block_ids)),
    icc = icc$estimate,
    icc_ci_lower = icc$ci[1L], icc_ci_upper = icc$ci[2L],
    deff_edges = stats::median(edges$deff[is.finite(edges$deff)])
  )
  list(overall = overall, edges = edges)
}


#' Reattach grouping columns needed by transition resampling
#' @noRd
.resampling_transition_data <- function(data, metadata, params) {
  if (!is.data.frame(data) || !is.data.frame(metadata)) return(data)
  needed <- unique(c(params$actor, params$id, params$id_col))
  needed <- needed[!is.na(needed) & nzchar(needed)]
  add <- setdiff(intersect(needed, names(metadata)), names(data))
  if (length(add) == 0L) return(data)
  .keep_window_attrs(cbind(metadata[, add, drop = FALSE], data), data)
}

# A network estimated from binary indicator columns, by build_network() or wtna().
#' @noRd
.is_onehot_params <- function(params) {
  !is.null(.param_get(params, "codes")) ||
    identical(.param_get(params, "format"), "onehot")
}

# .prepare_onehot() records its windows as attributes, and selecting columns
# drops them. Without them the positions read as one unwindowed sequence.
#' @noRd
.keep_window_attrs <- function(subset, source) {
  kept <- intersect(names(attributes(source)),
                    c("windowed", "window_size", "window_span", "codes"))
  attributes(subset)[kept] <- attributes(source)[kept]
  subset
}


#' The count-based method a network is resampled by
#'
#' wtna() networks hold one-hot counts, the same as frequency, relative and
#' co_occurrence do, so their units are resampled the same way. Refitting on
#' shuffled rows would break the time order their transitions are counted on.
#' @param method The resolved method name.
#' @param params The network's stored parameters.
#' @return A method name.
#' @noRd
.resampling_method <- function(method, params) {
  if (!.is_onehot_params(params)) return(method)
  switch(method,
    wtna_cooccurrence = "co_occurrence",
    wtna = if (identical(.param_get(params, "type"), "relative")) "relative" else
      "frequency",
    method
  )
}

# One-hot co-occurrence can also be row-normalised, by `type = "relative"`.
#' @noRd
.counts_are_relative <- function(method, params) {
  method == "relative" ||
    (method == "co_occurrence" &&
       identical(.param_get(params, "type"), "relative"))
}

#' Refuse to resample a sequence network that holds a single unit
#'
#' Resampling draws whole sequences (or, for one-hot data, whole actors or
#' sessions). With one there is nothing to draw: every resample is the data,
#' which gives intervals of zero width and p-values of 1 that read as certainty.
#' @param x A netobject.
#' @param label Group name for the message, or NULL.
#' @noRd
.stop_single_unit <- function(x, label = NULL) {
  data <- x$data
  if (!is.data.frame(data) || is.null(x$method)) return(invisible(NULL))
  params <- x$params
  method <- .resampling_method(.resolve_method_alias(x$method), params)
  sequence_based <- method %in% c("relative", "frequency", "co_occurrence",
                                  "attention", "ngram", "gap", "reverse") ||
    .is_onehot_params(params) || isTRUE(attr(data, "windowed"))
  if (!sequence_based) return(invisible(NULL))
  n_units <- .transition_resampling_n_sequences(
    .resampling_transition_data(data, x$metadata, params), params
  )
  if (!is.na(n_units) && n_units == 1L) {
    stop(errorCondition(
      paste0(if (is.null(label)) "" else paste0(label, ": "),
             "This network rests on one sequence, so there is nothing to ",
             "resample. Rebuild it with `actor` or `session` set to the column ",
             "that identifies the units."),
      class = c("nestimate_single_sequence", "nestimate_bad_input"),
      call = NULL
    ))
  }
  invisible(NULL)
}

# A sequence network with no observed transition (no sequence has two
# adjacent observed states) gives all-zero resamples and zero-width
# intervals; it is refused, as transition_entropy() and the landscapes do.
#' @param counts Per-unit transition counts (.precompute_per_sequence()).
#' @param verb The verb, for the message.
#' @noRd
.stop_no_transition <- function(counts, verb) {
  if (is.null(counts) || sum(counts) > 0) return(invisible(NULL))
  stop(errorCondition(sprintf(paste0(
    "%s: no transition is observed (no sequence has two adjacent observed ",
    "states), so there is nothing to resample."), verb),
    class = c("nestimate_no_transition", "nestimate_bad_input"),
    call = NULL))
}

# attention, ngram, gap and reverse networks are resampled by refitting, so
# there are no per-unit counts to sum: the network's own estimator, run once
# on its stored data, says whether any transition is observed.
#' @param net A netobject.
#' @param method Its resolved method.
#' @param verb The verb, for the message.
#' @noRd
.stop_no_transition_refit <- function(net, method, verb) {
  if (!method %in% c("attention", "ngram", "gap", "reverse") ||
      !is.data.frame(net$data)) {
    return(invisible(NULL))
  }
  fit <- do.call(get_estimator(method)$fn,
                 c(list(data = net$data), net$params))
  .stop_no_transition(fit$matrix, verb)
}

#' @noRd
.stop_single_unit_group <- function(x) {
  invisible(Map(.stop_single_unit, x, label = names(x)))
}

#' Note that a transition network rests on one sequence
#'
#' Building one is legitimate; resampling it is refused by
#' \code{.stop_single_unit()}. Class \code{nestimate_single_sequence}.
#' @noRd
.single_sequence_note <- function() {
  # base R has no messageCondition(); add the class to a simpleMessage
  cond <- simpleMessage(paste0(
    "A network with one long sequence is not recommended and can't be ",
    "validated using bootstrap and other confirmatory testings.\n"))
  class(cond) <- c("nestimate_single_sequence", class(cond))
  message(cond)
}


#' @noRd
.transition_resampling_n_sequences <- function(data, params) {
  if (!is.data.frame(data)) {
    return(NA_integer_)
  }
  concat <- .wide_resampling_concat(params)
  if (concat > 1L) return(as.integer(ceiling(nrow(data) / concat)))
  # The units the resampler draws: for one-hot data, the actors (or
  # sessions) of `params$actor` (.precompute_per_sequence_onehot()), and
  # without one, the rows are time points of one sequence; otherwise every
  # row is a sequence, whatever id it carries (the estimators count each
  # row as its own sequence and the resampler draws rows).
  if (!.is_onehot_params(params)) return(nrow(data))
  actor <- .param_get(params, "actor")
  if (is.null(actor)) return(1L)
  if (!all(actor %in% names(data))) return(nrow(data))
  if (length(actor) == 1L) return(length(unique(data[[actor]])))
  length(unique(interaction(data[, actor, drop = FALSE], drop = TRUE)))
}


#' Number of wide rows merged into one resampling sequence
#'
#' Onehot and long estimators do not use the wide-row concat option.
#' @param params Stored estimator parameters.
#' @return A positive integer.
#' @noRd
.wide_resampling_concat <- function(params) {
  if (!is.null(.param_get(params, "codes")) ||
      .param_get(params, "format", "auto") %in% c("onehot", "long")) {
    return(1L)
  }
  concat <- as.integer(.param_get(params, "concat", 1L))
  .assert("'concat' must be a positive integer." =
              length(concat) == 1L && !is.na(concat) && concat >= 1L)
  concat
}


# ---- Transition fast path ----

#' Bootstrap transition networks via pre-computed per-sequence counts
#' @noRd
.bootstrap_transition <- function(data, method, params, states,
                                  scaling, threshold, iter) {
  counts <- .precompute_per_sequence(data, method, params, states)
  .stop_no_transition(counts, "bootstrap_network()")
  .bootstrap_counts(counts,
                    method = method, states = states, scaling = scaling,
                    threshold = threshold, iter = iter)
}


#' Bootstrap from a precomputed unit x (n_states^2) count matrix
#'
#' Rows are the resampling units: sequences, or whole blocks (summed
#' counts) for the cluster bootstrap.
#' @noRd
.bootstrap_counts <- function(trans_2d, method, states, scaling, threshold,
                              iter, is_relative = method == "relative",
                              include_zeros = .scaling_includes_zeros(method),
                              size = NULL) {
  n_states <- length(states)
  nbins <- n_states * n_states
  n_seq <- nrow(trans_2d)
  # `size` units per replicate (equal_actors); all of them by default
  n_draw <- size %||% n_seq

  # vapply: each iteration resamples sequences + sums + post-processes
  boot_flat <- vapply(seq_len(iter), function(i) {
    idx <- sample.int(n_seq, n_draw, replace = TRUE)
    boot_counts <- colSums(trans_2d[idx, , drop = FALSE])
    # Inline post-processing (no dimnames -- we flatten immediately)
    mat <- matrix(boot_counts, n_states, n_states, byrow = TRUE)
    .finish_replicate(mat, is_relative, scaling, include_zeros, threshold)
  }, numeric(nbins))

  # With one state (nbins = 1) vapply returns a vector; keep it nbins x iter
  # so the result is always iter x nbins.
  t(matrix(boot_flat, nrow = nbins))
}


#' The resampling units of an actor-weighted network
#'
#' The network weights whole actors, so a resample draws whole actors: by
#' default the weighting actors themselves, with `actor` the blocks that
#' contain them. A block that splits a weighting actor (sessions of one
#' person resampled as separate units) would rebuild a different network
#' from the same data, and is refused.
#' @param weight_ids Weighting actor of each row.
#' @param block_ids Resampling block of each row, or NULL.
#' @param block,weight_cols Column names, for the message.
#' @return A list of row-index vectors, one per unit.
#' @noRd
.weighting_units <- function(weight_ids, block_ids, block, weight_cols) {
  by_first <- function(ids) {
    unname(split(seq_along(ids), factor(ids, levels = unique(ids))))
  }
  units <- if (is.null(block_ids)) by_first(weight_ids)
  if (length(units) == 1L) {
    stop(errorCondition(sprintf(paste0(
      "This network weights one actor (`%s`), so there is nothing to ",
      "resample."), paste(weight_cols, collapse = ", ")),
      class = c("nestimate_single_sequence", "nestimate_bad_input"),
      call = NULL))
  }
  if (is.null(block_ids)) return(units)
  blocks_per_actor <- vapply(split(block_ids, weight_ids),
                             function(b) length(unique(b)), integer(1L))
  if (any(blocks_per_actor > 1L)) {
    stop(errorCondition(sprintf(paste0(
      "With `actor_weight`, the bootstrap resamples whole actors (`%s`) or ",
      "blocks that contain them; `actor = \"%s\"` splits %d of them. ",
      "Leave `actor` out, or name a column that contains each actor."),
      paste(weight_cols, collapse = ", "), block[[1L]],
      sum(blocks_per_actor > 1L)),
      class = "nestimate_bad_actor", call = NULL))
  }
  by_first(block_ids)
}


#' One replicate of an actor-weighted network, as flattened counts
#'
#' With `new_actor_per_draw`, every drawn unit is a new copy: its actors get
#' keys of their own, so an actor drawn twice counts as two actors (the
#' cluster bootstrap). Without it, drawn rows join their own actor (the
#' sequence-level reference). Under "icc", rho is estimated again from the
#' replicate's actors, the build's other groups held at their observed
#' tables. Drawing every unit once rebuilds the network's weighted counts.
#' @param units List of row-index vectors (.weighting_units()).
#' @param drawn Indices into `units`.
#' @return n_states^2 weighted counts, row-major.
#' @noRd
.weighted_replicate <- function(trans_2d, units, drawn, weight_ids,
                                actor_weight, kind, n_states,
                                new_actor_per_draw = TRUE) {
  picked <- units[drawn]
  rows <- unlist(picked, use.names = FALSE)
  key <- if (new_actor_per_draw) {
    paste(rep(seq_along(picked), lengths(picked)), weight_ids[rows],
          sep = "\x1f")
  } else {
    weight_ids[rows]
  }
  table <- rowsum(trans_2d[rows, , drop = FALSE], key, reorder = FALSE)
  icc <- .reestimate_rho(actor_weight,
                         stats::setNames(list(table), actor_weight$group),
                         kind, n_states)
  .actor_weighted_flat(table, actor_weight$rule, icc, n_states,
                       kind$by_row, kind$pair_cells)
}


#' Bootstrap a network whose actors are weighted (`actor_weight`)
#'
#' Draws `length(units)` units with replacement per replicate (the same
#' random numbers .bootstrap_counts() uses for as many units) and reweights
#' each replicate's actors (.weighted_replicate()) before forming the
#' weights.
#' @param units List of row-index vectors (.weighting_units()).
#' @param weight_ids One weighting-actor id per row of `trans_2d`.
#' @param actor_weight The network's `$actor_weight`.
#' @param kind .count_kind() of the network.
#' @noRd
.bootstrap_counts_weighted <- function(trans_2d, units, weight_ids,
                                       actor_weight, kind, states, scaling,
                                       threshold, iter, include_zeros,
                                       new_actor_per_draw = TRUE,
                                       size = NULL) {
  n_states <- length(states)
  nbins <- n_states * n_states
  n_units <- length(units)
  n_draw <- size %||% n_units
  boot_flat <- vapply(seq_len(iter), function(i) {
    flat <- .weighted_replicate(trans_2d, units,
                                sample.int(n_units, n_draw, replace = TRUE),
                                weight_ids, actor_weight, kind, n_states,
                                new_actor_per_draw)
    .finish_replicate(matrix(flat, n_states, n_states, byrow = TRUE),
                      kind$normalize, scaling, include_zeros, threshold)
  }, numeric(nbins))
  t(matrix(boot_flat, nrow = nbins))
}


#' Row-normalise, scale and threshold one replicate, flattened column-major
#' @noRd
.finish_replicate <- function(mat, is_relative, scaling, include_zeros,
                              threshold) {
  if (is_relative) {
    rs <- rowSums(mat)
    nz <- rs > 0
    mat[nz, ] <- mat[nz, ] / rs[nz]
  }
  if (!is.null(scaling)) {
    mat <- .apply_scaling(mat, scaling, include_zeros = include_zeros)
  }
  if (threshold > 0) mat[abs(mat) < threshold] <- 0
  as.vector(mat)
}


#' Bootstrap an mcml layer whose transitions were combined other than by sum
#'
#' build_mcml() combines the weights of the transitions between two clusters
#' (or two states) with net_aggregate_weights(): a mean, median, maximum,
#' minimum, geometric mean or density. Those are not sums of per-unit
#' counts, so each resample combines the weights of the transitions its
#' drawn units hold, then applies what the fit applied after aggregating
#' (`symmetrize`, row normalisation for type = "tna"). Every transition of a
#' unit carries the unit's weight: an edge-list row holds one transition of
#' its row weight, a sequence holds transitions of weight 1.
#' @param data,method,params,states As for .precompute_per_sequence().
#' @param scaling,threshold,iter,is_relative,include_zeros As for
#'   .bootstrap_counts().
#' @return An iter x n_states^2 matrix of flattened (column-major) replicates.
#' @noRd
.bootstrap_aggregated <- function(data, method, params, states, scaling,
                                  threshold, iter, is_relative,
                                  include_zeros) {
  aggregation <- .param_get(params, "aggregation")
  n_states <- length(states)
  nbins <- n_states * n_states
  counts <- .precompute_per_sequence_counts(data, method, params, states)
  row_weight <- .param_get(params, "row_weight")
  unit_weight <- if (is.null(row_weight)) rep(1, nrow(counts)) else
    data[[row_weight]]
  n_possible <- .param_get(params, "n_possible")
  # cells are flattened row-major in `counts`
  cell_possible <- if (is.null(n_possible)) rep(1, nbins) else
    as.vector(t(n_possible[states, states, drop = FALSE]))
  # one record per (unit, cell) holding transitions of a non-zero weight;
  # net_aggregate_weights() leaves zero weights out
  counts[unit_weight == 0, ] <- 0
  at <- which(counts > 0, arr.ind = TRUE)
  rec_unit <- at[, 1L]
  rec_n <- counts[at]
  rec_w <- unit_weight[rec_unit]
  by_cell <- split(seq_along(rec_unit), at[, 2L])
  cells <- as.integer(names(by_cell))
  n_units <- nrow(counts)
  symmetrize <- isTRUE(.param_get(params, "symmetrize", FALSE))

  boot_flat <- vapply(seq_len(iter), function(i) {
    drawn <- tabulate(sample.int(n_units, n_units, replace = TRUE), n_units)
    mult <- drawn[rec_unit] * rec_n
    flat <- numeric(nbins)
    flat[cells] <- vapply(seq_along(cells), function(j) {
      r <- by_cell[[j]]
      .aggregate_repeated(rec_w[r], mult[r], aggregation,
                          cell_possible[cells[j]])
    }, numeric(1L))
    mat <- matrix(flat, n_states, n_states, byrow = TRUE)
    if (symmetrize) mat <- (mat + t(mat)) / 2
    .finish_replicate(mat, is_relative, scaling, include_zeros, threshold)
  }, numeric(nbins))
  t(matrix(boot_flat, nrow = nbins))
}


#' net_aggregate_weights() of values repeated `times` times
#'
#' Equals `net_aggregate_weights(rep(values, times), method, n_possible)`
#' for non-negative values, without building the repeated vector.
#' @noRd
.aggregate_repeated <- function(values, times, method, n_possible = 1) {
  keep <- times > 0 & values != 0
  values <- values[keep]
  times <- times[keep]
  if (length(values) == 0L) return(0)
  switch(method,
    mean = sum(values * times) / sum(times),
    density = sum(values * times) / n_possible,
    max = max(values),
    min = min(values),
    geomean = exp(sum(log(values) * times) / sum(times)),
    median = {
      ord <- order(values)
      values <- values[ord]
      ends <- cumsum(times[ord])
      total <- ends[length(ends)]
      at <- function(pos) values[which(ends >= pos)[1L]]
      (at(floor((total + 1) / 2)) + at(floor(total / 2) + 1)) / 2
    },
    stop(errorCondition(paste0("Unknown aggregation: ", method),
                        class = "nestimate_bad_input", call = NULL))
  )
}


#' Pre-compute per-sequence count matrices
#'
#' Returns an n_seq x (n_states^2) matrix where each row holds the
#' flattened transition (or co-occurrence) counts for one sequence.
#'
#' Only wide-format data is supported for the bootstrap fast path.
#' For long-format data, convert first using
#' \code{\link{convert_sequence_format}}.
#' @noRd
.precompute_per_sequence <- function(data, method, params, states) {
  # Per-unit counts add up to the network only when its pairs were summed. An
  # mcml layer combined by a mean, maximum, density, ... (as_tna() records it
  # as params$aggregation) is resampled by bootstrap_network() alone, which
  # combines each resample the same way; every other reader would treat it
  # as summed counts.
  aggregation <- .param_get(params, "aggregation", "sum")
  if (!identical(aggregation, "sum")) {
    stop(errorCondition(sprintf(paste0(
      "This network combines its transitions by method = \"%s\", so its ",
      "weights are not counts; of the resampling verbs only ",
      "bootstrap_network() reads it. Build the mcml with method = \"sum\" ",
      "for the others."), aggregation),
      class = "nestimate_bad_input", call = NULL))
  }
  .declared_count_transform(
    .precompute_per_sequence_counts(data, method, params, states),
    data, params, states)
}


#' Per-unit weights and symmetrisation a network declares in its params
#'
#' A weighted edge list (`params$row_weight`, set by as_tna() for an mcml
#' built with `weight =`) counts each row by its weight, and a network whose
#' weights are (W + t(W)) / 2 of the counts W (`params$symmetrize`, set by
#' as_tna() for an undirected mcml) has each unit's counts symmetrised the
#' same way. Both are linear, so the summed units equal the fit.
#' @noRd
.declared_count_transform <- function(counts, data, params, states) {
  row_weight <- .param_get(params, "row_weight")
  if (!is.null(row_weight)) counts <- counts * data[[row_weight]]
  if (isTRUE(.param_get(params, "symmetrize", FALSE))) {
    n <- length(states)
    transposed <- as.vector(matrix(seq_len(n * n), n, n, byrow = TRUE))
    counts <- (counts + counts[, transposed, drop = FALSE]) / 2
  }
  counts
}


#' Per-unit counts as the estimator counts them, before any declared
#' weighting or symmetrisation (see .precompute_per_sequence())
#' @noRd
.precompute_per_sequence_counts <- function(data, method, params, states) {
  # Determine format (mirrors estimator dispatch)
  format <- .param_get(params, "format", "auto")
  action <- .param_get(params, "action")
  codes <- .param_get(params, "codes")

  # Before the format: a one-hot column may be called "Action".
  if (identical(format, "onehot") || !is.null(codes)) {
    return(.precompute_per_sequence_onehot(data, method, params, states))
  }

  if (format == "auto") {
    format <- .format_from_action(action, data)
  }

  if (format == "long") {
    stop(errorCondition(paste0(
      "Bootstrap fast path requires wide-format data. ",
      "Convert with convert_sequence_format() first."),
      class = "nestimate_bad_input", call = NULL))
  }

  id_col <- .param_get(params, "id") %||% .param_get(params, "id_col")
  cols <- params$cols
  if (isTRUE(attr(data, "windowed"))) {
    return(.precompute_per_sequence_windowed(data, method, params, states))
  }
  .precompute_per_sequence_wide(data, method, cols, id_col, states,
                                begin_state = .param_get(params, "begin_state"),
                                end_state = .param_get(params, "end_state"),
                                weighted = .param_get(params, "weighted", FALSE),
                                concat = .param_get(params, "concat", 1L))
}


#' Pre-compute per-sequence counts from windowed sequences
#'
#' The estimator's own counting on one sequence at a time, so a window means
#' the same in a resample as in the network being resampled. With
#' `params$concat = k`, the estimator merges each run of `k` rows (the last
#' run may be shorter) into one sequence before windowing; such a merged
#' sequence is one resampling unit, counted with the same `concat`.
#' @noRd
.precompute_per_sequence_windowed <- function(data, method, params, states) {
  count <- if (method == "co_occurrence") .count_cooccurrence_wide else
    .count_transitions_wide
  concat <- .wide_resampling_concat(params)
  units <- split(seq_len(nrow(data)), ceiling(seq_len(nrow(data)) / concat))
  rows <- lapply(units, function(ii) {
    mat <- count(data[ii, , drop = FALSE], cols = params$cols,
                 alphabet = states, concat = concat,
                 weighted = .param_get(params, "weighted", FALSE),
                 begin_state = .param_get(params, "begin_state"),
                 end_state = .param_get(params, "end_state"))
    as.vector(t(mat[states, states, drop = FALSE]))
  })
  matrix(unlist(rows), nrow = length(units), ncol = length(states)^2L,
         byrow = TRUE)
}


#' Pre-compute per-sequence counts from one-hot format
#' @noRd
.precompute_per_sequence_onehot <- function(data, method, params, states) {
  codes <- .param_get(params, "codes", states)
  actor <- .param_get(params, "actor")
  window_size <- .param_get(params, "window_size", 1L)
  mode <- .param_get(params, "mode", "non-overlapping")
  wtna_method <- if (method == "co_occurrence") "cooccurrence" else "transition"
  n_states <- length(states)
  nbins <- n_states * n_states

  # One unit per actor, in the order the actors first appear in the rows (not
  # the order of a factor's levels), so the i-th unit of two networks is
  # their i-th actor, as a paired permutation pairs them.
  groups <- if (is.null(actor)) {
    list(data)
  } else {
    key <- if (length(actor) == 1L) as.character(data[[actor]]) else
      as.character(interaction(data[, actor, drop = FALSE], drop = TRUE))
    split(data, factor(key, levels = unique(key)), drop = TRUE)
  }

  rows <- lapply(groups, function(g) {
    mat <- .estimator_wtna_core(
      g, codes = codes, window_size = window_size, mode = mode,
      actor = NULL, wtna_method = wtna_method, type = "frequency"
    )$matrix
    mat <- mat[states, states, drop = FALSE]
    as.vector(t(mat))
  })

  if (length(rows) == 0L) {
    return(matrix(numeric(0), nrow = 0L, ncol = nbins))
  }
  do.call(rbind, rows)
}


#' Pre-compute per-sequence counts from wide format (transition + co-occurrence)
#'
#' Single function handling both consecutive-pair transitions
#' (relative/frequency) and all-column-pair co-occurrences.
#' @noRd
.precompute_per_sequence_wide <- function(data, method, cols, id_col, states,
                                          begin_state = NULL,
                                          end_state = NULL,
                                          weighted = FALSE,
                                          concat = 1L) {
  # The estimator's own sequence preparation, so start/end markers and void
  # markers are placed exactly as in the network being resampled.
  mat <- .prepare_sequence_wide(data, id = id_col, cols = cols,
                                alphabet = states, concat = concat,
                                begin_state = begin_state,
                                end_state = end_state)$matrix
  nc <- ncol(mat)
  nr <- nrow(mat)
  n_states <- length(states)
  nbins <- n_states * n_states

  # Integer-encode the entire matrix once
  int_mat <- matrix(match(mat, states), nrow = nr, ncol = nc)

  result <- if (method %in% c("relative", "frequency")) {
    # Consecutive column pairs: (col[i], col[i+1])
    from_mat <- int_mat[, -nc, drop = FALSE]
    to_mat <- int_mat[, -1L, drop = FALSE]

    row_ids <- rep(seq_len(nr), times = nc - 1L)
    from_vec <- as.vector(from_mat)
    to_vec <- as.vector(to_mat)

    valid <- !is.na(from_vec) & !is.na(to_vec)
    row_ids <- row_ids[valid]
    from_vec <- from_vec[valid]
    to_vec <- to_vec[valid]

    pair_idx <- (from_vec - 1L) * n_states + to_vec
    combined_idx <- (row_ids - 1L) * nbins + pair_idx

    counts <- tabulate(combined_idx, nbins = nr * nbins)
    matrix(as.numeric(counts), nrow = nr, ncol = nbins, byrow = TRUE)

  } else {
    # Co-occurrence: all column pairs (i, j) where i < j
    result <- matrix(0, nrow = nr, ncol = nbins)

    # Loop kept on purpose: it accumulates into one nr x nbins matrix per
    # column pair; an apply over the nc * (nc - 1) / 2 pairs would hold one
    # such matrix per pair before summing them.
    for (i in seq_len(nc - 1L)) {
      col_i <- int_mat[, i]
      for (j in seq(i + 1L, nc)) {
        col_j <- int_mat[, j]
        valid <- !is.na(col_i) & !is.na(col_j)
        fi <- col_i[valid]
        tj <- col_j[valid]
        rows_valid <- which(valid)

        # Bidirectional: forward + reverse
        idx_fwd <- (fi - 1L) * n_states + tj
        idx_rev <- (tj - 1L) * n_states + fi
        combined <- c(
          (rows_valid - 1L) * nbins + idx_fwd,
          (rows_valid - 1L) * nbins + idx_rev
        )

        tab <- tabulate(combined, nbins = nr * nbins)
        result <- result + matrix(tab, nrow = nr, ncol = nbins, byrow = TRUE)
      }
    }

    # Self-pairs are double-counted by bidirectional approach
    diag_indices <- (seq_len(n_states) - 1L) * n_states + seq_len(n_states)
    result[, diag_indices] <- result[, diag_indices] / 2

    result
  }

  # Match the estimator's per-sequence weighting, including the length of
  # concatenated sequences and any start/end markers. Empty sequences
  # contribute zero rather than 0 / 0.
  if (isTRUE(weighted)) {
    seq_lengths <- rowSums(!is.na(mat))
    result <- result / pmax(seq_lengths, 1L)
  }
  result
}


# ---- Association path ----

#' Bootstrap association networks via full estimator calls
#' @noRd
.bootstrap_association <- function(data, estimator, params, states,
                                   scaling, threshold, iter,
                                   level, id_col, include_zeros = FALSE) {
  n <- nrow(data)
  n_states <- length(states)
  nbins <- n_states * n_states

  boot_flat <- vapply(seq_len(iter), function(i) {
    boot_data <- data[sample.int(n, n, replace = TRUE), , drop = FALSE]

    # For multilevel: apply decomposition to bootstrap sample
    if (!is.null(level) && !is.null(id_col) && !estimator$directed) {
      boot_data <- tryCatch( # nocov start
        .decompose_multilevel(boot_data, id_col = id_col, level = level),
        error = function(e) NULL
      )
      if (is.null(boot_data)) return(rep(NA_real_, nbins)) # nocov end
    }

    est <- tryCatch(
      do.call(estimator$fn, c(list(data = boot_data), params)),
      error = function(e) NULL
    )
    if (is.null(est)) return(rep(NA_real_, nbins))

    mat <- est$matrix
    # Align to expected states order
    if (!identical(rownames(mat), states)) {
      common <- intersect(states, rownames(mat))
      if (length(common) < n_states) return(rep(NA_real_, nbins))
      mat <- mat[states, states] # nocov
    }

    if (!is.null(scaling)) { # nocov start
      mat <- .apply_scaling(mat, scaling, include_zeros = include_zeros)
    }
    if (threshold > 0) mat[abs(mat) < threshold] <- 0
    as.vector(mat) # nocov end
  }, numeric(nbins))

  # A replicate that could not be estimated, or that lost a node, is a
  # column of NA left out of the statistics: counted and said, as the other
  # resampling verbs do.
  .warn_failed_resamples(sum(colSums(!is.na(boot_flat)) == 0L), iter,
                         "bootstrap_network()", below_threshold = FALSE)

  t(boot_flat)
}


# ---- Vectorized statistics ----

#' Compute bootstrap statistics from the iter x nbins matrix
#' @noRd
.compute_bootstrap_stats <- function(boot_matrices, original_matrix, states,
                                     directed, iter, ci_level, inference,
                                     consistency_range, edge_threshold,
                                     boundary = "inclusive",
                                     ci_method = "percentile") {
  n_states <- length(states)
  orig_flat <- as.vector(original_matrix)

  # Mean and SD (vectorized)
  weights_mean <- colMeans(boot_matrices, na.rm = TRUE)
  weights_sd <- apply(boot_matrices, 2, sd, na.rm = TRUE)

  # Percentile CIs (vectorized via apply)
  ci_lower <- apply(boot_matrices, 2, quantile,
                    probs = ci_level / 2, na.rm = TRUE)
  ci_upper <- apply(boot_matrices, 2, quantile,
                    probs = 1 - ci_level / 2, na.rm = TRUE)

  # Basic (Davison & Hinkley 1997, eq. 5.6) intervals: reflect the
  # percentile bounds around the observed estimate. Corrects first-order
  # bootstrap bias; can produce bounds outside the weight range when the
  # observed value is near a boundary (documented behavior).
  if (identical(ci_method, "basic")) {
    basic_lower <- 2 * orig_flat - ci_upper
    ci_upper <- 2 * orig_flat - ci_lower
    ci_lower <- basic_lower
  }

  # p-values via vectorized sweep
  valid_rows <- rowSums(is.na(boot_matrices)) == 0
  bm <- boot_matrices[valid_rows, , drop = FALSE]
  n_valid <- nrow(bm)

  if (n_valid < 1) {
    p_values <- rep(1, length(orig_flat))
  } else if (inference == "stability") {
    cr_low <- pmin(orig_flat * consistency_range[1],
                   orig_flat * consistency_range[2])
    cr_high <- pmax(orig_flat * consistency_range[1],
                    orig_flat * consistency_range[2])
    # boundary = "inclusive" (default, tna-compatible): <=, >= count an
    # iteration that lands EXACTLY on the band edge as outside the band.
    # boundary = "strict": <, > count only iterations strictly outside.
    cmp_lo <- if (identical(boundary, "strict")) "<"  else "<="
    cmp_hi <- if (identical(boundary, "strict")) ">"  else ">="
    below <- sweep(bm, 2, cr_low,  cmp_lo)
    above <- sweep(bm, 2, cr_high, cmp_hi)
    p_counts <- colSums(below | above)
    p_values <- (p_counts + 1) / (n_valid + 1)
  } else {
    below_thresh <- sweep(abs(bm), 2, edge_threshold, "<")
    p_counts <- colSums(below_thresh)
    p_values <- (p_counts + 1) / (n_valid + 1)
  }

  # Reshape all to n_states x n_states matrices
  to_mat <- function(x) {
    matrix(x, n_states, n_states, dimnames = list(states, states))
  }

  p_mat <- to_mat(p_values)
  sig_mask <- (p_mat < ci_level) * 1
  sig_mat <- original_matrix * sig_mask

  list(
    mean        = to_mat(weights_mean),
    sd          = to_mat(weights_sd),
    ci_lower    = to_mat(ci_lower),
    ci_upper    = to_mat(ci_upper),
    p_values    = p_mat,
    significant = sig_mat,
    cr_lower    = to_mat(pmin(orig_flat * consistency_range[1],
                              orig_flat * consistency_range[2])),
    cr_upper    = to_mat(pmax(orig_flat * consistency_range[1],
                              orig_flat * consistency_range[2]))
  )
}


#' Build long-format summary data frame from bootstrap stats
#' @noRd
.build_bootstrap_summary <- function(stats, original_matrix, states, directed,
                                     ci_level, inference) {
  n <- length(states)
  dt <- data.table::data.table(
    from     = rep(states, each = n),
    to       = rep(states, times = n),
    weight   = as.vector(t(original_matrix)),
    mean     = as.vector(t(stats$mean)),
    sd       = as.vector(t(stats$sd)),
    p_value  = as.vector(t(stats$p_values)),
    sig      = as.vector(t(stats$p_values)) < ci_level,
    ci_lower = as.vector(t(stats$ci_lower)),
    ci_upper = as.vector(t(stats$ci_upper))
  )
  if (inference == "stability") {
    dt[, cr_lower := as.vector(t(stats$cr_lower))]
    dt[, cr_upper := as.vector(t(stats$cr_upper))]
  }

  # Filter: keep only non-zero original edges (including self-loops)
  if (directed) {
    dt <- dt[weight != 0]
  } else {
    dt <- dt[weight != 0 & from <= to]
  }

  as.data.frame(dt)
}


# ---- Print helpers (shared with print.net_certainty) ----

# sprintf("%-20s") pads by bytes, so a label holding the multibyte arrow came
# out short; these pad by display width, and widen the column to the longest
# label so a long state name does not push the numbers out of line.
.edge_label_width <- function(labels, min_width = 20L) {
  max(min_width, nchar(labels, type = "width"))
}

.pad_label <- function(labels, width) {
  paste0(labels, strrep(" ", pmax(0L, width - nchar(labels, type = "width"))))
}

# Header of the top-edges table: the interval is labelled with the level the
# intervals were computed at, not a fixed 95%.
.cat_edge_table_header <- function(width, ci_pct) {
  cat(sprintf("  %s   Mean     %-6s          p\n",
              .pad_label("Edge", width), paste(ci_pct, "CI")))
  cat(sprintf("  %s\n", strrep("-", width + 27L)))
}


# ---- S3 Methods ----

#' @rdname bootstrap_network
#' @export
print.net_bootstrap <- function(x, ...) {
  method_labels <- c(
    relative      = "Transition Network (relative)",
    frequency     = "Transition Network (frequency)",
    co_occurrence = "Co-occurrence Network",
    glasso        = "Partial Correlation (EBICglasso)",
    pcor          = "Partial Correlation",
    cor           = "Correlation Network",
    attention     = "Attention Network",
    wtna          = "Window TNA"
  )
  lbl_raw   <- method_labels[x$method]
  label     <- if (is.na(lbl_raw)) sprintf("Network (%s)", x$method) else unname(lbl_raw)
  dir_label <- if (x$original$directed) "directed" else "undirected"
  ci_pct    <- sprintf("%d%%", round((1 - x$ci_level) * 100))
  n_orig    <- x$original$n_edges
  n_sig     <- x$model$n_edges
  n_nonsig  <- n_orig - n_sig

  # Top significant edges first
  s <- x$summary
  if (!is.null(s) && nrow(s) > 0L) {
    sig_s <- s[s$sig, , drop = FALSE]
    if (nrow(sig_s) > 0L) {
      sig_s <- sig_s[order(abs(sig_s$mean), decreasing = TRUE), , drop = FALSE]
      top   <- head(sig_s, 5L)
      lbl <- if (!is.null(top$from) && !is.null(top$to)) {
        paste0(top$from, " \u2192 ", top$to)
      } else {
        as.character(top$edge)
      }
      width <- .edge_label_width(lbl)
      .cat_edge_table_header(width, ci_pct)
      stars <- ifelse(top$p_value < 0.001, "***",
                      ifelse(top$p_value < 0.01, "** ", "*  "))
      cat(sprintf("  %s  %6.3f  [%5.3f, %5.3f]  %s\n",
                  .pad_label(lbl, width), top$mean, top$ci_lower,
                  top$ci_upper, stars),
          sep = "")
      if (nrow(sig_s) > 5L)
        cat(sprintf("  ... and %d more significant edges\n", nrow(sig_s) - 5L))
      cat("\n")
    }
  }

  cat(sprintf("Bootstrap Network  [%s | %s]\n", label, dir_label))
  cat(sprintf("  Iterations : %d  |  Nodes : %d\n", x$iter, x$original$n_nodes))
  cat(sprintf("  Edges      : %d significant / %d total\n", n_sig, n_orig))
  if (!is.null(x$equal_actors)) {
    cat(sprintf("  Equal actors: %d per resample in every group\n",
                x$equal_actors$n_actors))
  }
  cat(sprintf("  CI         : %s  |  Inference: %s", ci_pct, x$inference))
  if (x$inference == "stability") {
    cat(sprintf("  |  CR [%.2f, %.2f]", x$consistency_range[1L], x$consistency_range[2L]))
  } else {
    cat(sprintf("  |  Threshold: %g", x$edge_threshold))
  }
  cat("\n")
  if (!is.null(x$clustering)) {
    cl <- x$clustering
    if (length(x$actor) == 1L) {
      cat(sprintf("  Actor      : %s (%d actors)\n", x$actor, cl$n_actors))
    } else {
      cat(sprintf(paste0("  Actor      : %s (nested); resampled: %s ",
                         "(%d actors, outermost level)\n"),
                  paste(x$actor, collapse = " > "), x$actor[[1L]],
                  cl$n_actors))
    }
    cat(sprintf("  Nesting    : %s  |  Design effect (edges) = %.2f\n",
                .format_icc(cl$icc, cl$icc_ci_lower, cl$icc_ci_upper,
                            cl$n_sequences, cl$n_actors),
                cl$deff_edges))
  }

  invisible(x)
}


#' @rdname bootstrap_network
#' @export
summary.net_bootstrap <- function(object, ...) {
  object$summary
}

#' @rdname bootstrap_network
#' @export
print.net_bootstrap_group <- function(x, ...) {
  grp_names <- names(x)
  iter      <- x[[1L]]$iter
  ci_pct    <- sprintf("%d%%", round((1 - x[[1L]]$ci_level) * 100))

  # Per-group edge counts
  grp_stats <- vapply(grp_names, function(nm) {
    b <- x[[nm]]
    c(total = b$original$n_edges, sig = b$model$n_edges)
  }, numeric(2L))

  # Helper: make edge keys "from->to" from a summary df
  .edge_keys <- function(s) {
    if (is.null(s) || nrow(s) == 0L) return(character(0L))
    idx <- which(s$sig)
    if (length(idx) == 0L) return(character(0L))
    paste0(s$from[idx], "\u2192", s$to[idx])
  }

  # Shared significant edges (present in all groups)
  sig_keys  <- lapply(grp_names, function(nm) .edge_keys(x[[nm]]$summary))
  shared    <- Reduce(intersect, sig_keys)

  # Detect disjoint state spaces (e.g. mcml: macro carries cluster
  # names, each within-cluster carries different code names). When the
  # union of every group's FULL edge set has empty pairwise overlap,
  # the "shared edges" metric is meaningless -- suppress its line.
  full_keys <- lapply(grp_names, function(nm) {
    s <- x[[nm]]$summary
    if (is.null(s) || nrow(s) == 0L) character(0L)
    else paste0(s$from, "->", s$to)
  })
  has_shared_space <- length(Reduce(intersect, full_keys)) > 0L

  if (!is.null(x[[1L]]$equal_actors)) {
    cat(sprintf("Equal actors: every group resampled with %d actors\n\n",
                x[[1L]]$equal_actors$n_actors))
  }

  # Top shared edges table first
  if (length(shared) > 0L) {
    .mean_for_key <- function(nm, key) {
      s <- x[[nm]]$summary
      parts <- strsplit(key, "\u2192", fixed = TRUE)[[1L]]
      idx <- which(s$from == parts[1L] & s$to == parts[2L])
      if (length(idx) == 0L) NA_real_ else s$mean[idx[1L]]
    }
    shared_max <- vapply(shared, function(k) {
      max(abs(vapply(grp_names, .mean_for_key, numeric(1L), key = k)), na.rm = TRUE)
    }, numeric(1L))
    top_shared <- shared[order(shared_max, decreasing = TRUE)][seq_len(min(5L, length(shared)))]
    hdr <- paste(sprintf("%-8s", grp_names), collapse = "  ")
    width <- .edge_label_width(top_shared, min_width = 22L)
    cat(sprintf("  %s  %s\n", .pad_label("Edge", width), hdr))
    cat(sprintf("  %s\n", strrep("-", width + 2L + 10L * length(grp_names))))
    vals_str <- vapply(top_shared, function(k) {
      grp_vals <- vapply(grp_names, .mean_for_key, numeric(1L), key = k)
      paste(sprintf("%-8.3f", grp_vals), collapse = "  ")
    }, character(1L))
    cat(sprintf("  %s  %s\n", .pad_label(top_shared, width), vals_str),
        sep = "")
    if (length(shared) > 5L)
      cat(sprintf("  ... and %d more shared significant edges\n", length(shared) - 5L))
    cat("\n")
  }

  # bayes_certainty() on a group returns this class too; it draws nothing, so it
  # has a prior where a bootstrap has a number of iterations.
  is_certainty <- inherits(x, "net_certainty_group")
  if (is_certainty) {
    cat(sprintf("Grouped Certainty  [%d groups | Dirichlet(%.2f) prior | %s CI]\n",
                length(grp_names), x[[1L]]$prior, ci_pct))
  } else {
    cat(sprintf("Grouped Bootstrap  [%d groups | %d iterations | %s CI]\n",
                length(grp_names), iter, ci_pct))
  }
  sig_word <- if (is_certainty) "certain" else "sig"
  group_lines <- vapply(grp_names, function(nm) {
    cl <- x[[nm]]$clustering
    paste0(
      sprintf("  %-20s  %d %s / %d total",
              nm, grp_stats["sig", nm], sig_word, grp_stats["total", nm]),
      if (!is.null(cl)) {
        sprintf("  |  %s: %d actors, ICC %.3f, design effect %.2f",
                x[[nm]]$actor[[1L]], cl$n_actors, cl$icc, cl$deff_edges)
      },
      "\n")
  }, character(1L))
  cat(group_lines, sep = "")
  if (has_shared_space) {
    cat(sprintf("  Shared (all groups)   %d edges\n", length(shared)))
  }

  invisible(x)
}

#' @rdname bootstrap_network
#' @export
summary.net_bootstrap_group <- function(object, ...) {
  attr(object, "summary") %||% .bootstrap_group_table(object)
}

# The edge tables of a grouped bootstrap stacked into one, with a `group`
# column first.
#' @noRd
.bootstrap_group_table <- function(object) {
  do.call(rbind, lapply(names(object), function(nm) {
    df       <- object[[nm]]$summary
    df$group <- rep(nm, nrow(df))
    df[c("group", setdiff(names(df), "group"))]
  }))
}


#' @rdname bootstrap_network
#' @export
print.wtna_boot_mixed <- function(x, ...) {
  cat("Mixed Window TNA Bootstrap\n")
  cat("-- Transition --\n")
  print(x$transition)
  cat("-- Co-occurrence --\n")
  print(x$cooccurrence)
  invisible(x)
}


#' @rdname bootstrap_network
#' @export
summary.wtna_boot_mixed <- function(object, ...) {
  list(
    transition   = summary(object$transition),
    cooccurrence = summary(object$cooccurrence)
  )
}


# ---- Latency networks ----

# Sequences an edge's replies must come from before its stability is judged:
# with all its replies in one sequence, every resample that holds the edge
# gives it the same mean, so its resampled weights cannot vary.
.LATENCY_MIN_SEQUENCES <- 5L

#' Resample a latency network
#'
#' Sequences are resampled with replacement and every edge's weight is
#' recomputed from the replies of the drawn sequences, as the estimator
#' computes it: each reply weighs `1 - (1 - floor) * min(t / cap, 1)`, and a
#' pair's replies are averaged (or summed). A percentile cap that the network
#' resolved from its own replies is resolved again in every resample; a cap
#' in seconds, or one pooled over the groups of a grouped build, is held at
#' its value.
#' @param x A latency `netobject`.
#' @return List with `weights` (iter x n^2, column-major, after the network's
#'   scaling and threshold), `scores` (iter x n^2 mean speed scores
#'   `(w - floor) / (1 - floor)`, NA where a resample holds no reply on the
#'   edge; NULL for `aggregate = "sum"`), `n_sequences` (n^2: the sequences
#'   with a reply on each edge) and `cap` (`"resolved"` or `"held"`).
#' @noRd
.bootstrap_latency <- function(x, iter) {
  params <- x$params
  floor <- params$latency_floor
  aggregate <- params$latency_aggregate %||% "mean"
  states <- rownames(x$weights)
  k <- length(states)
  times <- x$latency_time
  times <- as.matrix(times[startsWith(names(times), .LATENCY_TIME_PREFIX)])
  pairs <- .latency_reply_pairs(x$data, times, alphabet = states)$pairs
  changed <- pairs$from != pairs$to
  cell <- (pairs$to - 1L) * k + pairs$from
  percentile <- is.numeric(params$latency_cap)
  if (percentile && !identical(params$latency_scope %||% "global", "global")) {
    stop(errorCondition(paste0(
      "bootstrap_network() resamples latency networks with one cap for all ",
      "replies; per-unit caps (latency_scope = \"", params$latency_scope,
      "\") are not resampled. Build the network with latency_scope = ",
      "\"global\" or a cap in seconds."),
      class = c("nestimate_latency_resampling", "nestimate_bad_input"),
      call = NULL))
  }
  # a cap the network resolved from its own replies is resolved again; one
  # pooled over the groups of a grouped build belongs to all the groups
  own_cap <- percentile && any(changed) && isTRUE(all.equal(
    stats::quantile(pairs$latency[changed], params$latency_cap,
                    names = FALSE, type = 7),
    x$latency_cap_seconds))
  include_zeros <- .scaling_includes_zeros("latency")
  rows_by_sequence <- split(seq_len(nrow(pairs)), pairs$row)
  n_seq <- nrow(x$data)
  replicate_once <- function() {
    drawn <- sample.int(n_seq, n_seq, replace = TRUE)
    rows <- unlist(rows_by_sequence[as.character(drawn)], use.names = FALSE)
    cap <- if (own_cap && any(changed[rows])) {
      stats::quantile(pairs$latency[rows][changed[rows]], params$latency_cap,
                      names = FALSE, type = 7)
    } else x$latency_cap_seconds
    # a resample whose replies are mostly instant resolves a cap of 0, which
    # build_network() refuses too: no reply speed can be scored against it
    if (!(cap > 0)) {
      stop(errorCondition(sprintf(paste0(
        "bootstrap_network(): a resample's %s percentile of the reply ",
        "latencies is 0 seconds, so its replies cannot be weighted. Build the ",
        "network with the cap in seconds (e.g. latency_cap = \"%gs\") to ",
        "resample it."), format(params$latency_cap),
        signif(x$latency_cap_seconds, 3)),
        class = c("nestimate_latency_zero_cap", "nestimate_bad_input"),
        call = NULL))
    }
    w <- 1 - (1 - floor) * pmin(pairs$latency[rows] / cap, 1)
    total <- numeric(k * k)
    sums <- rowsum(w, cell[rows], reorder = FALSE)
    total[as.integer(rownames(sums))] <- sums[, 1L]
    count <- tabulate(cell[rows], k * k)
    mean_w <- ifelse(count > 0, total / pmax(count, 1L), 0)
    mat <- matrix(if (identical(aggregate, "mean")) mean_w else total, k, k)
    c(.finish_replicate(mat, FALSE, x$scaling, include_zeros, x$threshold),
      ifelse(count > 0, (mean_w - floor) / (1 - floor), NA_real_))
  }
  draws <- t(vapply(seq_len(iter), function(i) replicate_once(),
                    numeric(2L * k * k)))
  first <- seq_len(k * k)
  list(weights = draws[, first, drop = FALSE],
       scores = if (identical(aggregate, "mean")) draws[, k * k + first, drop = FALSE],
       n_sequences = tabulate(cell[!duplicated(paste(cell, pairs$row))], k * k),
       cap = if (own_cap) "resolved" else "held")
}

#' The stability test of a mean latency network, on the speed score
#'
#' A mean reply weight lies in `[floor, 1]`, so a band around the weight
#' passes almost every edge. The test is run on the speed score
#' `(w - floor) / (1 - floor)`, which runs from 0 (every reply at or past the
#' cap) to 1 (every reply instant): an edge passes when its resampled score
#' stays inside `consistency_range` times the observed score. A resample that
#' holds no reply on the edge counts as outside. An edge whose replies come
#' from fewer than `.LATENCY_MIN_SEQUENCES` sequences gets a p-value of 1.
#' @return The `stats` list with `p_values`, `significant`, `cr_lower` and
#'   `cr_upper` replaced, `cv` (the coefficient of variation of the
#'   resampled scores) and `n_sequences` added.
#' @noRd
.latency_stability <- function(stats, boot, original, floor, consistency_range,
                               boundary, ci_level) {
  k <- nrow(original)
  observed <- (as.vector(original) - floor) / (1 - floor)
  lo <- pmin(observed * consistency_range[1], observed * consistency_range[2])
  hi <- pmax(observed * consistency_range[1], observed * consistency_range[2])
  scores <- boot$scores
  low <- if (identical(boundary, "strict")) sweep(scores, 2, lo, "<") else
    sweep(scores, 2, lo, "<=")
  high <- if (identical(boundary, "strict")) sweep(scores, 2, hi, ">") else
    sweep(scores, 2, hi, ">=")
  outside <- colSums(low | high | is.na(scores))
  p <- (outside + 1) / (nrow(scores) + 1)
  p[boot$n_sequences < .LATENCY_MIN_SEQUENCES] <- 1
  m <- colMeans(scores, na.rm = TRUE)
  s <- apply(scores, 2, stats::sd, na.rm = TRUE)
  cv <- ifelse(m > 0, s / m, Inf)
  cv[boot$n_sequences == 0L] <- NA_real_
  as_mat <- function(v) matrix(v, k, k, dimnames = dimnames(original))
  stats$p_values <- as_mat(p)
  stats$significant <- original * (stats$p_values < ci_level)
  stats$cr_lower <- as_mat(floor + (1 - floor) * lo)
  stats$cr_upper <- as_mat(floor + (1 - floor) * hi)
  stats$cv <- as_mat(cv)
  stats$n_sequences <- as_mat(boot$n_sequences)
  stats
}


#' The note that the latency bootstrap is experimental
#' @noRd
.latency_experimental_message <- function() {
  cond <- simpleMessage(paste0(
    "The latency bootstrap is experimental: tested in simulation, it ",
    "showed promising results, but it has not yet been tested widely on ",
    "real-life datasets.\n"))
  class(cond) <- c("nestimate_experimental", class(cond))
  message(cond)
}
