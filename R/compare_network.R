# ---- Network comparison (descriptive, no inference) ----
#
# Mirrors `tna::compare()` exactly: same scaling menu, edge-level metrics,
# summary metrics (weight deviations, correlations, dissimilarities,
# similarities, pattern agreements), network metrics (via summary.netobject
# from R/summary_network.R), and optional centrality differences.
#
# All metrics are descriptive. Inferential comparisons (NCT, permutation
# tests, sequence comparisons) live in their own files.

#' Compare two networks descriptively
#'
#' @description
#' `compare_model()` compares two networks or two weight matrices edge by edge.
#' It returns a battery of descriptive agreement measures across five families:
#' weight deviations, correlations, dissimilarities, similarities, and pattern
#' agreements, as defined in the Measures section. It also places both
#' networks' metrics side by side and, when requested, compares their
#' centralities.
#'
#' These measures describe how alike two estimated networks are, not whether
#' their difference exceeds sampling variation. For formal testing, use
#' [permutation()] on two transition networks or [nct()] on the observations of
#' two groups. To compare several networks at once with tidy tables and
#' single-view plots, use [compare_networks()].
#'
#' @details
#' Agreement measures, scalings, and edge metrics match `tna::compare()`
#' (version 1.5.4 and later) numerically. The distance correlation is that of
#' Szekely, Rizzo and Bakirov (2007), `NA` when one network is constant, and
#' the RV coefficient that of Robert and Escoufier (1976).
#'
#' Directionality comes from each network's own directed setting. A rebuilt
#' `tna` model uses the directed setting of its resulting network. Matrices,
#' and `cograph` networks without a directed setting, are treated as directed
#' if asymmetric and as undirected if symmetric, after their rows and columns
#' are matched by node name.
#'
#' @section Measures:
#' The names below are those in the `metric` column of `summary_metrics`. Every
#' measure uses all cells of the two weight matrices after `scaling`, including
#' self-loops and edges with weight `0`. An undirected edge between two nodes
#' fills two cells and counts twice.
#'
#' When both inputs list the nodes in the same order, exchanging `x` and `y`
#' changes only `Rel. Mean Abs. Diff.` and `CV Ratio`. The four correlations
#' are `NA` when all weights of one network are equal.
#'
#' **Weight deviations** summarize the typical and extreme sizes of
#' edge-by-edge differences between the two inputs, except for `CV Ratio`,
#' which compares their spread. The first four keep the scale of the weights,
#' so large values can reflect either large discrepancies or generally large
#' weights. The last two are ratios without a unit.
#'
#' * `Mean Abs. Diff.`: The arithmetic average of the absolute edge
#'   differences, in the units of the weights, starting at `0` for identical
#'   weights. Larger values indicate greater average discrepancy, and it can be
#'   pulled upward by a few large edge differences.
#' * `Median Abs. Diff.`: The middle value of the absolute edge differences, in
#'   the units of the weights, starting at `0` for identical weights. It
#'   reflects the typical edge difference without being heavily shifted by a
#'   few extreme edges, so a small value does not rule out large differences.
#'   It is also `0` for different networks when more than half of the cells are
#'   equal, which is common when most edges are absent from both.
#' * `RMS Diff.`: The square root of the mean squared edge difference, in the
#'   units of the weights, starting at `0` for identical weights. Because
#'   squaring magnifies large gaps, it penalizes isolated large discrepancies
#'   more than `Mean Abs. Diff.` does.
#' * `Max Abs. Diff.`: The largest absolute difference among all compared
#'   edges, in the units of the weights, starting at `0` for identical weights.
#'   It marks the worst-case gap, so it should not be read as how far most
#'   edges are apart.
#' * `Rel. Mean Abs. Diff.`: The mean absolute edge difference divided by the
#'   mean absolute weight of `y`, starting at `0` for identical weights (`NA`
#'   when all weights of `y` are zero). A value of `0.2` means that the edges
#'   differ on average by 20% of the average weight in `y`. It can exceed `1`,
#'   and it changes when `x` and `y` are exchanged because `y` anchors the
#'   denominator.
#' * `CV Ratio`: The coefficient of variation of the weights in `x` divided by
#'   that of the weights in `y`, where the coefficient of variation is the
#'   standard deviation divided by the mean. Values above `1` mean that the
#'   weights of `x` vary more relative to their mean, and exchanging `x` and
#'   `y` gives the reciprocal. It compares relative spread rather than
#'   edge-by-edge agreement, so a ratio near `1` does not mean the two networks
#'   have the same edges. With negative weights a mean can be close to zero or
#'   negative, and the ratio is then hard to interpret. It is `NA` when the
#'   mean of `x` is zero or all weights of `y` are equal.
#'
#' **Correlations** measure whether the edges that are strong in one network
#' are also strong in the other. They do not depend on the size of the weights:
#' two networks can correlate at 1 while every edge is twice as strong in one
#' of them.
#'
#' **Pearson.** The linear correlation between the edge weights of the two
#' networks, from -1 to 1. A few very strong edges can largely determine it.
#'
#' **Spearman.** The correlation between the ranks of the edge weights, from -1
#' to 1. It is high when the edges have a similar order of strength in both
#' networks, and it is less affected by a few very strong edges than Pearson.
#'
#' **Kendall.** The share of pairs of edges that have the same order in both
#' networks minus the share that have the opposite order, with a correction for
#' ties, from -1 to 1. It is usually smaller than Spearman for the same
#' networks, so the two should not be compared with each other.
#'
#' **Distance.** The distance correlation (Sz\enc{é}{e}kely et al., 2007), from
#' 0 to 1. It also detects relations that are not linear. It has no sign, so a
#' high value does not show whether strong edges in one network are strong or
#' weak in the other.
#'
#' **Dissimilarities** express how far apart the two networks are, so higher
#' numbers mean less alike and `0` means identical weights. `Bray-Curtis` is a
#' proportion. The other four depend on the size of the network, which makes
#' them hard to compare across networks with different numbers of nodes.
#'
#' * `Euclidean`: The straight-line distance between the two sets of edge
#'   weights, which is the square root of the sum of the squared edge
#'   differences, in the units of the weights. Larger values indicate greater
#'   separation, and it grows with the number of nodes even when the average
#'   difference per edge stays constant.
#' * `Manhattan`: The sum of the absolute differences across all edges, in the
#'   units of the weights. It adds the differences without squaring them, and
#'   it cannot be compared directly across networks with different numbers of
#'   nodes.
#' * `Canberra`: The sum of the relative differences of the edges, where each
#'   absolute difference is divided by the sum of the two absolute weights.
#'   Each edge contributes between `0` and `1`, and an edge that is present in
#'   only one network contributes `1` whatever its weight. Edges absent from
#'   both networks contribute nothing, so the largest possible value is the
#'   number of edges present in at least one network. It weights small edges as
#'   strongly as large ones, so tiny differences on near-zero edges can inflate
#'   it even when major edges agree.
#' * `Bray-Curtis`: The sum of the absolute edge differences divided by the sum
#'   of all absolute weights in both networks, from `0` to `1` (`NA` when all
#'   weights in both networks are zero). Values near `0` indicate close
#'   agreement, and `1` means that no edge has weights of the same sign in both
#'   networks. It is not a true metric distance because it can violate the
#'   triangle inequality.
#' * `Frobenius`: The `Euclidean` value divided by the square root of half the
#'   number of nodes, `sqrt(n / 2)`, in the units of the weights. Lower values
#'   indicate closer agreement. Because of this division, it should not be read
#'   as an unscaled Frobenius distance, and it still grows with the number of
#'   nodes when the average difference per edge stays constant.
#'
#' **Similarities** measure how much weight or structure the two networks
#' share, where higher values indicate closer alignment and `1` is the maximum.
#' Zero or missing values can arise whenever one or both networks have no
#' non-zero weight. `Jaccard`, `Dice` and `Overlap` use absolute weights, so
#' they do not distinguish positive from negative edges.
#'
#' * `Cosine`: The cosine of the angle between the two sets of edge weights,
#'   from `-1` to `1` (`NA` when all weights of either network are zero). It is
#'   `1` when the weights of one network are a positive multiple of those of
#'   the other, so it ignores overall differences in magnitude. Negative values
#'   indicate opposite signs and can occur only with negative weights. Without
#'   negative weights it runs from `0` to `1`, and `0` means that the networks
#'   have no edge in common.
#' * `Jaccard`: The weight that the two networks share divided by the weight
#'   that they cover together, from `0` to `1` (`NA` when all weights in both
#'   networks are zero). The shared weight of an edge is the smaller of its two
#'   absolute weights, and the covered weight is the larger. It falls below `1`
#'   when the same edges are present with different weights, so it is not the
#'   proportion of edges in common.
#' * `Dice`: Twice the weight that the two networks share divided by the sum of
#'   all absolute weights in both networks, from `0` to `1` (`NA` when all
#'   weights in both networks are zero). It behaves like `Jaccard` but gives
#'   more weight to the shared part, so it is never lower than `Jaccard` on the
#'   same pair, and the two should not be compared with each other.
#' * `Overlap`: The weight that the two networks share divided by the total
#'   absolute weight of the network with the smaller total, from `0` to `1`
#'   (`NA` when all weights of either network are zero). A value of `1` means
#'   that no edge of the network with the smaller total is stronger than the
#'   same edge in the other network. A high score can therefore occur even when
#'   the other network has many extra edges.
#' * `RV`: The RV coefficient of Robert and Escoufier (1976), from `0` to `1`,
#'   which compares the two networks by how similar their nodes are to one
#'   another in their outgoing weights. Values closer to `1` indicate that the
#'   same nodes resemble each other in both networks. It does not show that the
#'   edges are the same, because it is also `1` when all weights of one network
#'   are shifted by a constant, multiplied or reversed in sign. It is `NA` when
#'   all nodes of a network have the same outgoing weights.
#'
#' **Pattern agreements** check whether the weights have the same local order
#' or the same sign in the two networks. They summarize qualitative consistency
#' rather than how large the weights are. Their category in `summary_metrics`
#' is `Pattern Similarities`.
#'
#' * `Rank Agreement`: The proportion of comparisons between neighboring rows
#'   of the weight matrix that have the same result in both networks, from `0`
#'   to `1` (`NA` when there is only one node). For each target node, the
#'   weight from one source node is compared with the weight from the next
#'   source node. The two networks agree when both weights rise, both fall or
#'   both stay equal. It does not compare the ranks of all edges, and its value
#'   depends on the order of the nodes in `x`.
#' * `Sign Agreement`: The proportion of edges whose weights are both positive,
#'   both negative or both zero in the two networks, from `0` to `1`. Values
#'   near `1` indicate consistent signs across edges. Edges absent from both
#'   networks count as agreement, so networks with few edges can score high
#'   without sharing any edge. Without negative weights it only shows whether
#'   the same edges are present.
#'
#' @param x The first network to compare, or a group of networks whose members
#'   `i` and `j` are compared. A model from the `tna` package is rebuilt as a
#'   network from its own sequences before comparison; see [as_netobject()]. For
#'   `print()` and `plot()`, supply the comparison result returned by
#'   `compare_model()`.
#' @param ... Extra arguments are not used.
#' @param y The second network, in any form accepted for a single network; not
#'   used for a group input. Both inputs must share the same nodes and have no
#'   missing weights. Named inputs align by node name, so node order may differ,
#'   whereas mismatched, missing, empty, or duplicate names stop execution. An
#'   unnamed matrix matches the other input by position and adopts its node
#'   names; if neither input has names, nodes are labeled `V1`, `V2`, and so on.
#' @param scaling The rescaling applied to each weight matrix before
#'   comparison, defaulting to `"none"`. Scalings that produce negative weights,
#'   such as `"zscore"` and `"robust"`, work with `network = TRUE`, and their
#'   side-by-side distances use absolute weights.
#'   * `"none"`: Leaves weights unchanged.
#'   * `"minmax"`: Applies `(w - min) / (max - min)` to map weights to `[0, 1]`,
#'     leaving a constant matrix unchanged.
#'   * `"max"`: Divides by `max(|w|)` to keep signs, leaving an all-zero matrix
#'     unchanged.
#'   * `"rank"`: Converts values to average ranks and maps them to `[0, 1]` by
#'     min-max scaling; a constant matrix keeps equal ranks.
#'   * `"zscore"`: Computes `(w - mean(w)) / sd(w)`, only centering a constant
#'     matrix.
#'   * `"robust"`: Computes `(w - median(w)) / mad(w)` for lower outlier
#'     sensitivity, only centering when the median absolute deviation is zero.
#'   * `"log"`: Computes `log(w)` and requires weights strictly above `0`; values
#'     at or below `0` stop execution, so use `"log1p"` when zeros are present.
#'   * `"log1p"`: Computes `log(1 + w)` for values greater than `-1`; values at
#'     or below `-1` stop execution.
#'   * `"softmax"`: Applies a numerically stable softmax across all cells.
#'   * `"quantile"`: Replaces cell values with their empirical cumulative
#'     distribution.
#'   * `"frobenius"`: Divides the matrix by its Frobenius norm
#'     `sqrt(sum(w_ij^2))`.
#'   * `"row"`: Divides each row by the sum of its absolute values so
#'     non-negative rows sum to `1`, leaving zero-sum rows unchanged.
#' @param measures Centrality measures to compare, defaulting to `character(0)`
#'   (none). Supply names accepted by [net_centrality()]: `"OutStrength"`,
#'   `"InStrength"`, `"ClosenessIn"`, `"ClosenessOut"`, `"Closeness"`,
#'   `"Betweenness"`, `"BetweennessRSP"`, `"Diffusion"`, and `"Clustering"`
#'   (`"InCloseness"` and `"OutCloseness"` map to `"ClosenessIn"` and
#'   `"ClosenessOut"`). Unrecognized names are dropped with a warning, and
#'   centralities run on the scaled matrices as directed networks without
#'   self-loops.
#' @param network Controls whether side-by-side network metrics are added to
#'   the output, defaulting to `TRUE`.
#' @param i,j Indices or names of the two group members to compare when `x` is
#'   a group object, defaulting to `1` and `2`. The two must refer to different
#'   existing members.
#' @param type The plot view drawn by `plot()`.
#'   * `"scatter"` (default): Plots `y` weights against `x` weights with a dashed
#'     identity line, an OLS fit with a 95% band, and Pearson, Spearman, and
#'     Kendall correlations.
#'   * `"heatmap"`: Draws `x - y` on a diverging scale with blue where `x` is
#'     larger, red where `y` is larger, and white where they agree.
#'   * `"diff_hist"`: Shows a histogram of `|x - y|` with a density curve, a cell
#'     rug, and lines at the mean and median.
#'   * `"weight_dist"`: Overlays the distributions of `|x|` and `|y|`.
#'   * `"all"`: Arranges all four views in a 2 by 2 grid.
#' @param combined Controls whether `type = "all"` returns one 2 by 2 layout
#'   (default `TRUE`, which needs `gridExtra`) or a named list of separate plots
#'   (`FALSE`). Ignored for other `type` values.
#' @return
#' A comparison object containing descriptive summaries and aligned matrices.
#' Printing it displays summary metrics, side-by-side network metrics when
#' present, and non-empty centrality correlations, returning the object
#' invisibly. Plotting returns a plot object, or for `type = "all"` draws the 2
#' by 2 grid and returns it invisibly (or returns the four plots invisibly as a
#' named list when `combined = FALSE`).
#'
#' * `matrices`: Aligned, scaled weight matrices for `x` and `y`.
#' * `difference_matrix`: Scaled `x` minus scaled `y`.
#' * `edge_metrics`: Data frame with one row per cell (`source`, `target`,
#'   including self-loops) and columns `weight_x`, `weight_y`, `raw_difference`
#'   (`x - y`), `absolute_difference` (`|x - y|`), `squared_difference`,
#'   `relative_difference` (`|x - y| / (x + y)`), `similarity_strength_index`
#'   (`x / y`), `difference_index` (`(x - y) / y`), `rank_difference`
#'   (`|rank(x) - rank(y)|` with averaged ties within each matrix),
#'   `percentile_difference` (absolute difference in empirical percentiles),
#'   `logarithmic_ratio` (`log(1 + x) - log(1 + y)`, `NA` for weights at or
#'   below `-1`), `standardized_weight_x`, `standardized_weight_y` (centered
#'   and scaled by each matrix's standard deviation, `NA` for constant
#'   matrices), and `standardized_score_inflation` (their ratio). Unlike
#'   `rank_diff` and `percentile_diff` in [compare_networks()], rank and
#'   percentile differences here are absolute; ratios with a zero denominator
#'   are `NA`.
#' * `summary_metrics`: Data frame of 22 agreement measures with columns
#'   `category`, `metric`, and `value`.
#' * `network_metrics`: When `network = TRUE`, a data frame with columns
#'   `metric`, `x`, and `y` holding one row per network metric.
#' * `centrality_differences`, `centrality_correlations`: When `measures` is
#'   non-empty (empty data frames if no names are valid), tables of node-level
#'   values (`state`, `centrality`, `x`, `y`, `difference`) and per-measure
#'   correlations.
#' @references
#' Szekely, G. J., Rizzo, M. L., & Bakirov, N. K. (2007). Measuring and testing
#' dependence by correlation of distances. _The Annals of Statistics_, 35(6),
#' 2769-2794. \doi{10.1214/009053607000000505}
#'
#' Robert, P., & Escoufier, Y. (1976). A unifying tool for linear multivariate
#' statistical methods: The RV-coefficient. _Journal of the Royal Statistical
#' Society, Series C (Applied Statistics)_, 25(3), 257-265.
#' \doi{10.2307/2347233}
#' @examples
#' nets <- build_network(group_regulation_long, method = "relative",
#'                       actor = "Actor", action = "Action", time = "Time",
#'                       group = "Achiever")
#' compare_model(nets)
#' @export
compare_model <- function(x, ...) UseMethod("compare_model")

#' @rdname compare_model
#' @export
compare_model.default <- function(x, ...) {
  # a tna model, a group_tna or a bare cograph_network: convert, dispatch again
  if (.is_foreign_network(x)) {
    return(compare_model(.native_network(x, "compare_model()"), ...))
  }
  stop(errorCondition(
    paste0("`compare_model()` expects a netobject, cograph_network, ",
           "netobject_group or numeric matrix. Got: ",
           paste(class(x), collapse = ", "), "."),
    class = "nestimate_bad_input", call = NULL))
}

#' @rdname compare_model
#' @export
compare_model.netobject <- function(x, y, scaling = "none", measures = character(0),
                              network = TRUE, ...) {
  .compare_pair(x, y, scaling, measures, network)
}

#' @rdname compare_model
#' @export
compare_model.cograph_network <- function(x, y, scaling = "none",
                                    measures = character(0), network = TRUE,
                                    ...) {
  .compare_pair(x, y, scaling, measures, network)
}

#' @rdname compare_model
#' @export
compare_model.matrix <- function(x, y, scaling = "none", measures = character(0),
                           network = TRUE, ...) {
  .compare_pair(x, y, scaling, measures, network)
}

#' @rdname compare_model
#' @export
compare_model.netobject_group <- function(x, i = 1L, j = 2L, scaling = "none",
                                    measures = character(0), network = TRUE,
                                    ...) {
  .assert("`x` must be a netobject_group" = inherits(x, "netobject_group"))
  if (is.character(i)) i <- match(i, names(x))
  if (is.character(j)) j <- match(j, names(x))
  .assert(
    "`i` and `j` must each be the name or index of one network of the group" =
      length(i) == 1L && length(j) == 1L && !is.na(i) && !is.na(j) &&
        i >= 1L && i <= length(x) && j >= 1L && j <= length(x),
    "`i` and `j` must name two different networks" = i != j)
  compare_model(x[[i]], x[[j]], scaling = scaling, measures = measures,
          network = network, ...)
}


# match.arg() whose error carries class `nestimate_bad_input` and names the
# argument; match.arg()'s own wording ("should be one of") is kept.
#' @noRd
.compare_match_arg <- function(arg, choices, name) {
  tryCatch(
    match.arg(arg, choices),
    error = function(e) {
      stop(errorCondition(
        sprintf("`%s` should be one of %s.", name,
                paste0("\"", choices, "\"", collapse = ", ")),
        class = "nestimate_bad_input", call = NULL))
    })
}


# ---- Internal: extract weight matrix ----

# `fn` is the calling verb, named in the error for an unsupported object.
.weights_of <- function(z, label_unnamed = TRUE, fn = "compare_model") {
  z <- .tna_input(z, paste0(fn, "()"))
  if (is.matrix(z)) {
    .assert("A weight matrix must be square" = nrow(z) == ncol(z),
            "A weight matrix must be numeric" = is.numeric(z))
    if (label_unnamed && (is.null(rownames(z)) || is.null(colnames(z)))) {
      labs <- paste0("V", seq_len(nrow(z)))
      rownames(z) <- colnames(z) <- labs
    }
    return(z)
  }
  if (inherits(z, "netobject") || inherits(z, "cograph_network")) {
    return(z$weights)
  }
  stop(errorCondition(
    sprintf("`%s()` expects a netobject, cograph_network, or numeric matrix.",
            fn),
    class = "nestimate_bad_input", call = NULL))
}


# Convert both compared inputs first (a tna model, a group_tna member or a
# bare cograph_network becomes a netobject) and read each one's own
# `directed` flag: TRUE/FALSE for a network, NA for a plain matrix, which has
# none. Reading the flag off the unconverted input lost a tna model's
# direction (it keeps no `$directed`). A bare cograph_network without a
# `directed` field declares no direction either: the conversion fills one in
# (TRUE), so its flag is NA, as for a matrix, and its symmetry decides.
#' @noRd
.compare_inputs <- function(x, y, fn = "compare_model") {
  what <- paste0(fn, "()")
  inputs <- list(x, y)
  conv <- lapply(inputs, function(z) .native_network(z, what))
  undeclared <- vapply(inputs, function(z) {
    inherits(z, "cograph_network") && !inherits(z, "netobject") &&
      is.null(z$directed)
  }, logical(1L))
  flags <- vapply(conv, function(z) {
    flag <- if (!is.matrix(z)) z$directed
    if (isTRUE(flag) || isFALSE(flag)) flag else NA
  }, logical(1L))
  flags[undeclared] <- NA
  list(x = conv[[1L]], y = conv[[2L]], flags = flags)
}


# Direction of each of two compared networks, decided after conversion
# (.compare_inputs()) and node alignment. A network's own flag decides:
# symmetry alone would read a directed network with reciprocal arcs as
# undirected. A plain matrix (flag NA) is directed when its ALIGNED weights
# are asymmetric; read before alignment, a symmetric matrix whose columns
# come in another order looks directed. Shared by compare_model() (one
# direction per side) and subtract_networks() (directed when either is).
#' @noRd
.resolve_directed <- function(flags, wx, wy) {
  symmetric <- c(isSymmetric(unname(wx)), isSymmetric(unname(wy)))
  ifelse(is.na(flags), !symmetric, flags)
}


# compare_model() for two inputs of any supported kind.
#' @noRd
.compare_pair <- function(x, y, scaling, measures, network) {
  inputs <- .compare_inputs(x, y)
  .compare_impl(.weights_of(inputs$x, label_unnamed = FALSE),
                .weights_of(inputs$y, label_unnamed = FALSE),
                scaling, measures, network, flags = inputs$flags)
}


# Align independently labelled matrix axes before comparing their cells.
# Fully unnamed matrices are matched by position to the other input.
#' @noRd
.compare_align_nodes <- function(x, y) {
  normalize_names <- function(mat) {
    rn <- rownames(mat)
    cn <- colnames(mat)
    if (is.null(rn) && is.null(cn)) return(mat)
    labels <- list(rn, cn)
    invalid <- vapply(labels, function(nms) {
      !is.null(nms) && (anyNA(nms) || any(!nzchar(nms)) || anyDuplicated(nms) > 0L)
    }, logical(1L))
    if (any(invalid)) {
      stop(errorCondition(
        "Network node names must be non-missing, non-empty and unique.",
        class = "nestimate_bad_input", call = NULL))
    }
    rn <- rn %||% cn
    cn <- cn %||% rn
    if (!setequal(rn, cn)) {
      stop(errorCondition(
        "Each network's rows and columns must name the same nodes.",
        class = "nestimate_bad_input", call = NULL))
    }
    dimnames(mat) <- list(rn, cn)
    mat[, rn, drop = FALSE]
  }
  x <- normalize_names(x)
  y <- normalize_names(y)
  xn <- rownames(x)
  yn <- rownames(y)
  if (!is.null(xn) && !is.null(yn)) {
    if (!setequal(xn, yn)) {
      stop(errorCondition(
        "Compared networks must contain the same nodes.",
        class = "nestimate_bad_input", call = NULL))
    }
    y <- y[xn, xn, drop = FALSE]
  } else {
    nodes <- xn %||% yn %||% paste0("V", seq_len(nrow(x)))
    dimnames(x) <- dimnames(y) <- list(nodes, nodes)
  }
  list(x = x, y = y)
}


# ---- Internal: the comparison machinery ----

.compare_impl <- function(x, y, scaling, measures, network, flags) {
  .assert("x and y must have the same number of nodes" =
            identical(dim(x), dim(y)))
  .assert("x and y must not contain missing weights" =
            !anyNA(x) && !anyNA(y))
  aligned <- .compare_align_nodes(x, y)
  x <- aligned$x
  y <- aligned$y
  directed <- .resolve_directed(flags, x, y)
  n <- nrow(x)

  scaling <- .compare_match_arg(scaling, .compare_scaling_names(), "scaling")
  # log1p() is NaN below -1 and -Inf at -1; either made the similarity
  # metrics fail later with an unrelated base error.
  if (scaling == "log1p" && (any(x <= -1) || any(y <= -1))) {
    stop(errorCondition(
      sprintf(paste0("`scaling = \"log1p\"` needs every weight above -1; ",
                     "the networks have %d weight(s) at or below -1."),
              sum(x <= -1) + sum(y <= -1)),
      class = "nestimate_bad_input", call = NULL))
  }
  x_scaled <- .apply_compare_scaling(x, scaling)
  y_scaled <- .apply_compare_scaling(y, scaling)
  d <- x_scaled - y_scaled
  x_vec <- as.vector(x_scaled)
  y_vec <- as.vector(y_scaled)
  abs_diff <- abs(x_vec - y_vec)
  abs_x <- abs(x_vec)
  abs_y <- abs(y_vec)
  pos <- abs_x > 0 & abs_y > 0

  rn <- rownames(x_scaled)
  edges <- expand.grid(source = rn, target = rn,
                       KEEP.OUT.ATTRS = FALSE,
                       stringsAsFactors = FALSE)
  edges$weight_x <- x_vec
  edges$weight_y <- y_vec
  edges$raw_difference <- as.vector(d)
  edges$absolute_difference <- abs_diff
  edges$squared_difference <- abs_diff^2
  edges$relative_difference <- .cm_ratio(abs_diff, x_vec + y_vec)
  edges$similarity_strength_index <- .cm_ratio(x_vec, y_vec)
  edges$difference_index <- .cm_ratio(x_vec - y_vec, y_vec)
  edges$rank_difference <- abs(rank(x_vec, na.last = "keep") -
                               rank(y_vec, na.last = "keep"))
  edges$percentile_difference <- abs(stats::ecdf(x_vec)(x_vec) -
                                     stats::ecdf(y_vec)(y_vec))
  # log1p() is undefined at or below -1 (possible after zscore/robust
  # scaling or with negative weights): NA there, not NaN and a warning
  in_domain <- x_vec > -1 & y_vec > -1
  edges$logarithmic_ratio <- NA_real_
  edges$logarithmic_ratio[in_domain] <- log1p(x_vec[in_domain]) -
    log1p(y_vec[in_domain])
  edges$standardized_weight_x <- .cm_ratio(x_vec - mean(x_scaled),
                                           stats::sd(x_scaled))
  edges$standardized_weight_y <- .cm_ratio(y_vec - mean(y_scaled),
                                           stats::sd(y_scaled))
  edges$standardized_score_inflation <-
    .cm_ratio(edges$standardized_weight_x, edges$standardized_weight_y)

  # Single source of truth: the worker computes all 22 metrics; this block
  # just adds category labels and pretty names for the data.frame view.
  sim <- .network_similarity(x_scaled, y_scaled)
  summary_metrics <- data.frame(
    category = c(
      rep("Weight Deviations", 6L),
      rep("Correlations", 4L),
      rep("Dissimilarities", 5L),
      rep("Similarities", 5L),
      rep("Pattern Similarities", 2L)
    ),
    metric = c(
      "Mean Abs. Diff.", "Median Abs. Diff.", "RMS Diff.",
      "Max Abs. Diff.", "Rel. Mean Abs. Diff.", "CV Ratio",
      "Pearson", "Spearman", "Kendall", "Distance",
      "Euclidean", "Manhattan", "Canberra", "Bray-Curtis", "Frobenius",
      "Cosine", "Jaccard", "Dice", "Overlap", "RV",
      "Rank Agreement", "Sign Agreement"
    ),
    value = unname(sim[c(
      "mean_abs_diff", "median_abs_diff", "rms_diff",
      "max_abs_diff", "rel_mean_abs", "cv_ratio",
      "pearson", "spearman", "kendall", "distance_cor",
      "euclidean", "manhattan", "canberra", "bray_curtis", "frobenius",
      "cosine", "jaccard", "dice", "overlap", "rv",
      "rank_agreement", "sign_agreement"
    )]),
    stringsAsFactors = FALSE
  )

  out <- list(
    matrices = list(x = x_scaled, y = y_scaled),
    difference_matrix = d,
    edge_metrics = edges,
    summary_metrics = summary_metrics
  )

  if (network) {
    sx <- .summary_metrics_from_weights(x_scaled, directed = directed[[1L]])
    sy <- .summary_metrics_from_weights(y_scaled, directed = directed[[2L]])
    out$network_metrics <- data.frame(metric = sx$metric,
                                      x = sx$value,
                                      y = sy$value,
                                      stringsAsFactors = FALSE)
  }

  if (length(measures) > 0L) {
    cents <- .compare_centralities(x_scaled, y_scaled, measures)
    out$centrality_differences <- cents$differences
    out$centrality_correlations <- cents$correlations
  }

  structure(out, class = "net_comparison")
}


# ---- Scaling catalogue ----

# Names of every scaling option understood by `compare_model()`.
.compare_scaling_names <- function() {
  c("none", "minmax", "max", "rank", "zscore", "robust",
    "log", "log1p", "softmax", "quantile",
    "frobenius", "row")
}

# Apply a single scaling option to a weight matrix. Most options operate on
# the flattened vector and preserve dimnames; `frobenius` and `row` are
# matrix-level normalisations.
.apply_compare_scaling <- function(W, scaling) {
  if (scaling == "row") {
    rs <- rowSums(abs(W))
    nz <- rs > 0
    out <- W
    out[nz, ] <- W[nz, ] / rs[nz]
    return(out)
  }
  if (scaling == "frobenius") {
    fro <- sqrt(sum(W^2))
    return(if (fro == 0) W else W / fro)
  }
  if (scaling == "log" && any(W <= 0)) {
    stop(errorCondition(
      sprintf(paste0("`scaling = \"log\"` needs every weight above 0; ",
                     "this matrix has %d weight(s) at or below 0. ",
                     "Use `scaling = \"log1p\"` for networks with zero ",
                     "weights."), sum(W <= 0)),
      class = "nestimate_bad_input", call = NULL))
  }
  vec_fn <- switch(scaling,
    none     = identity,
    minmax   = function(w) {
      rng <- range(w)
      if (diff(rng) == 0) w else (w - rng[1L]) / diff(rng)
    },
    # Divide by the largest absolute weight so signs are kept. Equals
    # tna::compare()'s w / max(w) for non-negative weights (tna's domain);
    # w / max(w) flips every sign of an all-negative matrix.
    max      = function(w) {
      m <- max(abs(w))
      if (m == 0) w else w / m
    },
    rank     = function(w) {
      r <- rank(w, ties.method = "average")
      rng <- range(r)
      if (diff(rng) == 0) r else (r - rng[1L]) / diff(rng)
    },
    zscore   = function(w) {
      s <- stats::sd(w)
      if (s == 0) w - mean(w) else (w - mean(w)) / s
    },
    robust   = function(w) {
      m <- stats::mad(w)
      if (m == 0) w - stats::median(w) else (w - stats::median(w)) / m
    },
    log      = log,
    log1p    = log1p,
    softmax  = function(w) {
      mx <- max(w); e <- exp(w - mx); e / sum(e)
    },
    quantile = function(w) stats::ecdf(w)(w),
    stop(errorCondition(paste0("Unknown scaling: ", scaling),
                        class = "nestimate_bad_input", call = NULL))
  )
  out <- W
  out[] <- vec_fn(as.vector(W))
  out
}


# ---- Network similarity worker ----

# Single source of truth for descriptive similarity between two networks.
# Returns a named numeric vector. Inputs can be matrices (full 22 metrics)
# or vectors (subset that does not need matrix structure - RV and
# rank_agreement are skipped).
#
# Used by `.compare_impl()`, `.split_half_metrics()` (reliability), and
# the casedrop drop-fraction loop. When you add a metric, add it once
# here and every caller picks it up.
.network_similarity <- function(x, y, metrics = NULL) {
  all_metrics <- c(
    "mean_abs_diff", "median_abs_diff", "rms_diff", "max_abs_diff",
    "rel_mean_abs", "cv_ratio",
    "pearson", "spearman", "kendall", "distance_cor",
    "euclidean", "manhattan", "canberra", "bray_curtis", "frobenius",
    "cosine", "jaccard", "dice", "overlap", "rv",
    "rank_agreement", "sign_agreement"
  )
  if (is.null(metrics)) metrics <- all_metrics
  metrics <- match.arg(metrics, all_metrics, several.ok = TRUE)

  has_matrix <- is.matrix(x) && is.matrix(y)
  if (has_matrix) {
    .assert("x and y must have the same dimensions" =
              identical(dim(x), dim(y)))
    x_mat <- x; y_mat <- y
    x_vec <- as.vector(x); y_vec <- as.vector(y)
    n <- nrow(x_mat)
  } else {
    x_vec <- as.numeric(x); y_vec <- as.numeric(y)
    .assert("x and y must have the same length" =
              length(x_vec) == length(y_vec))
    n <- length(x_vec)
  }

  # Cheap shared quantities
  abs_diff <- abs(x_vec - y_vec)
  needs_abs_xy <- any(metrics %in% c("canberra", "bray_curtis",
                                     "jaccard", "dice", "overlap"))
  if (needs_abs_xy) {
    abs_x <- abs(x_vec); abs_y <- abs(y_vec)
    # Canberra: an edge absent from both networks is 0 / 0 and contributes
    # nothing; an edge present in only one contributes |w| / |w| = 1.
    pos <- abs_x + abs_y > 0
  }
  needs_sd <- any(metrics %in% c("pearson", "spearman", "kendall", "cv_ratio"))
  if (needs_sd) {
    sd_x <- stats::sd(x_vec); sd_y <- stats::sd(y_vec)
    # sd() of a single value (a one-state network) is NA: the spread is
    # undefined, so are the measures built on it.
    spread <- isTRUE(sd_x > 0) && isTRUE(sd_y > 0)
  }

  # Compute requested metrics on demand. Each branch only fires if asked.
  one <- function(m) switch(m,
    mean_abs_diff   = mean(abs_diff),
    median_abs_diff = stats::median(abs_diff),
    rms_diff        = sqrt(mean(abs_diff^2)),
    max_abs_diff    = max(abs_diff),
    rel_mean_abs    = {
      my <- mean(abs(y_vec))
      if (my == 0) NA_real_ else mean(abs_diff) / my
    },
    cv_ratio        = {
      mx <- mean(x_vec); my <- mean(y_vec)
      if (mx == 0 || !isTRUE(sd_y > 0)) NA_real_
      else sd_x * my / (mx * sd_y)
    },
    pearson         = if (!spread) NA_real_
                      else stats::cor(x_vec, y_vec, method = "pearson",
                                      use = "complete.obs"),
    spearman        = if (!spread) NA_real_
                      else stats::cor(x_vec, y_vec, method = "spearman",
                                      use = "complete.obs"),
    kendall         = if (!spread) NA_real_
                      else stats::cor(x_vec, y_vec, method = "kendall",
                                      use = "complete.obs"),
    distance_cor    = .distance_correlation(x_vec, y_vec),
    euclidean       = sqrt(sum(abs_diff^2)),
    manhattan       = sum(abs_diff),
    canberra        = sum(abs_diff[pos] / (abs_x[pos] + abs_y[pos])),
    bray_curtis     = {
      s <- sum(abs_x + abs_y)
      if (s == 0) NA_real_ else sum(abs_diff) / s
    },
    frobenius       = if (has_matrix) sqrt(sum(abs_diff^2)) / sqrt(n / 2)
                      else NA_real_,
    cosine          = {
      d <- sqrt(sum(x_vec^2)) * sqrt(sum(y_vec^2))
      if (d == 0) NA_real_ else sum(x_vec * y_vec) / d
    },
    jaccard         = {
      s <- sum(pmax(abs_x, abs_y))
      if (s == 0) NA_real_ else sum(pmin(abs_x, abs_y)) / s
    },
    dice            = {
      s <- sum(abs_x) + sum(abs_y)
      if (s == 0) NA_real_ else 2 * sum(pmin(abs_x, abs_y)) / s
    },
    overlap         = {
      m <- min(sum(abs_x), sum(abs_y))
      if (m == 0) NA_real_ else sum(pmin(abs_x, abs_y)) / m
    },
    rv              = if (has_matrix) .rv_coefficient(x_mat, y_mat)
                      else NA_real_,
    rank_agreement  = if (has_matrix && nrow(x_mat) > 1L)
                        mean(sign(diff(x_mat)) == sign(diff(y_mat)))
                      else NA_real_,
    sign_agreement  = mean(sign(x_vec) == sign(y_vec))
  )

  out <- vapply(metrics, one, numeric(1L))
  names(out) <- metrics
  out
}


# ---- Helpers ----

# Distance correlation per Szekely, Rizzo & Bakirov (2007): the square root
# of the squared distance covariance over the geometric mean of the squared
# distance variances. NA when either distance variance is zero (a constant
# vector), like the Pearson branch above. Until 1.0.5 the squared value was
# returned.
.distance_correlation <- function(x, y) {
  dist_x <- as.matrix(stats::dist(x, diag = TRUE, upper = TRUE))
  dist_y <- as.matrix(stats::dist(y, diag = TRUE, upper = TRUE))
  n <- ncol(dist_x)
  rm_x <- matrix(.rowMeans(dist_x, n, n), n, n)
  rm_y <- matrix(.rowMeans(dist_y, n, n), n, n)
  cm_x <- matrix(.colMeans(dist_x, n, n), n, n, byrow = TRUE)
  cm_y <- matrix(.colMeans(dist_y, n, n), n, n, byrow = TRUE)
  m_x <- mean(dist_x); m_y <- mean(dist_y)
  xx <- dist_x - rm_x - cm_x + m_x
  yy <- dist_y - rm_y - cm_y + m_y
  v_xy <- n^-2 * sum(xx * yy)
  v_x  <- n^-2 * sum(xx^2)
  v_y  <- n^-2 * sum(yy^2)
  if (!isTRUE(v_x * v_y > 0)) return(NA_real_)
  # v_xy is non-negative in exact arithmetic; clamp rounding noise below zero
  sqrt(max(v_xy, 0) / sqrt(v_x * v_y))
}

# RV coefficient per Robert & Escoufier (1976).
.rv_coefficient <- function(x, y) {
  x <- scale(x, scale = FALSE)
  y <- scale(y, scale = FALSE)
  xx <- tcrossprod(x)
  yy <- tcrossprod(y)
  denominator <- sqrt(sum(diag(xx %*% xx)) * sum(diag(yy %*% yy)))
  # A matrix with constant columns (one node) has no centred variation: RV
  # is undefined, NA rather than 0 / 0.
  if (!isTRUE(denominator > 0)) return(NA_real_)
  sum(diag(xx %*% yy)) / denominator
}

.compare_centralities <- function(x, y, measures) {
  # Validate against the full built-in vocabulary, not the DEFAULT columns of
  # centrality() — the defaults shrank in 0.7.6 and silently turned valid
  # measures (e.g. OutStrength) into "unknown" here.
  valid <- .centrality_builtin_measures()
  keep <- intersect(measures, valid)
  unmatched <- setdiff(measures, valid)
  if (length(unmatched) > 0L) {
    warning("compare_model(): unknown centrality measure",
            if (length(unmatched) == 1L) " " else "s ",
            paste(unmatched, collapse = ", "),
            " ignored. Valid measures: ",
            paste(valid, collapse = ", "), ".", call. = FALSE)
  }
  if (length(keep) == 0L) {
    return(list(differences = data.frame(),
                correlations = data.frame()))
  }
  cx <- net_centrality(.wrap_netobject(x, method = "compare_model",
                                       directed = TRUE, data = NULL),
                       measures = keep)
  cy <- net_centrality(.wrap_netobject(y, method = "compare_model",
                                       directed = TRUE, data = NULL),
                       measures = keep)
  cx_df <- as.data.frame(cx)
  cy_df <- as.data.frame(cy)
  state <- if ("state" %in% names(cx_df)) cx_df$state
           else if ("name" %in% names(cx_df)) cx_df$name
           else seq_len(nrow(cx_df))
  diffs <- do.call(rbind, lapply(keep, function(m) {
    data.frame(state = state, centrality = m,
               x = cx_df[[m]], y = cy_df[[m]],
               difference = cx_df[[m]] - cy_df[[m]],
               stringsAsFactors = FALSE)
  }))
  cors <- do.call(rbind, lapply(keep, function(m) {
    r <- tryCatch(stats::cor(cx_df[[m]], cy_df[[m]], use = "complete.obs"),
                  error = function(e) NA_real_)
    data.frame(centrality = m, correlation = r, stringsAsFactors = FALSE)
  }))
  list(differences = diffs, correlations = cors)
}


# ---- print method ----

#' @rdname compare_model
#' @export
print.net_comparison <- function(x, ...) {
  cat("Network comparison\n")
  cat("==================\n")
  cat("Summary metrics:\n")
  sm <- x$summary_metrics
  sm$value <- vapply(sm$value,
                     function(v) formatC(v, digits = 4L, format = "g"),
                     character(1L))
  print.data.frame(sm, row.names = FALSE)
  if (!is.null(x$network_metrics)) {
    cat("\nNetwork metrics (x vs y):\n")
    nm <- x$network_metrics
    nm$x <- .format_metric_values(nm$metric, nm$x)
    nm$y <- .format_metric_values(nm$metric, nm$y)
    print.data.frame(nm, row.names = FALSE)
  }
  # No block when every requested measure was unknown (an empty table).
  if (!is.null(x$centrality_correlations) &&
      nrow(x$centrality_correlations) > 0L) {
    cat("\nCentrality correlations:\n")
    cc <- x$centrality_correlations
    cc$correlation <- vapply(cc$correlation,
                             function(v) formatC(v, digits = 4L, format = "g"),
                             character(1L))
    print.data.frame(cc, row.names = FALSE)
  }
  invisible(x)
}


# ---- plot method ----

#' @rdname compare_model
#' @export
plot.net_comparison <- function(x,
                                type = c("scatter", "heatmap",
                                         "diff_hist", "weight_dist",
                                         "all"),
                                combined = TRUE,
                                ...) {
  type <- .compare_match_arg(
    type, c("scatter", "heatmap", "diff_hist", "weight_dist", "all"), "type")
  .assert("`combined` must be TRUE or FALSE" =
            is.logical(combined) && length(combined) == 1L && !is.na(combined))
  if (!requireNamespace("ggplot2", quietly = TRUE)) { # nocov start
    stop(errorCondition("ggplot2 is required for plot.net_comparison().",
                        class = "nestimate_missing_package", call = NULL))
  } # nocov end
  switch(type,
    scatter     = .plot_comparison_scatter(x),
    heatmap     = .plot_comparison_heatmap(x),
    diff_hist   = .plot_comparison_diff_hist(x),
    weight_dist = .plot_comparison_weight_dist(x),
    all         = .plot_comparison_all(x, combined = combined)
  )
}

# 2x2 grid of all four panels, stripped of titles so the layout reads as
# a single figure. Uses gridExtra::arrangeGrob (already in Suggests).
# combined = FALSE returns the four ggplots as a named list instead of
# stitching them - useful when each panel needs its own device or the
# user wants to save them separately.
.plot_comparison_all <- function(x, combined = TRUE) {
  strip <- function(p, label) {
    p +
      ggplot2::labs(title = label, subtitle = NULL) +
      ggplot2::theme(plot.title = ggplot2::element_text(size = 11,
                                                        face = "bold"))
  }
  panels <- list(
    scatter     = strip(.plot_comparison_scatter(x),     "Scatter"),
    heatmap     = strip(.plot_comparison_heatmap(x),     "Heatmap (x - y)"),
    diff_hist   = strip(.plot_comparison_diff_hist(x),   "|x - y|"),
    weight_dist = strip(.plot_comparison_weight_dist(x), "Weight distributions")
  )
  if (!combined) return(invisible(panels))
  if (!requireNamespace("gridExtra", quietly = TRUE)) {
    stop(errorCondition( # nocov start
      "type = 'all' with combined = TRUE requires the gridExtra package.",
      class = "nestimate_missing_package", call = NULL)) # nocov end
  }
  combined_grob <- gridExtra::arrangeGrob(panels$scatter, panels$heatmap,
                                          panels$diff_hist, panels$weight_dist,
                                          nrow = 2L, ncol = 2L)
  grid::grid.draw(combined_grob)
  invisible(combined_grob)
}

# Edge-weight scatter with diagonal, OLS line, and correlation annotations.
# House defaults: theme_minimal(base_size = 12), linewidth = 0.4. The
# regression band uses the project diverging palette's high-end blue
# (#4A6FE3) so it is consistent with the heatmap palette to follow.
.plot_comparison_scatter <- function(x) {
  em <- x$edge_metrics
  sm <- x$summary_metrics
  pick <- function(label) {
    v <- sm$value[sm$metric == label]
    if (length(v) == 0L) NA_real_ else v[[1L]]
  }
  r_p <- pick("Pearson")
  r_s <- pick("Spearman")
  r_k <- pick("Kendall")
  ann <- sprintf("Pearson = %.3f\nSpearman = %.3f\nKendall = %.3f",
                 r_p, r_s, r_k)

  rng <- range(c(em$weight_x, em$weight_y), na.rm = TRUE)
  pad <- 0.04 * diff(rng)
  lo  <- rng[1L] - pad
  hi  <- rng[2L] + pad

  ggplot2::ggplot(em, ggplot2::aes(x = .data$weight_x, y = .data$weight_y)) +
    ggplot2::geom_abline(slope = 1, intercept = 0,
                         linetype = "dashed", colour = "grey60",
                         linewidth = 0.4) +
    ggplot2::geom_smooth(method = "lm", se = TRUE, formula = y ~ x,
                         colour = "#4A6FE3", fill = "#4A6FE3", alpha = 0.15,
                         linewidth = 0.4) +
    ggplot2::geom_point(alpha = 0.7, size = 1.6, colour = "#333333") +
    ggplot2::annotate("text", x = lo, y = hi,
                      label = ann, hjust = 0, vjust = 1, size = 3.5,
                      family = "mono") +
    ggplot2::coord_cartesian(xlim = c(lo, hi), ylim = c(lo, hi)) +
    ggplot2::labs(x = "Network x: edge weight",
                  y = "Network y: edge weight",
                  title = "Edge-weight comparison",
                  subtitle = "Dashed: y = x. Blue: OLS fit + 95% CI.") +
    ggplot2::theme_minimal(base_size = 12)
}

# Heatmap of (x - y), the scaled difference matrix. Diverging palette
# matches the project house defaults (red -> white -> blue, midpoint = 0).
# Per CLAUDE.md, never touch the diagonal - it stays as estimated.
.plot_comparison_heatmap <- function(x) {
  d <- x$difference_matrix
  rn <- rownames(d); cn <- colnames(d)
  if (is.null(rn)) rn <- as.character(seq_len(nrow(d)))
  if (is.null(cn)) cn <- as.character(seq_len(ncol(d)))

  long <- data.frame(
    source = factor(rep(rn, times = ncol(d)), levels = rn),
    target = factor(rep(cn, each  = nrow(d)), levels = rev(cn)),
    diff   = as.vector(d),
    stringsAsFactors = FALSE
  )
  lim <- max(abs(long$diff), na.rm = TRUE)

  ggplot2::ggplot(long,
                  ggplot2::aes(x = .data$target, y = .data$source,
                               fill = .data$diff)) +
    ggplot2::geom_tile(colour = "grey90", linewidth = 0.4) +
    ggplot2::scale_fill_gradient2(low = "#D33F6A", mid = "white",
                                  high = "#4A6FE3", midpoint = 0,
                                  limits = c(-lim, lim),
                                  name = "x - y") +
    ggplot2::labs(x = "to", y = "from",
                  title = "Difference matrix (x - y)",
                  subtitle = "Blue: x > y. Red: y > x. White: agreement.") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_text(angle = 45,
                                                       hjust = 1))
}

# Histogram of absolute edge-weight differences |x - y| with rug and
# density overlay. Magnitude-of-disagreement view: 0 means perfect
# agreement at that cell; larger means bigger discrepancy. Rug guarantees
# each individual edge is visible even when most cells cluster near zero.
.plot_comparison_diff_hist <- function(x) {
  abs_diffs <- abs(as.vector(x$difference_matrix))
  .magnitude_density_plot(
    abs_diffs,
    title    = "Distribution of |edge-weight differences|",
    subtitle = "Mean (red), median (grey). Rug: individual edges.",
    x_lab    = "|x - y|"
  )
}

# Overlaid distributions of |edge weight| for the two scaled networks.
# Lets the reader see whether the two networks have similar weight
# magnitudes overall (same dynamic range, similar concentration of mass
# near zero) or whether one is systematically heavier-tailed than the
# other.
.plot_comparison_weight_dist <- function(x) {
  vx <- abs(as.vector(x$matrices$x))
  vy <- abs(as.vector(x$matrices$y))
  df <- data.frame(
    weight  = c(vx, vy),
    network = factor(rep(c("x", "y"), c(length(vx), length(vy))),
                     levels = c("x", "y"))
  )

  ggplot2::ggplot(df,
                  ggplot2::aes(x = .data$weight,
                               fill   = .data$network,
                               colour = .data$network)) +
    ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)),
                            bins = 30, alpha = 0.4,
                            position = "identity",
                            colour = "white", linewidth = 0.4) +
    ggplot2::geom_density(linewidth = 0.6, fill = NA) +
    ggplot2::geom_rug(sides = "b", alpha = 0.5,
                      length = ggplot2::unit(0.025, "npc")) +
    ggplot2::scale_fill_manual(values = c(x = "#4A6FE3", y = "#D33F6A")) +
    ggplot2::scale_colour_manual(values = c(x = "#1d3a8a", y = "#8a1d3a")) +
    ggplot2::labs(x = "|edge weight|", y = "density",
                  title = "Distribution of |edge weights| per network",
                  subtitle = "Blue: x. Red: y. Rug: individual edges.") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom")
}

# Shared layout for the magnitude-style histogram with rug + density.
.magnitude_density_plot <- function(values, title, subtitle, x_lab) {
  values <- values[is.finite(values)]
  med <- stats::median(values)
  mu  <- mean(values)
  iqr <- stats::IQR(values)
  rng <- range(values)
  bw  <- if (iqr > 0) 2 * iqr / (length(values)^(1 / 3))
         else diff(rng) / 12
  nbins <- max(8L, min(30L, ceiling(diff(rng) / max(bw, .Machine$double.eps))))

  ggplot2::ggplot(data.frame(value = values),
                  ggplot2::aes(x = .data$value)) +
    ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)),
                            bins = nbins, fill = "#4A6FE3", alpha = 0.55,
                            colour = "white", linewidth = 0.4) +
    ggplot2::geom_density(colour = "#1d3a8a", linewidth = 0.6,
                          fill = NA) +
    ggplot2::geom_rug(sides = "b", alpha = 0.6,
                      length = ggplot2::unit(0.03, "npc")) +
    ggplot2::geom_vline(xintercept = mu, colour = "#D33F6A",
                        linewidth = 0.4) +
    ggplot2::geom_vline(xintercept = med, colour = "grey50",
                        linetype = "dashed", linewidth = 0.4) +
    ggplot2::annotate("text", x = mu, y = Inf,
                      label = sprintf(" mean = %.3f", mu),
                      hjust = 0, vjust = 1.5, size = 3.5,
                      colour = "#D33F6A", family = "mono") +
    ggplot2::annotate("text", x = med, y = Inf,
                      label = sprintf(" median = %.3f", med),
                      hjust = 0, vjust = 3, size = 3.5,
                      colour = "grey40", family = "mono") +
    ggplot2::labs(x = x_lab, y = "density",
                  title = title, subtitle = subtitle) +
    ggplot2::theme_minimal(base_size = 12)
}

# num / den, NA where the denominator is zero or either side is missing:
# an undefined ratio is reported as missing, never as NaN or Inf.
.cm_ratio <- function(num, den) {
  den <- rep_len(den, length(num))
  out <- rep(NA_real_, length(num))
  ok <- !is.na(num) & !is.na(den) & den != 0
  out[ok] <- num[ok] / den[ok]
  out
}
