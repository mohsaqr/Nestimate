# ---- Link Prediction for Network Objects ----

#' Predict missing or future links in a network
#'
#' @description
#' `predict_links()` scores every pair of nodes by how strongly the network
#' structure suggests a link between them. It computes one or more similarity
#' indices from Liben-Nowell and Kleinberg (2007): common neighbours, resource
#' allocation, Adamic-Adar, Jaccard, preferential attachment, and Katz. The
#' function returns one row per node pair and index, ranked within each index,
#' together with a consensus ranking across indices. It accepts a network from
#' [build_network()], a cograph network, a `tna` model, or a square weight
#' matrix, whether weighted or binary, directed or undirected.
#'
#' A high score means the pair resembles linked pairs in the observed structure
#' through shared neighbours, busy endpoints, or many connecting paths. It does
#' not mean that the link exists in the population or will form. The indices
#' are heuristics and often disagree, so the consensus ranking highlights pairs
#' where multiple indices agree. Use [evaluate_links()] to score predictions
#' against held-out edges, and [pathways()] to format top predictions as
#' pathway strings.
#'
#' @details
#' All indices are calculated at once using matrix operations on the full
#' network.
#'
#' Consider a small undirected example with edges `A-C` (weight `3`), `B-C`
#' (weight `2`), `A-D` (weight `0.5`), and `B-D` (weight `0.5`). Both `A-B` and
#' `C-D` share two neighbours, so `weighted = FALSE` gives both a
#' common-neighbours score of `2` and a tied rank of `1`. With
#' `weighted = TRUE`, `A-B` scores `3 * 2 + 0.5 * 0.5 = 6.25` and `C-D` scores
#' `3 * 0.5 + 2 * 0.5 = 2.5`, placing `A-B` first. Dividing each term by the
#' shared neighbour's degree (`2`) for resource allocation yields `3.125` and
#' `1.25`.
#'
#' ## Local neighbourhood indices
#'
#' * `common_neighbors`: With `weighted = FALSE`, counts shared neighbours.
#'   With `weighted = TRUE`, sums `w_{iz} * w_{jz}` over shared neighbours `z`,
#'   so strong shared connections outrank weak ones. For directed networks, it
#'   adds shared out-neighbours and shared in-neighbours via
#'   `M %*% t(M) + t(M) %*% M`, where `M` is the weight matrix or, with
#'   `weighted = FALSE`, the binary adjacency matrix.
#' * `resource_allocation`: Following Zhou et al. (2009), divides each shared
#'   neighbour `z` by its binary degree (`degree(z)`, or in-degree plus
#'   out-degree for directed networks). It computes
#'   `sum_z (w_{iz} * w_{zj}) / degree(z)` when weighted and
#'   `sum_z (1 / degree(z))` when unweighted, penalising high-degree hubs and
#'   rewarding rare shared connections.
#' * `adamic_adar`: Following Adamic and Adar (2003), divides by
#'   `log(degree(z))` instead of `degree(z)` for a milder hub penalty. A
#'   neighbour with degree `1` contributes `0`.
#' * `jaccard`: Divides shared neighbours by the combined neighbourhood of both
#'   nodes. With `weighted = TRUE`, it uses the Ruzicka weighted index
#'   `sum_z min(|w_{iz}|, |w_{jz}|) / sum_z max(|w_{iz}|, |w_{jz}|)`, which
#'   lies between `0` and `1` and matches the binary index on `0/1` weights;
#'   directed networks combine out- and in-neighbourhoods using the larger
#'   directional weight per neighbour.
#'
#' ## Global and degree indices
#'
#' * `preferential_attachment`: Multiplies the source node's out-degree by the
#'   target node's in-degree (Barabasi and Albert, 1999), the "rich get richer"
#'   effect.
#' * `katz`: Needs a weight matrix without missing values. Sums all paths
#'   between two nodes with exponential damping by path length (Katz, 1953),
#'   evaluated via `(I - beta * A)^{-1} - I`. If inversion fails, the series is
#'   truncated to six terms.
#'
#' @param x The input network, supplied as a network from [build_network()], a
#'   cograph network, a `tna` model, or a numeric square weight matrix. A network
#'   keeps its own direction, while a matrix or `tna` model is treated as
#'   directed unless it is symmetric. A grouped network or a [build_mcml()]
#'   result is not accepted. Predict each of its networks separately. For
#'   `print()`, pass a result returned by `predict_links()`.
#' @param methods The similarity indices to calculate, chosen from
#'   `"common_neighbors"`, `"resource_allocation"`, `"adamic_adar"`, `"jaccard"`,
#'   `"preferential_attachment"`, and `"katz"`. By default, all six indices are
#'   computed. Changing `methods` alters which scores appear in the output and
#'   disables the consensus table when only one index is requested.
#' @param weighted Controls whether `common_neighbors`, `resource_allocation`,
#'   `adamic_adar`, and `jaccard` use edge weights (`TRUE`, the default) or the
#'   binary adjacency matrix (`FALSE`). Preferential attachment, Katz, and the
#'   denominator degrees in resource allocation and Adamic-Adar always use the
#'   binary adjacency matrix. Setting `weighted = FALSE` ignores edge magnitude
#'   during scoring.
#' @param top_n The maximum number of highest-scoring predictions kept per
#'   index. The default is `NULL`, which keeps every pair. Ranks are computed
#'   before truncation, so remaining rows keep their original ranks.
#' @param exclude_existing Controls whether node pairs that already have an
#'   edge are omitted from the predictions. The default is `TRUE`. Setting it to
#'   `FALSE` retains existing pairs and marks them in the output.
#' @param include_self Controls whether self-pairs (a node paired with itself)
#'   are listed for a directed network; undirected networks never list
#'   self-pairs. The default is `FALSE`. All indices assign a score of `0` to
#'   self-pairs, and this setting also determines whether self-loops are
#'   subtracted when counting existing edges.
#' @param katz_damping The attenuation factor `beta` for the Katz index. The
#'   default is `NULL`, which uses `0.9 / rho(A)` based on the spectral radius
#'   `rho(A)` of the adjacency matrix, or `0.1` when `rho(A)` is `0`. Values at
#'   or above `1 / rho(A)` diverge and are replaced by `0.9 / rho(A)` with a
#'   warning; if matrix inversion fails, the function falls back to the first six
#'   terms of the series with a warning.
#' @param ... Arguments passed to `print()` and `summary()`, which are not
#'   used.
#' @param object For `summary()`, a result returned by `predict_links()`.
#' @return
#' A link prediction result object. Calling `print()` displays the top ten
#' predicted links (by consensus rank when multiple indices are used, or by
#' score for a single index) and returns the input invisibly. Calling
#' `summary()` returns a data frame with one row per index containing `method`,
#' `n_predictions`, `score_mean`, `score_sd`, `score_max`, and `score_min`;
#' when no predictions remain, `n_predictions` is `0` and the score summaries
#' are `NA`. Use [evaluate_links()] to assess accuracy against known edges and
#' [pathways()] to format pathway strings.
#'
#' * `predictions`: A data frame with one row per node pair and index,
#'   containing `from`, `to`, `method`, `score`, `existing` (whether the pair
#'   already has an edge), and `rank` (ties share the lowest rank), ordered by
#'   descending `score` within each index and then by node name; undirected
#'   pairs appear once.
#' * `consensus`: A data frame with one row per node pair containing `from`,
#'   `to`, `avg_rank`, `n_methods`, and `consensus_rank` (ties share rank),
#'   ordered by `avg_rank`. The column `avg_rank` is the mean rank of the pair
#'   over the indices that list it, and `n_methods` is the number of these
#'   indices. The field is `NULL` when only one index is computed or when no
#'   pair is left to predict.
#' * `scores`: A named list of score matrices, one per index.
#' * `adjacency`: The binary `0/1` adjacency matrix of the input network.
#' * `weights`: The numeric weight matrix of the input network.
#' * `methods`: The character vector of computed indices.
#' * `nodes`: The node names.
#' * `directed`: Logical flag indicating whether the network was treated as
#'   directed.
#' * `weighted`: Logical flag indicating whether edge weights were used.
#' * `n_nodes`: The number of nodes.
#' * `n_existing`: The count of existing edges from non-zero adjacency entries,
#'   with each undirected edge counted once and self-loops excluded unless
#'   `include_self = TRUE`.
#' @references
#' Liben-Nowell, D. & Kleinberg, J. (2007). The link-prediction problem for
#' social networks. _JASIST_, 58(7), 1019-1031.
#'
#' Zhou, T., Lu, L. & Zhang, Y.-C. (2009). Network topology and link
#' prediction. _European Physical Journal B_, 71, 623-630.
#'
#' Adamic, L. A. & Adar, E. (2003). Friends and neighbors on the Web. _Social
#' Networks_, 25(3), 211-230.
#'
#' Katz, L. (1953). A new status index derived from sociometric analysis.
#' _Psychometrika_, 18(1), 39-43.
#'
#' Jaccard, P. (1901). Etude comparative de la distribution florale dans une
#' portion des Alpes et des Jura. _Bulletin de la Societe Vaudoise des Sciences
#' Naturelles_, 37, 547-579.
#'
#' Ioffe, S. (2010). Improved consistent sampling, weighted minhash and L1
#' sketching. _IEEE International Conference on Data Mining_, 246-255.
#'
#' Barabasi, A.-L. & Albert, R. (1999). Emergence of scaling in random
#' networks. _Science_, 286(5439), 509-512.
#' @seealso
#' `evaluate_links` for prediction evaluation, `build_network` for network
#' estimation.
#' @examples
#' seqs <- data.frame(
#'   V1 = c("A", "B", "C", "D", "A", "C", "E", "B"),
#'   V2 = c("B", "C", "D", "E", "C", "E", "A", "D"),
#'   V3 = c("C", "D", "E", "A", "D", "A", "B", "E")
#' )
#' net <- build_network(seqs, method = "relative")
#' pred <- predict_links(net)
#' print(pred)
#' summary(pred)
#'
#' @export
predict_links <- function(x,
                          methods = c("common_neighbors", "resource_allocation",
                                      "adamic_adar", "jaccard",
                                      "preferential_attachment", "katz"),
                          weighted = TRUE,
                          top_n = NULL,
                          exclude_existing = TRUE,
                          include_self = FALSE,
                          katz_damping = NULL) {

  # ---- Extract weight matrix ----
  parsed <- .lp_parse_input(x)
  W <- parsed$weights
  directed <- parsed$directed
  nodes <- parsed$nodes
  n <- length(nodes)

  .assert("the network must be a square numeric weight matrix" =
            is.numeric(W) && nrow(W) == n && ncol(W) == n)
  methods <- match.arg(methods, several.ok = TRUE)

  # Binary adjacency
  A <- (W != 0) * 1L
  # Working matrix: weighted or binary
  M <- if (isTRUE(weighted)) W else A

  # An undirected edge is one pair: count the upper triangle only, so the
  # count matches the network's own n_edges (it used to count both cells).
  counted <- if (directed) A != 0 else upper.tri(A, diag = TRUE) & A != 0
  n_existing <- sum(counted)
  if (!include_self) {
    n_existing <- n_existing - sum(diag(A) != 0)
  }

  # ---- Compute scores ----
  score_mats <- list()

  if ("common_neighbors" %in% methods) {
    score_mats$common_neighbors <- .lp_common_neighbors(M, directed)
  }
  if ("resource_allocation" %in% methods) {
    score_mats$resource_allocation <- .lp_resource_allocation(M, A, directed)
  }
  if ("adamic_adar" %in% methods) {
    score_mats$adamic_adar <- .lp_adamic_adar(M, A, directed)
  }
  if ("jaccard" %in% methods) {
    score_mats$jaccard <- .lp_jaccard(M, directed)
  }
  if ("preferential_attachment" %in% methods) {
    score_mats$preferential_attachment <- .lp_preferential_attachment(A)
  }
  if ("katz" %in% methods) {
    score_mats$katz <- .lp_katz(A, katz_damping)
  }

  # Name dimensions
  score_mats <- lapply(score_mats, function(s) {
    dimnames(s) <- list(nodes, nodes)
    s
  })

  # ---- Build predictions data frame ----
  predictions <- .lp_build_predictions(
    score_mats, nodes, A, directed,
    exclude_existing = exclude_existing,
    include_self = include_self,
    top_n = top_n
  )

  # ---- Consensus ranking across methods ----
  consensus <- .lp_build_consensus(predictions, methods)

  structure(list(
    predictions = predictions,
    consensus   = consensus,
    scores      = score_mats,
    adjacency   = A,
    weights     = W,
    methods     = methods,
    nodes       = nodes,
    directed    = directed,
    weighted    = weighted,
    n_nodes     = n,
    n_existing  = n_existing
  ), class = "net_link_prediction")
}


#' Build consensus ranking across link prediction methods
#' @noRd
.lp_build_consensus <- function(predictions, methods) {
  if (length(methods) <= 1L || nrow(predictions) == 0L) return(NULL)

  # Create pair key for aggregation
  pair_key <- paste0(predictions$from, "\t", predictions$to)

  # Average rank and method count per pair
  avg_rank <- tapply(predictions$rank, pair_key, mean)
  n_methods <- tapply(predictions$rank, pair_key, length)

  keys <- names(avg_rank)
  parts <- strsplit(keys, "\t", fixed = TRUE)

  result <- data.frame(
    from      = vapply(parts, `[`, character(1), 1L),
    to        = vapply(parts, `[`, character(1), 2L),
    avg_rank  = as.numeric(avg_rank),
    n_methods = as.integer(n_methods),
    stringsAsFactors = FALSE
  )
  # radix: tied pairs are listed in the same (C-locale) order on every system
  result <- result[order(result$avg_rank, result$from, result$to,
                         method = "radix"), , drop = FALSE]
  result$consensus_rank <- as.integer(rank(result$avg_rank,
                                           ties.method = "min"))
  rownames(result) <- NULL
  result
}


# ---- Vectorized Score Functions ----

#' @noRd
.lp_common_neighbors <- function(M, directed) {
  if (directed) {
    # Shared out-neighbors + shared in-neighbors
    s <- tcrossprod(M) + crossprod(M)
  } else {
    s <- tcrossprod(M)
  }
  diag(s) <- 0
  s
}

#' @noRd
.lp_resource_allocation <- function(M, A, directed) {
  # RA(i,j) = sum_z M(i,z)*M(z,j) / degree(z)
  deg <- if (directed) rowSums(A) + colSums(A) else rowSums(A)
  inv_deg <- ifelse(deg > 0, 1 / deg, 0)
  D <- diag(inv_deg, nrow = length(inv_deg))  # diag(x) of a length-1 x is x-by-x
  if (directed) {
    s <- M %*% D %*% t(M) + t(M) %*% D %*% M
  } else {
    s <- M %*% D %*% M
  }
  diag(s) <- 0
  s
}

#' @noRd
.lp_adamic_adar <- function(M, A, directed) {
  deg <- if (directed) rowSums(A) + colSums(A) else rowSums(A)
  inv_log_deg <- ifelse(deg > 1, 1 / log(deg), 0)
  D <- diag(inv_log_deg, nrow = length(inv_log_deg))
  if (directed) {
    s <- M %*% D %*% t(M) + t(M) %*% D %*% M
  } else {
    s <- M %*% D %*% M
  }
  diag(s) <- 0
  s
}

#' @noRd
.lp_jaccard <- function(M, directed) {
  # Weighted Jaccard (Ruzicka similarity): sum_z min(w_iz, w_jz) over
  # sum_z max(w_iz, w_jz), on absolute weights (a negative edge is still a
  # neighbour, as in the adjacency). With 0/1 weights it is exactly
  # |N(i) & N(j)| / |N(i) | N(j)| (Jaccard 1901; Ioffe 2010 for the weighted
  # form). The old code divided a weighted intersection by a binary union,
  # which went negative for weights above 1 and was clamped to 0.
  # Directed: one weight per neighbour over both directions, the larger of
  # the two, which reduces to the combined (out + in) neighbour set.
  B <- abs(M)
  if (directed) B <- pmax(B, t(B))
  n <- nrow(B)
  # matrix(): vapply() returns a plain vector, not a 1 x 1 matrix, at n = 1
  overlap <- function(f) {
    matrix(vapply(seq_len(n), function(i) {
      rowSums(f(B, matrix(B[i, ], n, n, byrow = TRUE)))
    }, numeric(n)), n, n)
  }
  intersection <- overlap(pmin)
  union_mat <- overlap(pmax)
  s <- ifelse(union_mat > 0, intersection / union_mat, 0)
  diag(s) <- 0
  s
}

#' @noRd
.lp_preferential_attachment <- function(A) {
  s <- outer(rowSums(A), colSums(A), "*")
  diag(s) <- 0
  s
}

#' @noRd
.lp_katz <- function(A, damping) {
  n <- nrow(A)
  if (anyNA(A)) {
    # eigen() used to stop here with "infinite or missing values in 'x'"
    stop(errorCondition(
      "The Katz index needs a weight matrix without missing values.",
      class = "nestimate_bad_input", call = NULL))
  }
  # Auto-compute damping from spectral radius
  if (is.null(damping)) {
    sr <- max(abs(eigen(A, only.values = TRUE)$values))
    damping <- if (sr > 0) 0.9 / sr else 0.1
  } else {
    sr <- max(abs(eigen(A, only.values = TRUE)$values))
    if (sr > 0 && damping >= 1 / sr) {
      damping <- 0.9 / sr
      warning(warningCondition(
        paste0("katz_damping exceeded convergence bound; auto-adjusted to ",
               round(damping, 4)),
        class = "nestimate_ignored_argument", call = NULL))
    }
  }
  S <- tryCatch(
    solve(diag(n) - damping * A) - diag(n),
    error = function(e) {
      # The closed form failed, so the scores below are an approximation:
      # say so rather than return them as if they were exact.
      warning(warningCondition(
        paste0("The Katz index could not be solved exactly (",
               conditionMessage(e), "); its scores are the first 6 terms ",
               "of the power series."),
        class = "nestimate_no_converge", call = NULL))
      .lp_katz_series(A, damping, terms = 6L)
    }
  )
  diag(S) <- 0
  S
}

# The Katz power series cut after `terms` terms:
# damping * A + damping^2 * A^2 + ... + damping^terms * A^terms.
.lp_katz_series <- function(A, damping, terms = 6L) {
  powers <- Reduce(function(Ak, k) Ak %*% A, seq_len(terms - 1L),
                   accumulate = TRUE, A)
  Reduce(`+`, Map(function(Ak, k) damping^k * Ak, powers, seq_len(terms)),
         matrix(0, nrow(A), nrow(A)))
}


# ---- Input Parsing ----

#' @noRd
.lp_parse_input <- function(x) {
  if (inherits(x, "mcml")) {
    .stop_mcml_input("predict_links()", "scores one network")
  }
  if (inherits(x, "netobject_group")) {
    stop(errorCondition(paste(
      "predict_links() scores one network, not a group: pass each group's",
      "network on its own."),
      class = "nestimate_bad_input", call = NULL))
  }
  if (inherits(x, "tna")) {
    return(list(
      weights  = x$weights,
      directed = !isSymmetric(x$weights),
      nodes    = rownames(x$weights)
    ))
  }
  if (inherits(x, "cograph_network") && !inherits(x, "netobject")) {
    x <- .as_netobject(x)
  }
  if (inherits(x, "netobject")) {
    return(list(
      weights  = x$weights,
      directed = x$directed,
      nodes    = x$nodes$label
    ))
  }
  if (is.matrix(x) && is.numeric(x)) {
    nodes <- rownames(x) %||% paste0("V", seq_len(nrow(x)))
    return(list(
      weights  = x,
      directed = !isSymmetric(x),
      nodes    = nodes
    ))
  }
  stop(errorCondition(
    "x must be a netobject, cograph_network, or numeric matrix.",
    class = "nestimate_bad_input", call = NULL))
}


# ---- Predictions Data Frame ----

#' @noRd
.lp_build_predictions <- function(score_mats, nodes, A, directed,
                                   exclude_existing, include_self, top_n) {
  n <- length(nodes)
  # Pre-build row/col indices
  idx <- expand.grid(row = seq_len(n), col = seq_len(n),
                     KEEP.OUT.ATTRS = FALSE)
  idx$from <- nodes[idx$row]
  idx$to <- nodes[idx$col]

  # Filter self-loops
  if (!include_self) {
    idx <- idx[idx$row != idx$col, , drop = FALSE]
  }

  # For undirected, keep only upper triangle
  if (!directed) {
    idx <- idx[idx$row < idx$col, , drop = FALSE]
  }

  # Existing edge mask
  existing <- A[cbind(idx$row, idx$col)] != 0

  dfs <- lapply(names(score_mats), function(m) {
    s <- score_mats[[m]]
    scores <- s[cbind(idx$row, idx$col)]
    df <- data.frame(
      from   = idx$from,
      to     = idx$to,
      method = rep(m, nrow(idx)),           # 0 pairs on a one-node network
      score  = scores,
      existing = existing,
      stringsAsFactors = FALSE
    )
    if (exclude_existing) {
      df <- df[!df$existing, , drop = FALSE]
    }
    # pairs with the same score share a rank (the lowest of their places);
    # the pair names only fix the order in which tied pairs are listed
    # (radix: the same C-locale order on every system)
    df <- df[order(-df$score, df$from, df$to, method = "radix"), ,
             drop = FALSE]
    df$rank <- as.integer(rank(-df$score, ties.method = "min"))
    if (!is.null(top_n) && nrow(df) > top_n) {
      df <- df[seq_len(top_n), , drop = FALSE]
    }
    df
  })
  result <- do.call(rbind, dfs)
  rownames(result) <- NULL
  result
}


# ---- Evaluation ----

#' Evaluate link predictions against known edges
#'
#' @description
#' `evaluate_links()` measures how well each index of a [predict_links()]
#' result recovers a set of known edges. For each index it returns the area
#' under the ROC curve (AUC), the average precision, and the precision among
#' the top `k` predictions.
#'
#' The AUC is the probability that a known edge scores higher than a pair
#' that is not one (ties count half), so 0.5 is chance level. Average
#' precision is the mean of the precisions at the rank of each known edge,
#' and precision\eqn{@}k the share of known edges among the `k`
#' highest-scoring pairs. Pairs with the same score are not ordered: average
#' precision is taken over the distinct scores (as scikit-learn's
#' `average_precision_score`), and a group of tied pairs across the `k`-th
#' place counts by the share of its places within the top `k`. Only the pairs listed in the predictions are
#' evaluated: with `exclude_existing = TRUE`, the default of
#' [predict_links()], the network's current edges are not scored, so the
#' known edges should be ones held out of the network (a later period, a
#' removed subset), and `top_n` limits the evaluation to the pairs it kept.
#' The AUC is `NA` when the evaluated pairs include no known edge, or
#' nothing but known edges.
#'
#' @param pred A [predict_links()] result.
#' @param true_edges The known edges: a data frame with columns `from` and
#'   `to` (every row is an edge, whatever its other columns, such as a
#'   weight, hold), or a matrix whose non-zero cells are edges. Its row
#'   names name both its rows and its columns (column names are not read),
#'   so its columns must be in the same order as its rows (column names
#'   that differ from the row names raise a warning of class
#'   `nestimate_ignored_argument`); without row
#'   names, the nodes of `pred` are used. For a directed prediction, pairs
#'   are matched by `from` and `to`, direction included; for an undirected
#'   one, in either order, so `(C, A)` matches the listed pair `(A, C)`.
#' @param k The cut-offs for precision\eqn{@}k. Default `c(5, 10, 20)`. A
#'   `k` larger than an index's number of predictions gives `NA`.
#'
#' @return A data frame with one row per index: `method`, `auc`,
#'   `average_precision` (`0` when no evaluated pair is a known edge), and
#'   one `precision_at_<k>` column per value of `k`. A prediction with no
#'   listed pairs (every possible link already exists) gives a zero-row
#'   data frame with these columns.
#'
#' @examples
#' seqs <- data.frame(
#'   V1 = c("A", "B", "C", "D", "A", "C", "E", "B"),
#'   V2 = c("B", "C", "D", "E", "C", "E", "A", "D"),
#'   V3 = c("C", "D", "E", "A", "D", "A", "B", "E")
#' )
#' net <- build_network(seqs, method = "relative")
#' pred <- predict_links(net, exclude_existing = FALSE)
#'
#' # Evaluate against the network's own edges as the known truth
#' evaluate_links(pred, extract_edges(net, threshold = 0.001))
#'
#' @export
evaluate_links <- function(pred, true_edges, k = c(5L, 10L, 20L)) {
  .assert(
    "`pred` must be a net_link_prediction (see predict_links())" =
      inherits(pred, "net_link_prediction"),
    "`k` must be positive whole numbers" =
      is.numeric(k) && length(k) >= 1L && all(is.finite(k)) &&
        all(k >= 1) && all(k == round(k))
  )

  # Parse true edges to a set of "from->to" keys
  if (is.matrix(true_edges)) {
    if (!is.null(rownames(true_edges)) && !is.null(colnames(true_edges)) &&
        !identical(rownames(true_edges), colnames(true_edges))) {
      warning(warningCondition(paste0(
        "`true_edges` has column names that differ from its row names; its ",
        "columns are read in the order of its rows."),
        class = "nestimate_ignored_argument", call = NULL))
    }
    nodes <- rownames(true_edges) %||% pred$nodes
    idx <- which(true_edges != 0, arr.ind = TRUE)
    true_from <- nodes[idx[, 1]]
    true_to <- nodes[idx[, 2]]
  } else {
    .assert("`true_edges` must be a matrix or a data frame with columns `from` and `to`" =
              is.data.frame(true_edges) &&
                all(c("from", "to") %in% names(true_edges)))
    true_from <- as.character(true_edges$from)
    true_to <- as.character(true_edges$to)
  }
  # An undirected pair has no direction: match (C, A) to the listed (A, C).
  pair_key <- function(from, to) {
    if (isTRUE(pred$directed)) return(paste0(from, "\t", to))
    paste0(pmin(from, to), "\t", pmax(from, to))
  }
  true_keys <- pair_key(true_from, true_to)

  methods <- unique(pred$predictions$method)
  results <- lapply(methods, function(m) {
    df <- pred$predictions[pred$predictions$method == m, , drop = FALSE]
    df <- df[order(-df$score), , drop = FALSE]
    pred_keys <- pair_key(df$from, df$to)
    is_true <- pred_keys %in% true_keys

    # AUC via Wilcoxon-Mann-Whitney
    auc <- .lp_compute_auc(df$score, is_true)

    # Average precision, over the distinct scores
    ap <- .lp_compute_ap(df$score, is_true)

    # Precision@k: a group of tied pairs across the k-th place counts by the
    # share of its places that fall within the top k
    pk <- vapply(k, function(ki) .lp_precision_at(df$score, is_true, ki),
                 numeric(1))
    names(pk) <- paste0("precision_at_", k)

    c(list(method = m, auc = auc, average_precision = ap), as.list(pk))
  })
  if (!length(results)) {
    # no candidate pairs (every pair is already an edge): an empty table with
    # the same columns, not NULL
    empty <- c(list(method = character(0), auc = numeric(0),
                    average_precision = numeric(0)),
               stats::setNames(rep(list(numeric(0)), length(k)),
                               paste0("precision_at_", k)))
    return(as.data.frame(empty, stringsAsFactors = FALSE))
  }
  do.call(rbind, lapply(results, as.data.frame, stringsAsFactors = FALSE))
}

#' @noRd
.lp_compute_auc <- function(scores, labels) {
  # Wilcoxon-Mann-Whitney AUC
  pos <- scores[labels]
  neg <- scores[!labels]
  if (length(pos) == 0 || length(neg) == 0) return(NA_real_)
  # Count pairs where pos > neg, plus 0.5 for ties
  comparisons <- outer(pos, neg, "-")
  (sum(comparisons > 0) + 0.5 * sum(comparisons == 0)) /
    (length(pos) * length(neg))
}

#' @noRd
# Average precision with ties (as scikit-learn's average_precision_score):
# precision at each distinct score, the pairs scoring at least that much,
# weighted by the known edges among the pairs with that score. Without ties
# it is the mean precision at the rank of each known edge.
.lp_compute_ap <- function(scores, is_true) {
  if (sum(is_true) == 0) return(0)
  # one group per distinct score, highest first (by value: a factor of the
  # scores would merge or duplicate values that print alike)
  distinct <- sort(unique(scores), decreasing = TRUE)
  level <- match(scores, distinct)
  true_at <- vapply(seq_along(distinct), function(i) sum(is_true[level == i]),
                    numeric(1))
  n_at <- tabulate(level, length(distinct))
  precision <- cumsum(true_at) / cumsum(n_at)
  sum(precision * true_at) / sum(is_true)
}

# Precision among the k highest scores; the tied group across the k-th place
# contributes its known edges in proportion to its places within the top k
# (the expected precision over the orders of the tied pairs).
.lp_precision_at <- function(scores, is_true, k) {
  if (k > length(is_true)) return(NA_real_)
  boundary <- sort(scores, decreasing = TRUE)[k]
  above <- scores > boundary
  tied <- scores == boundary
  places <- k - sum(above)
  (sum(is_true[above]) + places * sum(is_true[tied]) / sum(tied)) / k
}


# ---- S3 Methods ----

#' @rdname predict_links
#' @export
print.net_link_prediction <- function(x, ...) {
  dir_lbl <- if (x$directed) "directed" else "undirected"
  wt_lbl <- if (x$weighted) "weighted" else "binary"
  cat(sprintf("Link Prediction  [%s | %s | %d nodes | %d existing edges]\n",
              dir_lbl, wt_lbl, x$n_nodes, x$n_existing))
  cat(sprintf("  Methods: %s\n", paste(x$methods, collapse = ", ")))

  arrow <- if (x$directed) "->" else "--"

  if (!is.null(x$consensus)) {
    # Multi-method: show consensus ranking
    top <- utils::head(x$consensus, 10L)
    n_total <- nrow(x$consensus)
    cat(sprintf("\n  Top predicted links (consensus across %d methods):\n",
                length(x$methods)))
    # the stored rank, which tied pairs share, not the row number
    cat(sprintf("    %d. %s %s %s  (avg rank: %.1f, agreed: %d/%d)\n",
                as.integer(top$consensus_rank), top$from, arrow, top$to,
                top$avg_rank, top$n_methods, length(x$methods)), sep = "")
    if (n_total > 10L) {
      cat(sprintf("    ... and %d more predictions\n", n_total - 10L))
    }
  } else {
    # Single method: show directly
    df <- x$predictions
    top <- utils::head(df, 10L)
    if (nrow(top) > 0L) {
      cat(sprintf("\n  Top predicted links (%s):\n", x$methods[1]))
      cat(sprintf("    %d. %s %s %s  (score: %.4f)\n",
                  as.integer(top$rank), top$from, arrow, top$to, top$score),
          sep = "")
      if (nrow(df) > 10L) {
        cat(sprintf("    ... and %d more predictions\n", nrow(df) - 10L))
      }
    }
  }
  invisible(x)
}


#' @rdname predict_links
#' @export
summary.net_link_prediction <- function(object, ...) {
  df <- object$predictions
  do.call(rbind, lapply(object$methods, function(m) {
    score <- df$score[df$method == m]
    # A complete network has no missing links to score: report NA, not the
    # NaN / -Inf / Inf that mean() / max() / min() return on an empty vector.
    has_scores <- length(score) > 0L
    data.frame(
      method        = m,
      n_predictions = length(score),
      score_mean    = if (has_scores) mean(score) else NA_real_,
      score_sd      = if (has_scores) stats::sd(score) else NA_real_,
      score_max     = if (has_scores) max(score) else NA_real_,
      score_min     = if (has_scores) min(score) else NA_real_,
      stringsAsFactors = FALSE,
      row.names     = NULL
    )
  }))
}
