# ---- Pathway Extraction for Higher-Order Visualization ----

#' Extract pathways from a higher-order network
#'
#' @description
#' `pathways()` formats results from higher-order networks, association rules,
#' and link predictions as pathway strings in arrow notation. A string such as
#' `"A B -> C"` means that the states before the arrow lead together to the
#' state after it. Researchers can pass these strings to
#' `cograph::plot_simplicial()` to draw one simplex per pathway.
#'
#' Which pathways appear depends on the object passed in `x`. A higher-order
#' network from [build_hon()] returns edges whose source order is greater than
#' 1, ordered from largest to smallest count. A hypergeometric path analysis
#' from [build_hypa()] returns anomalous paths, placing over-represented paths
#' first and under-represented paths next. A multi-order generative model from
#' [build_mogen()] returns every transition at the optimal order, or at the
#' order you give, sorted by count.
#'
#' A network built from sequences is first converted to a higher-order network
#' or a hypergeometric path analysis before extracting pathways. Association
#' rules become `"A B -> C"` strings after deduplicating item sets and ranking
#' by lift and confidence. Link predictions return predicted links sorted by
#' score, optionally adding common neighbours as supporting evidence.
#'
#' State labels are joined by spaces, so labels that contain spaces make the
#' output ambiguous. Rename any states with spaces before building the model.
#' The returned strings keep only the pathways that pass the filters; counts,
#' probabilities, scores, and tests remain in the source object.
#'
#' @details
#' ## Higher-order networks and generative models
#'
#' For a higher-order network, the function keeps histories whose order is
#' greater than 1. A longer history stays in the model when its next-state
#' distribution differs from a shorter history. Shorter histories also remain
#' when a longer kept history starts with them, even if their own distribution
#' matches first order.
#'
#' For a multi-order generative model, transitions come from
#' [mogen_transitions()] at the chosen or optimal order. When the optimal order
#' is `0`, there are no transitions and the result is `character(0)` unless
#' `order` is set to at least `1`. Counts and probabilities for each order
#' remain in [mogen_transitions()].
#'
#' ## Hypergeometric anomalies
#'
#' For a hypergeometric path analysis, paths are evaluated against a
#' hypergeometric null model. Over-represented paths appear first, by
#' decreasing ratio of observed to expected count, and under-represented paths
#' follow, by increasing ratio. When the analysis covers several orders, this
#' ranking holds within each order. Under-represented paths can include
#' possible paths with `observed = 0`, which [build_simplicial()] omits from a
#' pathway complex.
#'
#' ## Association rules
#'
#' Association rules represent `{A, B} => {C}` as `"A B -> C"`, placing
#' antecedent items before the arrow and consequent items after it. Rules are
#' first filtered by `min_lift` and `min_confidence`, then sorted by decreasing
#' lift and confidence. Because antecedent and consequent items together define
#' the same unordered simplex, the function keeps only the highest-lift rule
#' for each unique item set before applying `top`.
#'
#' ## Link prediction evidence
#'
#' When `evidence = TRUE` and an adjacency matrix is present, a common
#' neighbour is a node with an edge from the source and an edge to the target,
#' excluding the source and target themselves. If more than `max_evidence`
#' common neighbours qualify, the function ranks them by summed edge weight
#' from source to neighbour and neighbour to target, breaking ties by node
#' index. If no weight matrix is stored, the function falls back to the
#' adjacency matrix for that ranking.
#'
#' @param x The model or prediction object from which to extract pathways. It
#'   accepts output from [build_hon()], [build_hypa()], [build_mogen()],
#'   [association_rules()], [predict_links()], or a sequence-based network
#'   object. A network built from an association method or one-hot encoding is
#'   not accepted, and a network without stored sequences cannot be processed.
#' @param ... Extra arguments forwarded by the sequence-based network method to
#'   the extraction from the model it builds. Use `min_count`, `min_prob`, `top`,
#'   and `order` for a higher-order network, or `type` for a hypergeometric path
#'   analysis. Other methods ignore extra arguments.
#' @param min_count Sets the minimum transition count kept for a higher-order
#'   network or a multi-order generative model. The default is `1L`, which keeps
#'   all counts. Raising this value removes rarer transitions.
#' @param min_prob Sets the minimum transition probability kept for a
#'   higher-order network or a multi-order generative model. The default is `0`,
#'   which keeps all probabilities. Raising this value removes lower-probability
#'   transitions.
#' @param top Sets the maximum number of pathways kept after ranking and
#'   filtering. The default is `NULL` (all remaining pathways), except for link
#'   predictions where the default is `10L`. It is not used for a hypergeometric
#'   path analysis.
#' @param order Selects the source order to keep for a higher-order network or
#'   the Markov order to extract for a multi-order generative model. For a
#'   higher-order network, the default is `NULL` (all orders greater than 1), and
#'   order `1` returns no pathways. For a multi-order generative model, the
#'   default is `NULL` (the model's optimal order), and any order less than 1
#'   returns `character(0)`.
#' @param type Chooses which anomalies to return for a hypergeometric path
#'   analysis. The default is `"all"`, which combines over-represented and
#'   under-represented paths. `"over"` keeps only over-represented paths, and
#'   `"under"` keeps only under-represented paths.
#' @param ho_method Chooses which higher-order model to build from a
#'   sequence-based network object's stored sequences. The default is `"hon"`
#'   ([build_hon()]), and `"hypa"` ([build_hypa()]) is the alternative, each
#'   using its own defaults. The network object must contain the sequences used
#'   to build it.
#' @param min_lift Sets an additional lower bound on rule lift for association
#'   rules, applied after mining. The default is `NULL`, which applies no extra
#'   lift filter. Raising it drops weaker-lift rules before ranking and
#'   deduplication.
#' @param min_confidence Sets an additional lower bound on rule confidence for
#'   association rules, applied after mining. The default is `NULL`, which
#'   applies no extra confidence filter. Raising it drops lower-confidence rules
#'   before ranking and deduplication.
#' @param method Selects which link-prediction method's scores are extracted.
#'   The default is `NULL`, which uses the first method stored in the object.
#'   Requesting a method not present in the object returns `character(0)`.
#' @param evidence Controls whether link predictions include common neighbours
#'   between the source and target nodes. The default is `TRUE`, producing
#'   strings such as `"A cn1 cn2 -> B"` when an adjacency matrix is stored.
#'   Setting it to `FALSE`, or lacking a stored adjacency matrix, returns
#'   `"A -> B"`.
#' @param max_evidence Sets the maximum number of common neighbours attached to
#'   each link prediction when `evidence = TRUE`. The default is `3L`. When more
#'   common neighbours exist, the function keeps those with the largest summed
#'   edge weight from source to neighbour and neighbour to target.
#' @return
#' A character vector of pathway strings in arrow notation, such as
#' `"A B -> C"`, ordered as described above for `cograph::plot_simplicial()`.
#' Every method returns a character vector, and `character(0)` when no pathways
#' pass the filters.
#' @examples
#' \donttest{
#' seqs <- list(c("A","B","C","D"), c("A","B","C","A"))
#' hon <- build_hon(seqs, max_order = 3)
#' pw <- pathways(hon)
#' }
#'
#' @export
pathways <- function(x, ...) {
  UseMethod("pathways")
}


#' @describeIn pathways Higher-order edges of a HON.
#'
#' @export
pathways.net_hon <- function(x, min_count = 1L, min_prob = 0,
                             top = NULL, order = NULL, ...) {
  edges <- x$ho_edges
  if (is.null(edges) || nrow(edges) == 0L) return(character(0)) # nocov

  # Higher-order edges: from_order > 1
  ho <- edges[edges$from_order > 1L, , drop = FALSE]
  if (!is.null(order)) {
    ho <- ho[ho$from_order == order, , drop = FALSE]
  }
  if (min_count > 1L) {
    ho <- ho[ho$count >= min_count, , drop = FALSE]
  }
  if (min_prob > 0) {
    ho <- ho[ho$probability >= min_prob, , drop = FALSE]
  }
  # Rank by count descending
  ho <- ho[order(-ho$count), , drop = FALSE]
  if (!is.null(top) && nrow(ho) > top) {
    ho <- ho[seq_len(top), , drop = FALSE]
  }
  if (nrow(ho) == 0L) return(character(0))

  # Convert "A -> B -> C" path format to "A B -> C" for plot_simplicial
  # path column is already "A -> B -> C" - split into states
  vapply(ho$path, function(p) {
    parts <- trimws(strsplit(p, "->", fixed = TRUE)[[1]])
    if (length(parts) < 2L) return(p) # nocov
    sources <- paste(parts[-length(parts)], collapse = " ")
    paste(sources, "->", parts[length(parts)])
  }, character(1), USE.NAMES = FALSE)
}


#' @describeIn pathways Anomalous paths of a HYPA.
#'
#' @export
pathways.net_hypa <- function(x, type = "all", ...) {
  type <- .ho_match_arg(type, "type", c("all", "over", "under"))
  scores <- x$scores
  if (is.null(scores) || nrow(scores) == 0L) return(character(0)) # nocov

  if (type == "all") {
    anom <- rbind(x$over, x$under)
  } else if (type == "over") {
    anom <- x$over
  } else {
    anom <- x$under
  }
  if (nrow(anom) == 0L) return(character(0))

  vapply(anom$path, function(p) {
    parts <- trimws(strsplit(p, "->", fixed = TRUE)[[1]])
    if (length(parts) < 2L) return(p) # nocov
    sources <- paste(parts[-length(parts)], collapse = " ")
    paste(sources, "->", parts[length(parts)])
  }, character(1), USE.NAMES = FALSE)
}


#' @describeIn pathways Higher-order pathways of a network's sequences.
#'
#' @export
pathways.netobject <- function(x, ho_method = c("hon", "hypa"), ...) {
  ho_method <- .ho_match_arg(ho_method, "ho_method")
  if (ho_method == "hon") {
    pathways(build_hon(x), ...)
  } else {
    pathways(build_hypa(x), ...)
  }
}


#' @describeIn pathways Association rules as pathways.
#'
#' @examples
#' trans <- list(c("A","B","C"), c("A","B"), c("B","C","D"), c("A","C","D"))
#' rules <- association_rules(trans, min_support = 0.3, min_confidence = 0.3,
#'                            min_lift = 0)
#' pathways(rules)
#'
#' @export
pathways.net_association_rules <- function(x, top = NULL, min_lift = NULL,
                                           min_confidence = NULL, ...) {
  rules <- x$rules
  if (nrow(rules) == 0L) return(character(0))

  if (!is.null(min_lift)) {
    rules <- rules[rules$lift >= min_lift, , drop = FALSE]
  }
  if (!is.null(min_confidence)) {
    rules <- rules[rules$confidence >= min_confidence, , drop = FALSE]
  }
  if (nrow(rules) == 0L) return(character(0))

  rules <- rules[order(-rules$lift, -rules$confidence), , drop = FALSE]

  # Deduplicate: each rule's antecedent + consequent is a simplex (unordered).
  # {A,B} => {C} and {A,C} => {B} are the same simplex {A,B,C}.
  # Keep the highest-lift version of each unique itemset.
  itemsets <- vapply(seq_len(nrow(rules)), function(i) {
    items <- sort(unique(c(
      strsplit(rules$antecedent[i], ", ", fixed = TRUE)[[1]],
      strsplit(rules$consequent[i], ", ", fixed = TRUE)[[1]]
    )))
    paste(items, collapse = "\t")
  }, character(1))
  keep <- !duplicated(itemsets)
  rules <- rules[keep, , drop = FALSE]

  if (!is.null(top) && nrow(rules) > top) {
    rules <- rules[seq_len(top), , drop = FALSE]
  }

  vapply(seq_len(nrow(rules)), function(i) {
    ante <- gsub(", ", " ", rules$antecedent[i])
    cons <- gsub(", ", " ", rules$consequent[i])
    paste(ante, "->", cons)
  }, character(1), USE.NAMES = FALSE)
}


#' @describeIn pathways Predicted links as pathways.
#'
#' @examples
#' seqs <- data.frame(
#'   V1 = sample(LETTERS[1:5], 50, TRUE),
#'   V2 = sample(LETTERS[1:5], 50, TRUE),
#'   V3 = sample(LETTERS[1:5], 50, TRUE)
#' )
#' net <- build_network(seqs, method = "relative")
#' pred <- predict_links(net, methods = "common_neighbors")
#' pathways(pred)
#'
#' @export
pathways.net_link_prediction <- function(x, method = NULL, top = 10L,
                                          evidence = TRUE, max_evidence = 3L,
                                          ...) {
  if (is.null(method)) method <- x$methods[1]
  df <- x$predictions[x$predictions$method == method, , drop = FALSE]
  df <- df[order(-df$score), , drop = FALSE]

  if (!is.null(top) && nrow(df) > top) {
    df <- df[seq_len(top), , drop = FALSE]
  }
  if (nrow(df) == 0L) return(character(0))

  # Simple mode: just "from -> to"
  if (!isTRUE(evidence) || is.null(x$adjacency)) {
    return(paste(df$from, "->", df$to))
  }

  # Evidence mode: include common neighbors as structural bridge
  A <- x$adjacency
  nodes <- x$nodes

  vapply(seq_len(nrow(df)), function(i) {
    from_idx <- match(df$from[i], nodes)
    to_idx <- match(df$to[i], nodes)

    # Common neighbors: reachable from source AND reaching target
    from_out <- A[from_idx, ] > 0
    to_in <- A[, to_idx] > 0
    cn_mask <- from_out & to_in
    cn_mask[from_idx] <- FALSE
    cn_mask[to_idx] <- FALSE
    cn_indices <- which(cn_mask)
    cn_nodes <- nodes[cn_indices]

    if (length(cn_nodes) > max_evidence) {
      # Rank by the summed weight of the edges from the source and to the
      # target; ties by node order. The 0/1 adjacency made every bridge tie,
      # so node order alone decided. An older result that keeps no
      # weights falls back to it.
      W <- x$weights %||% A
      cn_weights <- W[from_idx, cn_indices] + W[cn_indices, to_idx]
      keep <- order(-cn_weights, cn_indices)[seq_len(max_evidence)]
      cn_nodes <- cn_nodes[keep]
    }

    sources <- c(df$from[i], cn_nodes)
    paste(paste(sources, collapse = " "), "->", df$to[i])
  }, character(1), USE.NAMES = FALSE)
}


#' @describeIn pathways Transitions of a MOGen at one order.
#'
#' @export
pathways.net_mogen <- function(x, order = NULL, min_count = 1L,
                               min_prob = 0, top = NULL, ...) {
  if (is.null(order)) order <- x$optimal_order
  if (order < 1L) return(character(0))

  trans <- mogen_transitions(x, order = order)
  if (is.null(trans) || nrow(trans) == 0L) return(character(0)) # nocov

  if (min_count > 1L) {
    trans <- trans[trans$count >= min_count, , drop = FALSE] # nocov
  }
  if (min_prob > 0) {
    trans <- trans[trans$probability >= min_prob, , drop = FALSE]
  }
  trans <- trans[order(-trans$count), , drop = FALSE]
  if (!is.null(top) && nrow(trans) > top) {
    trans <- trans[seq_len(top), , drop = FALSE] # nocov
  }
  if (nrow(trans) == 0L) return(character(0)) # nocov

  vapply(trans$path, function(p) {
    parts <- trimws(strsplit(p, "->", fixed = TRUE)[[1]])
    if (length(parts) < 2L) return(p) # nocov
    sources <- paste(parts[-length(parts)], collapse = " ")
    paste(sources, "->", parts[length(parts)])
  }, character(1), USE.NAMES = FALSE)
}
