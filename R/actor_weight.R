# ---- Actor weighting and shared scaling ----
#
# build_network(actor_weight =) reweights each actor's counts before the
# weights are formed, and build_network(scaling_scope = "all") scales a
# grouped network's weights on one scale. Both are applied after the plain
# (pooled, unscaled) networks are estimated (.shape_networks()), and the
# resampling verbs reproduce them with the same helpers on every shuffle and
# resample, so a network and its null are built the same way.
#
# A network on a shared scale carries `$shared_scale` (its group's name and
# the unscaled weights of every group of its build). The field name must not
# start with "scaling": `net$scaling` would partially match it when the
# network has no scaling.


#' The weight an actor's transitions get under a weighting rule
#'
#' `n` holds counts (a vector, or an actors x states matrix for a relative
#' network, whose rows are weighted separately). `"pooled"` keeps the counts
#' (every transition counts once), `"icc"` is the Kish effective size
#' `n / (1 + (n - 1) * rho)` (Kish, 1965), bounded by `1 / rho`, `"sqrt"` is
#' `sqrt(n)` and `"equal"` gives every actor with data the same weight. An
#' actor with no transitions gets weight 0.
#' @param n Non-negative counts.
#' @param rule One of "pooled", "icc", "sqrt", "equal".
#' @param rho Intraclass correlation, recycled over `n` (a matrix of the same
#'   shape for a per-state rho).
#' @return Weights of the shape of `n`.
#' @noRd
.actor_unit_weight <- function(n, rule, rho = 0) {
  w <- switch(rule,
    pooled = n,
    icc = n / (1 + (n - 1) * rho),
    sqrt = sqrt(n),
    equal = (n > 0) * 1
  )
  w[n <= 0] <- 0
  w
}


#' How a count network's cells are weighted and normalised
#'
#' @param method The count method the network is resampled by
#'   (.resampling_method()).
#' @param params The network's params.
#' @param n_states Number of states.
#' @return list(by_row, normalize, pair_cells): a relative network weights
#'   its actors row by row; `normalize` says whether the finished weights are
#'   row-normalised (relative, and one-hot co-occurrence of type "relative");
#'   `pair_cells` marks the row-major cells that count an actor's data, the
#'   upper triangle with the diagonal for co-occurrence (each pair is stored
#'   in two mirrored cells), every cell otherwise.
#' @noRd
.count_kind <- function(method, params, n_states) {
  is_cooc <- identical(method, "co_occurrence")
  # cell (r - 1) * k + j holds row r, column j
  row_of <- rep(seq_len(n_states), each = n_states)
  col_of <- rep(seq_len(n_states), times = n_states)
  list(by_row = identical(method, "relative"),
       normalize = .counts_are_relative(method, params),
       pair_cells = if (is_cooc) col_of >= row_of else rep(TRUE, n_states^2))
}


#' Actor-weighted counts of one network
#'
#' Each actor's counts are multiplied by weight / data, then rescaled so the
#' network keeps its total (a relative network: each row keeps its total; a
#' co-occurrence network: its total of pairs), which leaves the counts on
#' the scale of counts. Under `"pooled"` every factor is 1.
#' @param units Actors x n_states^2 counts, cells flattened row-major (as
#'   .precompute_per_sequence() returns them).
#' @param rule Weighting rule (see .actor_unit_weight()).
#' @param icc NULL, a scalar rho, or one rho per state when `by_row`.
#' @param n_states Number of states.
#' @param by_row Weight the actors row by row (relative networks).
#' @param pair_cells Logical over the cells: those that count an actor's
#'   data when weighting whole actors.
#' @return A numeric vector of n_states^2 weighted counts, row-major.
#' @noRd
.actor_weighted_flat <- function(units, rule, icc, n_states, by_row,
                                 pair_cells = rep(TRUE, n_states^2)) {
  units <- as.matrix(units)
  rho <- if (identical(rule, "icc")) icc else 0
  if (by_row) {
    state_of_cell <- rep(seq_len(n_states), each = n_states)
    indicator <- outer(state_of_cell, seq_len(n_states), "==") * 1
    n <- units %*% indicator
    rho_mat <- matrix(rho, nrow(n), n_states, byrow = TRUE)
    w <- .actor_unit_weight(n, rule, rho_mat)
    factor <- ifelse(n > 0, w / n, 0)
    tot_n <- colSums(n)
    tot_w <- colSums(w)
    keep_total <- ifelse(tot_w > 0, tot_n / tot_w, 0)
    factor <- sweep(factor, 2L, keep_total, "*")
    colSums(units * factor[, state_of_cell, drop = FALSE])
  } else {
    n <- rowSums(units[, pair_cells, drop = FALSE])
    w <- .actor_unit_weight(n, rule, rho)
    keep_total <- if (sum(w) > 0) sum(n) / sum(w) else 0
    factor <- ifelse(n > 0, w / n, 0) * keep_total
    colSums(units * factor)
  }
}


#' Intraclass correlation of actors within groups, by moments
#'
#' The Pearson chi-square moment estimator of bayes_certainty() (Brier,
#' 1980; Koehler & Wilson, 1986), pooled over strata: each group's actors
#' are compared with that group's own proportions, so a difference between
#' groups is not read as clustering of actors. Under rho, a stratum's
#' statistic has expectation (C_s - 1) * sum(w + rho * w * (n - 1)), with
#' w = 1 - n / N_s and C_s the destinations the stratum holds; summing the
#' strata gives one equation for rho, truncated to the interval from 0 to 1. One stratum is
#' .ct_moment_icc().
#' @param tables List of actors x destinations count matrices (same
#'   columns), one per group.
#' @return A scalar between 0 and 1; 0 when clustering cannot be seen.
#' @noRd
.moment_icc_strata <- function(tables) {
  parts <- vapply(tables, function(N) {
    N <- N[rowSums(N) > 0, colSums(N) > 0, drop = FALSE]
    n <- rowSums(N)
    total <- sum(n)
    df <- ncol(N) - 1
    if (df < 1 || nrow(N) < 2L) return(c(x2 = 0, base = 0, spread = 0))
    expected <- outer(n, colSums(N) / total)
    w <- 1 - n / total
    c(x2 = sum((N - expected)^2 / expected), base = df * sum(w),
      spread = df * sum(w * (n - 1)))
  }, numeric(3L))
  totals <- rowSums(parts)
  # every actor left the state once, or one actor per group: not seen
  if (totals[["spread"]] <= 0) return(0)
  rho <- (totals[["x2"]] - totals[["base"]]) / totals[["spread"]]
  min(max(rho, 0), 1)
}


#' Intraclass correlation of a network's actors, per state or overall
#'
#' A relative network gets one rho per state, from its actors x
#' destinations tables; counts get one rho over their pair cells.
#' @param tables List of actors x n_states^2 counts (row-major cells), one
#'   per group.
#' @param kind .count_kind() of the network.
#' @return A named numeric vector (one per state) or a scalar.
#' @noRd
.actor_weight_icc <- function(tables, n_states, kind, states) {
  if (kind$by_row) {
    vapply(seq_len(n_states), function(r) {
      cells <- (r - 1L) * n_states + seq_len(n_states)
      .moment_icc_strata(lapply(tables, function(t) t[, cells, drop = FALSE]))
    }, numeric(1L)) |> stats::setNames(states)
  } else {
    .moment_icc_strata(lapply(tables, function(t) {
      t[, kind$pair_cells, drop = FALSE]
    }))
  }
}


#' Re-estimate rho for resampled or shuffled groups
#'
#' rho depends on the group labels, so a shuffle or a resample estimates it
#' again from the tables it drew; the groups it leaves alone enter at their
#' observed tables. At the observed tables this is the network's own rho.
#' @param aw A network's `$actor_weight`.
#' @param tables Named list of the redrawn actors x cells tables, named by
#'   the groups they replace.
#' @return rho, or NULL when the rule does not use it.
#' @noRd
.reestimate_rho <- function(aw, tables, kind, n_states) {
  if (!identical(aw$rule, "icc")) return(NULL)
  # in the build's order of groups: another order of summation rounds
  # differently, and the observed rows would not give the network's own rho
  all_tables <- aw$tables
  all_tables[names(tables)] <- tables
  .actor_weight_icc(unname(all_tables), n_states, kind, names(aw$icc))
}


#' The columns whose values are the actors a network's counts are weighted by
#'
#' The network's own `actor` (the column build_network() was given), or for
#' wide data its id column.
#' @noRd
.weight_actor_columns <- function(net) {
  cols <- net$build_args$actor %||% .param_get(net$params, "id") %||%
    .param_get(net$params, "id_col")
  if (is.null(cols)) {
    stop(errorCondition(paste0(
      "`actor_weight` needs the actors: build the network with `actor = ` ",
      "naming the column that identifies them."),
      class = "nestimate_bad_input", call = NULL))
  }
  cols
}


#' One actor id per resampling unit of a network
#'
#' @param net A netobject.
#' @param cols The actor column(s); several are joined into one id.
#' @param n_rows The number of units (rows of its per-sequence counts).
#' @param label Name of the network, for messages.
#' @return A character vector of length `n_rows`.
#' @noRd
.weight_actor_ids <- function(net, cols, n_rows, label) {
  ids <- lapply(cols, function(col) {
    .permutation_block_ids(net, col, n_rows, label)
  })
  if (length(ids) == 1L) ids[[1L]] else do.call(paste, c(ids, sep = "\x1f"))
}


#' The count method of a network whose weights are sums of per-unit counts
#'
#' @return The method name, or NULL for a network that is not (association,
#'   attention, latency, an mcml layer combined by a mean, ...).
#' @noRd
.summed_count_method <- function(net) {
  method <- .resampling_method(.resolve_method_alias(net$method), net$params)
  summed <- method %in% c("relative", "frequency", "co_occurrence") &&
    identical(.param_get(net$params, "aggregation", "sum"), "sum") &&
    is.data.frame(net$data) && ncol(net$data) > 0L
  if (summed) method
}


#' Per-sequence counts, their actors and the count kind of a network
#'
#' @param cols Actor columns, or NULL when no actor weighting is needed.
#' @return list(trans, ids, kind, method).
#' @noRd
.count_units <- function(net, cols, label) {
  method <- .summed_count_method(net)
  states <- net$nodes$label
  data <- .resampling_transition_data(net$data, net$metadata, net$params)
  trans <- .precompute_per_sequence(data, method, net$params, states)
  list(trans = trans,
       ids = if (!is.null(cols)) .weight_actor_ids(net, cols, nrow(trans), label),
       kind = .count_kind(method, net$params, length(states)),
       method = method)
}


#' Recount the plain networks of a build from their per-sequence counts
#'
#' The weights a shuffle or resample rebuilds come from the per-sequence
#' counts, so the observed weights are formed from the same counts (with
#' the same summation): an identity shuffle then reproduces them exactly,
#' and rounding cannot break a tie that a rank scaling would read. With a
#' weighting rule other than "pooled", each actor's counts are reweighted;
#' with `rule = "icc"`, rho is estimated within groups from all networks
#' together (.moment_icc_strata()).
#' A network that is not counted (association, attention, ...) is returned
#' as it is, unless a weighting rule asks for counts.
#' @return The networks; reweighted ones carry `$actor_weight`.
#' @noRd
.recount_networks <- function(nets, rule) {
  weighting <- !identical(rule, "pooled")
  labels <- names(nets) %||% rep("the network", length(nets))
  group_names <- names(nets) %||% "network"
  methods <- lapply(nets, .summed_count_method)
  if (weighting) {
    counted <- !vapply(methods, is.null, logical(1L))
    if (!all(counted)) {
      stop(errorCondition(sprintf(paste0(
        "`actor_weight` reweights counts, so it needs a network built from ",
        "sequences by method \"relative\", \"frequency\" or ",
        "\"co_occurrence\" (this one is \"%s\")."),
        nets[[which(!counted)[1L]]]$method),
        class = "nestimate_bad_input", call = NULL))
    }
    inverse_length <- vapply(nets, function(net) {
      isTRUE(.param_get(net$params, "weighted", FALSE))
    }, logical(1L))
    if (any(inverse_length)) {
      stop(errorCondition(paste0(
        "`actor_weight` counts each actor's transitions, which ",
        "`weighted = TRUE` has already divided by sequence length; use one ",
        "or the other."),
        class = "nestimate_bad_input", call = NULL))
    }
    states <- nets[[1L]]$nodes$label
    if (!all(vapply(nets, function(net) identical(net$nodes$label, states),
                    logical(1L)))) {
      stop(errorCondition(
        "`actor_weight` needs every group's network on the same states.",
        class = "nestimate_bad_input", call = NULL))
    }
  }
  cols <- if (weighting) .weight_actor_columns(nets[[1L]])
  parts <- Map(function(net, method, label) {
    if (!is.null(method)) .count_units(net, cols, label)
  }, nets, methods, labels)
  # each group's actors x cells table; an actor in two groups is two rows
  tables <- if (weighting) {
    stats::setNames(lapply(parts, function(part) {
      rowsum(part$trans, part$ids, reorder = FALSE)
    }), group_names)
  }
  icc <- if (identical(rule, "icc")) {
    if (sum(vapply(tables, nrow, integer(1L))) < 2L) {
      stop(errorCondition(
        "`actor_weight = \"icc\"` needs at least 2 actors.",
        class = "nestimate_bad_actor", call = NULL))
    }
    .actor_weight_icc(tables, length(nets[[1L]]$nodes$label),
                      parts[[1L]]$kind, nets[[1L]]$nodes$label)
  }
  Map(function(net, part, group) {
    if (is.null(part)) return(net)
    n_states <- length(net$nodes$label)
    flat <- if (weighting) {
      .actor_weighted_flat(tables[[group]], rule, icc, n_states,
                           part$kind$by_row, part$kind$pair_cells)
    } else {
      colSums(part$trans)
    }
    W <- .postprocess_counts(flat, n_states, part$kind$normalize, NULL, 0)
    dimnames(W) <- dimnames(net$weights)
    # pooled counts stay whole numbers, stored as the estimator stored them
    if (!weighting && is.integer(net$weights)) storage.mode(W) <- "integer"
    net$weights <- W
    if (weighting) {
      net$actor_weight <- c(
        list(rule = rule, actor = cols, icc = icc),
        # rho is estimated again on every shuffle and resample, from every
        # group's actors: each network carries them all
        if (identical(rule, "icc")) list(group = group, tables = tables))
    }
    net
  }, nets, parts, group_names)
}


#' Scale several weight matrices on one scale
#'
#' The scalings that read a range or an order ("max", "minmax", "rank") are
#' taken over the cells of all matrices together; "normalize" is row-wise,
#' so it is the same on one scale as on several. Steps are applied in the
#' order given, as .apply_scaling() does. Matrices may differ in size.
#' @param mats A list of weight matrices.
#' @return The list, scaled.
#' @noRd
.joint_scaling <- function(mats, scaling, include_zeros = FALSE) {
  if (is.null(scaling)) return(mats)
  sizes <- lengths(mats)
  Reduce(function(current, step) {
    if (identical(step, "normalize")) {
      return(lapply(current, .apply_scaling, scaling = step,
                    include_zeros = include_zeros))
    }
    # one row holding every cell: the range, maximum and ranks of all
    one_row <- matrix(unlist(lapply(current, as.vector), use.names = FALSE),
                      nrow = 1L)
    scaled <- .apply_scaling(one_row, step, include_zeros = include_zeros)
    pieces <- split(as.vector(scaled), rep(seq_along(current), sizes))
    Map(function(mat, values) {
      mat[] <- values
      mat
    }, current, pieces)
  }, scaling, mats)
}


#' Set a network's weights and threshold them, as build_network() does
#' @noRd
.set_network_weights <- function(net, W, scaling, threshold) {
  # a row-wise scaling of an undirected network can make it asymmetric
  if (!isTRUE(net$directed) && !isSymmetric(unname(W))) net$directed <- TRUE
  if (threshold > 0) W[abs(W) < threshold] <- 0
  net$weights <- W
  net$edges <- .extract_edges_from_matrix(W, directed = net$directed)
  net$n_edges <- nrow(net$edges)
  # `[<-` with list(): `$<-` NULL would drop the element
  net["scaling"] <- list(scaling)
  net$threshold <- threshold
  net
}


#' Refresh the predictability a network computed from its first weights
#' @noRd
.refresh_predictability <- function(net) {
  if (is.null(net$predictability)) return(net)
  pred <- predictability(net)
  net$predictability <- stats::setNames(pred$R2, pred$node)
  net
}


#' Reweight actors and scale the plain networks of a build_network() call
#'
#' @param raw The pooled, unscaled, unthresholded, unlabelled result: a
#'   netobject or a netobject_group.
#' @param labels build_network()'s `labels`, applied last: the counts are
#'   recounted on the states the data hold.
#' @return `raw`, reweighted, scaled, thresholded and labelled. With
#'   `scaling_scope = "all"`, every network of a group carries
#'   `$shared_scale`: its group name and the unscaled weights of every group,
#'   from which the resampling verbs rebuild the shared scale.
#' @noRd
.shape_networks <- function(raw, scaling, threshold, scaling_scope,
                            actor_weight, labels = NULL) {
  .check_scaling(scaling)
  .assert("`threshold` must be a single number of at least 0" =
            is.numeric(threshold) && length(threshold) == 1L &&
            threshold >= 0)
  grouped <- inherits(raw, "netobject_group")
  nets <- if (grouped) unclass(raw) else list(raw)
  multilevel <- inherits(raw, "netobject_ml") ||
    any(vapply(nets, function(net) {
      inherits(net, "netobject_ml") || is.character(net$level)
    }, logical(1L)))
  if (multilevel) {
    stop(errorCondition(paste0(
      "`scaling_scope` and `actor_weight` are not available for a ",
      "multilevel (`level =`) network."),
      class = "nestimate_bad_input", call = NULL))
  }
  # only a scaling that reads a range or an order differs on one scale
  joint <- grouped && identical(scaling_scope, "all") && length(nets) > 1L &&
    any(scaling != "normalize")
  if (joint && any(vapply(nets, function(net) identical(net$method, "latency"),
                          logical(1L)))) {
    stop(errorCondition(paste0(
      "`scaling_scope = \"all\"` is not available for latency networks: ",
      "their stability test reads the unscaled speed score."),
      class = "nestimate_bad_input", call = NULL))
  }
  nets <- .recount_networks(nets, actor_weight)
  include_zeros <- .scaling_includes_zeros(nets[[1L]]$method)
  plain <- lapply(nets, `[[`, "weights")
  scaled <- if (joint) {
    .joint_scaling(plain, scaling, include_zeros)
  } else if (is.null(scaling)) {
    plain
  } else {
    lapply(plain, .apply_scaling, scaling = scaling,
           include_zeros = include_zeros)
  }
  nets <- Map(.set_network_weights, nets, scaled,
              MoreArgs = list(scaling = scaling, threshold = threshold))
  if (!is.null(labels)) nets <- lapply(nets, .apply_node_labels, labels)
  nets <- lapply(nets, .refresh_predictability)
  if (joint) {
    # stored under the final (display) labels, as the weights are
    plain <- Map(function(W, net) {
      dimnames(W) <- dimnames(net$weights)
      W
    }, plain, nets)
    names(plain) <- names(raw)
    nets <- Map(function(net, group) {
      net$shared_scale <- list(group = group, weights = plain)
      net
    }, nets, names(raw))
  }
  if (!grouped) return(nets[[1L]])
  out <- raw
  out[seq_along(nets)] <- nets
  if (joint) attr(out, "scaling_scope") <- "all"
  out
}


#' The networks a shared scale holds at their observed weights
#'
#' Two networks compared on a shared scale must come from one build: same
#' scaling, same threshold and the same stored unscaled weights of every
#' group. The groups other than theirs are not resampled, so they enter the
#' shared scale at their observed weights; one network resampled alone
#' holds every other group.
#' @return A list of matrices (empty when the scale is not shared).
#' @noRd
.held_scale_peers <- function(x, y = NULL) {
  sx <- x[["shared_scale"]]
  if (is.null(y)) {
    if (is.null(sx)) return(list())
    return(sx$weights[setdiff(names(sx$weights), sx$group)])
  }
  sy <- y[["shared_scale"]]
  if (is.null(sx) && is.null(sy)) return(list())
  same_build <- !is.null(sx) && !is.null(sy) &&
    identical(x$scaling, y$scaling) && identical(x$threshold, y$threshold) &&
    identical(sx$weights, sy$weights) && !identical(sx$group, sy$group)
  if (!same_build) {
    stop(errorCondition(paste0(
      "These networks were scaled on a scale shared with other groups ",
      "(`scaling_scope = \"all\"`): compare two groups of the same ",
      "build_network() call."),
      class = "nestimate_bad_input", call = NULL))
  }
  sx$weights[setdiff(names(sx$weights), c(sx$group, sy$group))]
}


#' Scale and threshold one or two shuffled or resampled networks
#'
#' Applies the networks' own scaling and threshold: on the shared scale with
#' `peers` when the networks were built with `scaling_scope = "all"`, each on
#' its own otherwise.
#' @param mats List of unscaled weight matrices.
#' @param nets The networks they reproduce (same length).
#' @param peers Unscaled matrices held at their observed values.
#' @return The list of finished matrices.
#' @noRd
.finish_shuffled <- function(mats, nets, peers, include_zeros) {
  joint <- !is.null(nets[[1L]][["shared_scale"]]) &&
    !is.null(nets[[1L]][["scaling"]])
  if (joint) {
    mats <- .joint_scaling(c(mats, peers), nets[[1L]][["scaling"]],
                           include_zeros)[seq_along(mats)]
  } else {
    mats <- Map(function(mat, net) {
      if (is.null(net[["scaling"]])) mat else
        .apply_scaling(mat, net[["scaling"]], include_zeros = include_zeros)
    }, mats, nets)
  }
  Map(function(mat, net) {
    if (net$threshold > 0) mat[abs(mat) < net$threshold] <- 0
    mat
  }, mats, nets)
}


#' The two networks of a permutation shuffle
#'
#' Turns two sets of rows of the pooled per-sequence counts into the two
#' networks they make, built as the observed networks were: counts summed
#' (or reweighted by actor, with the networks' own rho), normalised, scaled
#' (on the shared scale when there is one) and thresholded, then
#' `transform`ed. Under `actor_weight = "icc"`, rho is estimated again
#' from the two shuffled groups (and the observed tables of any other group
#' of the build), so the statistic is a fixed function of the labels and
#' the test stays exact. At the observed rows it returns the observed
#' networks.
#' @param ctx list(pooled, weight_ids, actor_weight, groups, kind, n_nodes,
#'   nets, peers, include_zeros, transform); `groups` names the two sides'
#'   groups in the actor-weighting record.
#' @param rows_x,rows_y Row indices (positive, negative or logical) into
#'   `ctx$pooled`.
#' @return list(mat_x, mat_y, diff); `diff` is column-major.
#' @noRd
.shuffled_pair <- function(ctx, rows_x, rows_y) {
  aw <- ctx$actor_weight
  counts <- if (is.null(aw)) {
    list(colSums(ctx$pooled[rows_x, , drop = FALSE]),
         colSums(ctx$pooled[rows_y, , drop = FALSE]))
  } else {
    tables <- lapply(list(rows_x, rows_y), function(rows) {
      rowsum(ctx$pooled[rows, , drop = FALSE], ctx$weight_ids[rows],
             reorder = FALSE)
    })
    names(tables) <- ctx$groups
    icc <- .reestimate_rho(aw, tables, ctx$kind, ctx$n_nodes)
    lapply(tables, .actor_weighted_flat, rule = aw$rule, icc = icc,
           n_states = ctx$n_nodes, by_row = ctx$kind$by_row,
           pair_cells = ctx$kind$pair_cells)
  }
  mats <- lapply(counts, .postprocess_counts, n_nodes = ctx$n_nodes,
                 is_relative = ctx$kind$normalize, scaling = NULL,
                 threshold = 0)
  mats <- .finish_shuffled(unname(mats), ctx$nets, ctx$peers,
                           include_zeros = ctx$include_zeros)
  mat_x <- ctx$transform(mats[[1L]])
  mat_y <- ctx$transform(mats[[2L]])
  list(mat_x = mat_x, mat_y = mat_y,
       diff = as.vector(mat_x) - as.vector(mat_y))
}


#' Refuse two networks whose weights were shaped differently
#'
#' A test compares two networks built the same way; their actor weighting
#' (rule, actor column, and under "icc" the build's actors) and shared scale
#' must agree.
#' @noRd
.check_same_shaping <- function(x, y) {
  ax <- x$actor_weight
  ay <- y$actor_weight
  fields <- c("rule", "actor", "tables")
  # under "icc" each network carries every group's actors; two of them must
  # be two different groups of one build
  same <- identical(ax[fields], ay[fields]) &&
    (is.null(ax$tables) || !identical(ax$group, ay$group))
  if (!same) {
    stop(errorCondition(paste0(
      "The two networks weight their actors differently (`actor_weight`); ",
      "build both in one build_network() call with `group =`."),
      class = "nestimate_bad_input", call = NULL))
  }
  .held_scale_peers(x, y)
  invisible(NULL)
}


#' Whether a network's weights were reweighted or put on a shared scale
#' @noRd
.is_shaped <- function(net) {
  is.list(net) && (!is.null(net[["actor_weight"]]) ||
                     !is.null(net[["shared_scale"]]))
}


#' Refuse a reweighted or jointly scaled network in a verb that cannot
#' reproduce it
#'
#' The verb would rebuild pooled or separately scaled networks from the data
#' and compare them with a network that is neither.
#' @param what "any" refuses both settings; "actor_weight" only reweighted
#'   networks (for verbs that read counts, not scaled weights).
#' @noRd
.refuse_shaped_network <- function(x, verb, what = c("any", "actor_weight")) {
  what <- match.arg(what)
  nets <- if (inherits(x, "netobject_group")) unclass(x) else list(x)
  shaped <- vapply(nets, function(net) {
    if (identical(what, "any")) .is_shaped(net) else
      is.list(net) && !is.null(net[["actor_weight"]])
  }, logical(1L))
  if (any(shaped)) {
    stop(errorCondition(sprintf(paste0(
      "%s does not reproduce `actor_weight`%s; build the network without ",
      "%s, or use permutation() or bootstrap_network()."), verb,
      if (identical(what, "any")) " or `scaling_scope = \"all\"`" else "",
      if (identical(what, "any")) "them" else "it"),
      class = "nestimate_unsupported_setting", call = NULL))
  }
  invisible(NULL)
}


# ---- Equal actor counts (`equal_actors =`) ----

#' Subsets per statistic under `equal_actors`
#'
#' Every statistic (the observed one and each shuffle's) is taken over this
#' many subsets of actors.
#' @noRd
.EQUAL_ACTOR_SUBSETS <- 200L


#' The actor column `equal_actors` draws
#'
#' `actor` if given, otherwise the column the network was built with. One
#' column only; under `actor_weight` it must be the weighting actor, so a
#' drawn actor is a weighted actor.
#' @noRd
.equal_actor_column <- function(x, actor, verb) {
  col <- actor %||% x$build_args$actor %||% .param_get(x$params, "id") %||%
    .param_get(x$params, "id_col")
  if (is.null(col)) {
    stop(errorCondition(sprintf(paste0(
      "%s with `equal_actors` draws actors: give `actor = ` or build the ",
      "network with `actor = `."), verb),
      class = "nestimate_bad_actor", call = NULL))
  }
  if (length(col) != 1L) {
    stop(errorCondition(sprintf(paste0(
      "%s with `equal_actors` draws actors of one column, not nested ",
      "levels."), verb),
      class = "nestimate_bad_actor", call = NULL))
  }
  aw <- x$actor_weight
  if (!is.null(aw) && !identical(aw$actor, col)) {
    stop(errorCondition(sprintf(paste0(
      "%s with `equal_actors` draws the actors the network is weighted by ",
      "(`%s`), not `%s`."), verb, paste(aw$actor, collapse = ", "), col),
      class = "nestimate_bad_actor", call = NULL))
  }
  col
}


#' Set up the equal-size statistic of a permutation
#'
#' The actors of both networks, each with a fixed random priority in each of
#' .EQUAL_ACTOR_SUBSETS subsets, drawn once. Under any labelling, subset m
#' takes from each side its `size` actors of highest priority in m. The
#' priorities do not depend on the labels, so the statistic is a fixed
#' function of them and the permutation test stays exact.
#' @param ctx The .shuffled_pair() context of the two networks.
#' @param block_ids Actor of each row of `ctx$pooled`.
#' @param is_x Observed side of each row.
#' @param contrast "mean" or "max".
#' @return list(ctx, first_row, size, priority, contrast, observed_side).
#' @noRd
.equal_actor_setup <- function(ctx, block_ids, is_x, contrast) {
  actors <- unique(block_ids)
  first_row <- match(actors, block_ids)
  side <- is_x[first_row]
  crossed <- vapply(split(is_x, factor(block_ids, levels = actors)),
                    function(s) length(unique(s)) > 1L, logical(1L))
  if (any(crossed)) {
    stop(errorCondition(sprintf(paste0(
      "`equal_actors` draws whole actors from each group; %d actor(s) have ",
      "data in both."), sum(crossed)),
      class = "nestimate_bad_actor", call = NULL))
  }
  size <- min(sum(side), sum(!side))
  if (size < 2L) {
    stop(errorCondition(
      "`equal_actors` needs at least 2 actors in each group.",
      class = "nestimate_bad_actor", call = NULL))
  }
  # one row per actor: a drawn actor brings all its sequences
  actor_ctx <- ctx
  actor_ctx$pooled <- rowsum(ctx$pooled, block_ids, reorder = FALSE)
  if (!is.null(ctx$weight_ids)) actor_ctx$weight_ids <- actors
  n_subsets <- .EQUAL_ACTOR_SUBSETS
  list(ctx = actor_ctx, first_row = first_row, size = size,
       priority = matrix(stats::runif(n_subsets * length(actors)),
                         n_subsets, length(actors)),
       contrast = contrast, observed_side = side)
}


#' The equal-size difference of two networks under one labelling
#'
#' @param eq .equal_actor_setup() result.
#' @param side Logical, one per actor: TRUE on the first network's side.
#' @return The per-cell statistic (column-major): the mean of the subsets'
#'   differences, or for "max" the difference of largest size, sign kept.
#' @noRd
.equal_actor_stat <- function(eq, side) {
  pick <- function(on_side) {
    ids <- which(on_side)
    matrix(vapply(seq_len(nrow(eq$priority)), function(m) {
      ids[order(eq$priority[m, ids])[seq_len(eq$size)]]
    }, integer(eq$size)), nrow = eq$size)
  }
  px <- pick(side)
  py <- pick(!side)
  diffs <- vapply(seq_len(ncol(px)), function(m) {
    .shuffled_pair(eq$ctx, px[, m], py[, m])$diff
  }, numeric(eq$ctx$n_nodes^2))
  diffs <- matrix(diffs, ncol = ncol(px))
  if (identical(eq$contrast, "mean")) return(rowMeans(diffs))
  diffs[cbind(seq_len(nrow(diffs)),
              max.col(abs(diffs), ties.method = "first"))]
}


#' The actor count every group of a bootstrap is drawn to
#'
#' The smallest group's number of actors in `col`, for networks counted
#' from sequences.
#' @return A whole number of at least 2.
#' @noRd
.equal_actor_size <- function(x, col) {
  counts <- vapply(names(x), function(g) {
    net <- x[[g]]
    if (is.null(.summed_count_method(net))) {
      .refuse_equal_actors("mean", sprintf("method \"%s\"", net$method))
    }
    n_rows <- nrow(.count_units(net, NULL, g)$trans)
    length(unique(.permutation_block_ids(net, col, n_rows, g)))
  }, integer(1L))
  if (min(counts) < 2L) {
    stop(errorCondition(sprintf(
      "`equal_actors` needs at least 2 actors in each group (%s has %d).",
      names(counts)[which.min(counts)], min(counts)),
      class = "nestimate_bad_actor", call = NULL))
  }
  min(counts)
}
