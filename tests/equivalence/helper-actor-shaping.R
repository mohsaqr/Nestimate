# Reference side of the tests of build_network(actor_weight =, scaling_scope =) and of equal_actors in permutation()
# and bootstrap_network(). Base R and stats only: nothing here calls Nestimate. The references are written from the
# published formulas (Kish 1965; Brier 1980) on one small count matrix per actor, and the resampling tests list
# every shuffle or resample of a few actors instead of replaying the package's random stream.

#' A long event log: every actor has `n_sessions` sessions of very different lengths
#'
#' @param sizes Named vector: the number of actors in each group.
#' @param states The states; each group draws them with its own probabilities.
#' @param lens Session lengths to draw from.
#' @param n_sessions Sessions per actor.
#' @param seed Seed of the draw (the input only).
#' @return A data frame `actor`, `session`, `grp`, `step`, `action`.
aw_log <- function(sizes, states = c("A", "B", "C"), lens = c(6L, 15L, 40L), n_sessions = 1L, seed = 1L) {
  set.seed(seed)
  actors <- data.frame(actor = sprintf("a%03d", seq_len(sum(sizes))), grp = rep(names(sizes), sizes),
                       stringsAsFactors = FALSE)
  rows <- lapply(seq_len(nrow(actors)), \(i) {
    taste <- stats::rgamma(length(states), 2)
    do.call(rbind, lapply(seq_len(n_sessions), \(s) {
      len <- lens[sample.int(length(lens), 1L)]
      data.frame(actor = actors$actor[i], session = sprintf("%s_%d", actors$actor[i], s), grp = actors$grp[i],
                 step = seq_len(len), action = sample(states, len, replace = TRUE, prob = taste),
                 stringsAsFactors = FALSE)
    }))
  })
  do.call(rbind, rows)
}

#' One row per transition of a log: consecutive events of one session
aw_transitions <- function(log) {
  log <- log[order(log$session, log$step), ]
  last <- nrow(log)
  same <- log$session[-1L] == log$session[-last]
  data.frame(actor = log$actor[-last], grp = log$grp[-last], from = log$action[-last],
             to = log$action[-1L], stringsAsFactors = FALSE)[same, ]
}

#' Every actor's own count matrix (from in rows), named by actor, actors in order of appearance
#'
#' @param method `"relative"` or `"frequency"`: transitions. `"co_occurrence"`: unordered pairs of positions of one
#'   session, n_a * n_b for two states and n_a * (n_a - 1) / 2 for one state with itself, in both mirrored cells.
aw_counts <- function(log, states, method) {
  by_actor <- split(log, factor(log$actor, levels = unique(log$actor)))
  if (!identical(method, "co_occurrence")) {
    return(lapply(by_actor, \(one) {
      moves <- aw_transitions(one)
      unclass(table(factor(moves$from, states), factor(moves$to, states)))
    }))
  }
  lapply(by_actor, \(one) {
    sessions <- lapply(split(one$action, one$session), \(actions) {
      n <- as.vector(table(factor(actions, states)))
      pairs <- outer(n, n)
      diag(pairs) <- n * (n - 1) / 2
      dimnames(pairs) <- list(states, states)
      pairs
    })
    Reduce(`+`, sessions)
  })
}

#' The weight of an actor with `n` observations (Kish 1965 for "icc")
aw_weight <- function(n, rule, rho = 0) {
  if (n == 0) return(0)
  switch(rule, pooled = n, sqrt = sqrt(n), equal = 1, icc = n / (1 + (n - 1) * rho))
}

#' The moment estimate of the intraclass correlation from stats::chisq.test() of each group's table
#'
#' Brier (1980): under clustering the Pearson statistic of an actors x categories table has expectation
#' df_c * sum_i (1 - n_i / N) * (1 + (n_i - 1) * rho), with df_c the categories less one. The groups' statistics are
#' added, and the one equation solved for rho, kept within 0 and 1.
#'
#' @param tables A list with one actors x categories matrix per group.
aw_rho <- function(tables) {
  parts <- vapply(tables, \(counts) {
    counts <- counts[rowSums(counts) > 0, colSums(counts) > 0, drop = FALSE]
    if (nrow(counts) < 2L || ncol(counts) < 2L) return(c(0, 0, 0))
    n <- rowSums(counts)
    share <- 1 - n / sum(n)
    x2 <- suppressWarnings(stats::chisq.test(counts, correct = FALSE)$statistic)
    c(x2, (ncol(counts) - 1) * sum(share), (ncol(counts) - 1) * sum(share * (n - 1)))
  }, numeric(3))
  totals <- rowSums(parts)
  if (totals[3L] <= 0) return(0)
  min(max((totals[1L] - totals[2L]) / totals[3L], 0), 1)
}

#' A matrix over all states from one over the states an actor visits: 0 for the states it never visits
aw_expand <- function(m, states) {
  full <- matrix(0, length(states), length(states), dimnames = list(states, states))
  full[rownames(m), colnames(m)] <- m
  full
}

#' The cells holding an actor's data: each unordered pair once for co-occurrence
aw_cells <- function(states, method) {
  if (identical(method, "co_occurrence")) upper.tri(diag(length(states)), diag = TRUE) else
    matrix(TRUE, length(states), length(states))
}

#' rho of the actors of several groups: one per state for a relative network, else one
#'
#' @param groups A list with one list of actor count matrices per group.
aw_group_rho <- function(groups, states, method) {
  if (identical(method, "relative")) {
    return(stats::setNames(vapply(seq_along(states), \(r) {
      aw_rho(lapply(groups, \(actors) do.call(rbind, lapply(actors, \(m) m[r, ]))))
    }, numeric(1)), states))
  }
  cells <- aw_cells(states, method)
  aw_rho(lapply(groups, \(actors) do.call(rbind, lapply(actors, \(m) m[cells]))))
}

#' The weighted network of one group from its actors' count matrices
#'
#' A relative network: row r is the weighted mean of the actors' own row proportions, weights from the actor's
#' transitions out of r. Counts: the weighted sum of the actors' count shares, rescaled to the total of the counts.
aw_network <- function(actors, states, method, rule = "pooled", rho = 0) {
  if (identical(method, "relative")) {
    rho <- rep_len(rho, length(states))
    rows <- lapply(seq_along(states), \(r) {
      n <- vapply(actors, \(m) sum(m[r, ]), numeric(1))
      if (sum(n) == 0) return(numeric(length(states)))
      w <- vapply(n, aw_weight, numeric(1), rule = rule, rho = rho[r])
      shares <- lapply(which(n > 0), \(i) w[i] * actors[[i]][r, ] / n[i])
      Reduce(`+`, shares) / sum(w)
    })
    return(matrix(unlist(rows), length(states), byrow = TRUE, dimnames = list(states, states)))
  }
  cells <- aw_cells(states, method)
  n <- vapply(actors, \(m) sum(m[cells]), numeric(1))
  w <- vapply(n, aw_weight, numeric(1), rule = rule, rho = rho)
  total <- Reduce(`+`, lapply(which(n > 0), \(i) w[i] * actors[[i]] / n[i])) * sum(n) / sum(w)
  matrix(total, length(states), dimnames = list(states, states))
}

#' The weighted networks of several groups, with rho (for "icc") estimated from all of them together
aw_networks <- function(groups, states, method, rule = "pooled") {
  rho <- if (identical(rule, "icc")) aw_group_rho(groups, states, method) else 0
  lapply(groups, aw_network, states = states, method = method, rule = rule, rho = rho)
}

#' Several matrices scaled on one scale: their cells are put in one vector, scaled and put back
#'
#' @param scaling `"max"` (scales::rescale_max), `"minmax"` (scales::rescale, zeros included) or `"rank"`
#'   (base::rank of the cells that are not 0).
aw_joint_scale <- function(matrices, scaling) {
  cells <- unlist(lapply(matrices, as.vector), use.names = FALSE)
  scaled <- switch(scaling,
    max = scales::rescale_max(cells),
    minmax = scales::rescale(cells),
    rank = replace(cells, cells != 0, rank(cells[cells != 0])))
  Map(\(m, values) {
    m[] <- values
    m
  }, matrices, split(scaled, rep(seq_along(matrices), lengths(matrices))))
}

#' Every way to deal `n` actors into a first group of `size`: one logical vector per way
aw_labelings <- function(n, size) {
  utils::combn(n, size, \(chosen) seq_len(n) %in% chosen, simplify = FALSE)
}

#' The exact permutation p-value of every cell: the share of all labelings whose difference is as large as observed
#'
#' @param statistic A function of a logical vector (TRUE: first group) returning the matrix of differences.
#' @param n,size All actors, and those of the first group (the first `size` are the observed first group).
aw_exact_p <- function(statistic, n, size) {
  observed <- abs(statistic(seq_len(n) <= size))
  reached <- lapply(aw_labelings(n, size), \(first) abs(statistic(first)) >= observed - 1e-9)
  Reduce(`+`, reached) / length(reached)
}

#' Every ordered draw of `size` from `n` with replacement: one integer vector per draw
aw_resamples <- function(n, size = n) {
  asplit(as.matrix(expand.grid(rep(list(seq_len(n)), size))), 1L)
}

#' Exact bootstrap mean and SD of every cell over all equally likely resamples, as an edge table
aw_exact_moments <- function(matrices) {
  values <- vapply(matrices, as.vector, numeric(length(matrices[[1L]])))
  centre <- rowMeans(values)
  as_cells <- \(v) matrix(v, nrow(matrices[[1L]]), dimnames = dimnames(matrices[[1L]]))
  rs_edge_table(mean = as_cells(centre), sd = as_cells(sqrt(rowMeans((values - centre)^2))))
}

#' The rows of a reference edge table whose edges a result reports (a summary() leaves out the empty cells)
aw_reported <- function(expected, found, key = c("from", "to")) {
  id <- \(d) do.call(paste, c(lapply(key, \(k) as.character(d[[k]])), sep = "\r"))
  expected[id(expected) %in% id(found), , drop = FALSE]
}
