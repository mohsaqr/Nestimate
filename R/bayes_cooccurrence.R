# ---- Bayesian comparison of co-occurrence networks ----
#
# A presence co-occurrence network records which states appear together in
# the same unit (a message, a day, a session). This compares two groups of
# units pair by pair:
#
#   - each unit is one of four kinds for a pair a, b: both, a only, b only,
#     neither: a 2 x 2 table, with a Dirichlet prior centred on "unrelated"
#     (the independence table) and worth half an expected co-occurrence, the
#     2 x 2 form of the shrinkage (O + 0.5) / (E + 0.5) used in drug-safety
#     signal detection (DuMouchel, 1999; Noren et al., 2013; Fienberg &
#     Holland, 1973);
#   - lift = how often a and b appear together / what chance predicts, judged
#     among units of the same size and combined over sizes with the same
#     weights in both groups (direct standardisation), because longer units
#     contain more states and so more pairs by chance (Gotelli, 2000);
#   - groups compared on the ratio of their lifts.
#
# With `actor`, the interval comes from a Bayesian bootstrap over actors
# (Rubin, 1981), so units from the same actor are not treated as independent.
#
# Reference: Johnston, L. & Jendoubi, T. (2026). How Delivery Mode Reshapes
# Resource Engagement: A Bayesian Differential Network Analysis. TNA Workshop
# 2026.

#' Bayesian comparison of two co-occurrence networks
#'
#' @description
#' `bayes_cooccurrence()` compares how often pairs of states appear together in
#' the same unit between two groups, beyond what chance predicts from how
#' common each state is. A unit can be a message, a day, or a session. For each
#' pair, the function returns the lift in each group, the ratio of the two
#' lifts with a credible interval, and whether the pair is flagged. A lift of
#' `1` means the two states appear together as often as chance predicts.
#' Node-level prevalence differences are reported separately.
#'
#' The comparison adjusts for unit size because a unit with more events holds
#' more states, which raises the chance that two states appear together. Chance
#' is therefore judged among units of the same size, and the sizes are combined
#' with the same weights in both groups. Sizes with fewer than `min_units`
#' units in a group are combined with neighbouring sizes, so units can be
#' messages of two codes or sequences of 100 events. Units smaller than
#' `min_size` are left out. With the default `2`, these units hold at most one
#' state and cannot contain a pair.
#'
#' @details
#' ## Model and flagging
#'
#' For a pair of states `a` and `b`, a group `g`, and a unit size `s`, the
#' counts of units with both states, `a` only, `b` only, and neither follow a
#' multinomial distribution with probabilities `theta_gs`. The prior is
#' Dirichlet(`c * m`), where `m` is the expected table if `a` and `b` were
#' unrelated (computed from their shares at size `s`), and `c` is chosen so the
#' "both" cell receives `prior` units. The lift is standardised across sizes
#' using `w_s`, the pooled share of units of size `s`:
#'
#' ```
#' L_g = sum_s(w_s * theta_gs11) / sum_s(w_s * pi_gsa * pi_gsb)
#' ```
#'
#' Here `theta_gs11` is the probability of both states, and `pi_gsa` and
#' `pi_gsb` are the probabilities of `a` and of `b`.
#'
#' A pair is flagged when the credible interval for `L_x / L_y` excludes `1`,
#' the ratio is above `ratio_threshold` or below `1 / ratio_threshold`, and
#' both groups have at least `min_pair` units containing both states.
#'
#' ## Accounting for actors
#'
#' Without `actor`, the credible interval comes from the Dirichlet posteriors,
#' which treat units as independent. With `actor`, the interval comes from a
#' Bayesian bootstrap over actors that reweights whole actors on each draw, so
#' the interval reflects between-actor variation. The independent-unit interval
#' is still stored for comparison as `pooled_lower` and `pooled_upper`,
#' together with `width_ratio` (the nested interval's width divided by the
#' independent interval's width).
#'
#' @param data The input units, provided either as a long data frame with one
#'   row per event or as a 0/1 data frame with one row per unit. In long data,
#'   `field` names the state column and `by` names the unit column. In 0/1 data,
#'   `field` names the state columns and `by` is `NULL`.
#' @param field The name of the column holding states in long data, or the
#'   names of the state columns in 0/1 data.
#' @param by For long data, the column that identifies each unit, such as
#'   `"message_id"`. Set this argument to `NULL` for 0/1 data.
#' @param group The column giving each unit's group in long data, or a vector
#'   with one value per row for 0/1 data. There must be exactly two groups, and
#'   the value must be constant within each unit. The first group (`x`) is the
#'   first factor level, or the first value in sorted order.
#' @param actor An optional column giving the actor that each unit belongs to,
#'   such as a student or session, which must be constant within a unit. The
#'   default is `NULL`, which treats every unit as independent.
#' @param size How unit size is measured. Use `"events"` for the number of rows
#'   in a unit (the default for long data), `"states"` for the number of distinct
#'   states (the default for 0/1 data), or the name of a numeric column.
#' @param prior The prior weight, measured in expected co-occurrences added to
#'   the "both" cell of every unit size. The default is `0.5`.
#' @param min_size The smallest unit size kept in the comparison; smaller units
#'   are left out. The default is `2`.
#' @param min_units The minimum number of units required for a size to be
#'   judged on its own. Sizes with fewer units in either group are combined with
#'   neighbouring sizes until they reach this count. The default is `30`.
#' @param ratio_threshold The lift ratio cutoff a pair must pass to be flagged.
#'   The default is `1.1`.
#' @param min_pair The fewest units containing the pair in each group needed
#'   for the pair to be flagged. Rarer pairs are kept in the output with
#'   `rare = TRUE`. The default is `20`.
#' @param draws The number of posterior draws, or bootstrap draws when `actor`
#'   is supplied, which must be at least `100`. The default is `4000`.
#' @param ci The probability mass contained in the credible interval. The
#'   default is `0.95`.
#' @param seed An optional integer that makes the draws reproducible. The
#'   default is `NULL`.
#' @param x A result of `bayes_cooccurrence()` passed to `print()` or `plot()`.
#' @param ... Extra arguments that are ignored, or passed to `cograph::splot()`
#'   when `plot()` draws a network.
#' @param object A result of `bayes_cooccurrence()` passed to `summary()`.
#' @param what The table returned by `summary()`, either `"pairs"` (the
#'   default) or `"prevalence"`.
#' @param significant_only Controls whether `plot()` draws only the flagged
#'   pairs. The default is `TRUE`.
#' @param title An optional plot title for `plot()`.
#' @param state_colors Optional colours for the states in `plot()`, given as a
#'   named vector like [set_state_colors()]. The default is `NULL`, which uses
#'   the package's Okabe-Ito palette in alphabetical order of states, matching a
#'   network built from the same data. Nodes are filled with these colours, and a
#'   state with a flagged prevalence ratio shows its ratio (`x / y`) under its
#'   name.
#' @return
#' The function returns a list with these elements:
#'
#' * `results`: A data frame with one row per state pair (`a` and `b`).
#'   * `both_x`, `both_y`: Counts of units in each group that contain both
#'     states.
#'   * `share_x`, `share_y`: Shares of units in each group that contain both
#'     states.
#'   * `lift_x`, `lift_y`: Size-adjusted lifts, given as posterior medians (or
#'     medians over bootstrap draws when `actor` is used).
#'   * `ratio`, `ratio_lower`, `ratio_upper`: The median lift ratio `x / y` and
#'     its credible interval.
#'   * `p_difference`: The probability of direction, defined as the share of
#'     draws on the more probable side of a ratio of `1`.
#'   * `n_sizes`: The number of size groups with enough data for the
#'     consistency check.
#'   * `consistent`: Logical flag that is `TRUE` when at least `2` size groups
#'     have enough data and every one of their crude lift ratios lies on the
#'     same side of `1` as `ratio`, and `FALSE` otherwise. A size group has
#'     enough data when each group holds at least `2` units of that size and at
#'     least `5` of them contain both states.
#'   * `rare`: Logical flag indicating fewer than `min_pair` units with both
#'     states in either group.
#'   * `sig`: Logical flag indicating whether the pair is flagged.
#'   * `pooled_lower`, `pooled_upper`, `width_ratio`: Included when `actor` is
#'     supplied, giving the independent-unit interval bounds and the
#'     nested-to-pooled width ratio.
#' * `prevalence`: A data frame with one row per state.
#'   * `state`: The state label.
#'   * `share_x`, `share_y`: Observed share of units in each group containing
#'     the state.
#'   * `ratio`, `ratio_lower`, `ratio_upper`: Posterior median share ratio
#'     `x / y` and its credible interval (from bootstrap draws when `actor` is
#'     used).
#'   * `sig`: Logical flag that is `TRUE` when the interval excludes `1` and
#'     `abs(log(ratio)) > log(ratio_threshold)`.
#' * `ratio`, `ratio_lower`, `ratio_upper`, `sig`, `diff`, `p_values`:
#'   Symmetric state-by-state matrices matching the pair results. `diff` holds
#'   `log(ratio)`, and `p_values` holds `2 * (1 - p_difference)`, which is not
#'   a p-value.
#' * `groups`: The two group labels.
#' * `n_units`: Counts of units kept per group.
#' * `n_dropped`: Counts of units excluded for being smaller than `min_size`
#'   per group.
#' * `sizes`: Labels of the size groups used, such as `"3"` or `"13-20"`.
#' * `size_range`: The smallest and largest unit sizes kept.
#' * `settings`: A list of the settings used in the fit (`prior`, `min_size`,
#'   `min_units`, `ratio_threshold`, `min_pair`, `draws`, `ci`, and `size`).
#' * `actor`: The `actor` column name, or `NULL` when omitted.
#' * `n_actors`: Counts of actors per group, or `NULL` when `actor` is omitted.
#' * `units`: A list with the parsed units (`P`, the units-by-states presence
#'   matrix; `g`, the group indicator; `size`, the size group; and `cluster`,
#'   the actor IDs).
#' * `args`: A list of the call's arguments, which [bayes_sensitivity()]
#'   reruns.
#'
#' `print()` summarises the object, `summary()` returns `results` or
#' `prevalence`, `plot()` draws the difference network, and
#' [cooccurrence_pair()] breaks one pair down into its parts.
#' @references
#' Johnston, L. & Jendoubi, T. (2026). How Delivery Mode Reshapes Resource
#' Engagement: A Bayesian Differential Network Analysis. TNA Workshop 2026.
#'
#' DuMouchel, W. (1999). Bayesian data mining in large frequency tables, with
#' an application to the FDA spontaneous reporting system. _The American
#' Statistician_, 53(3), 177-190.
#'
#' Fienberg, S. E., & Holland, P. W. (1973). Simultaneous estimation of
#' multinomial cell probabilities. _Journal of the American Statistical
#' Association_, 68(343), 683-691.
#'
#' Gotelli, N. J. (2000). Null model analysis of species co-occurrence
#' patterns. _Ecology_, 81(9), 2606-2621.
#'
#' Noren, G. N., Hopstadius, J., & Bate, A. (2013). Shrinkage
#' observed-to-expected ratios for robust and transparent large-scale pattern
#' discovery. _Statistical Methods in Medical Research_, 22(1), 57-69.
#'
#' Rubin, D. B. (1981). The Bayesian bootstrap. _The Annals of Statistics_,
#' 9(1), 130-134.
#' @seealso
#' [cooccurrence()] to build a co-occurrence network; [bayes_compare()] for
#' transition networks.
#' @examples
#' \donttest{
#' # High vs low achievers: states co-occur when they appear in the same
#' # student's sequence
#' co <- bayes_cooccurrence(group_regulation_long, field = "Action", by = "Actor",
#'                          group = "Achiever", seed = 1)
#' co
#' # Nested: students in teams
#' co_nested <- bayes_cooccurrence(group_regulation_long, field = "Action",
#'                                 by = "Actor", group = "Achiever",
#'                                 actor = "Group", seed = 1)
#' cooccurrence_pair(co_nested, "adapt", "synthesis")
#' }
#' @export
bayes_cooccurrence <- function(data, field, by = NULL, group, actor = NULL,
                               size = NULL, prior = 0.5, min_size = 2L,
                               min_units = 30L, ratio_threshold = 1.1,
                               min_pair = 20L, draws = 4000L, ci = 0.95,
                               seed = NULL) {
  .assert(
    "`data` must be a data frame" = is.data.frame(data),
    "`prior` must be a single positive number" =
      is.numeric(prior) && length(prior) == 1L && prior > 0,
    "`min_size` must be a single number >= 2" =
      is.numeric(min_size) && length(min_size) == 1L && min_size >= 2,
    "`min_units` must be a single number >= 1" =
      is.numeric(min_units) && length(min_units) == 1L && min_units >= 1,
    "`ratio_threshold` must be a single number >= 1" =
      is.numeric(ratio_threshold) && length(ratio_threshold) == 1L && ratio_threshold >= 1,
    "`min_pair` must be a single number >= 0" =
      is.numeric(min_pair) && length(min_pair) == 1L && min_pair >= 0,
    "`draws` must be a single number >= 100" =
      is.numeric(draws) && length(draws) == 1L && draws >= 100,
    "`ci` must be a single number in (0, 1)" =
      is.numeric(ci) && length(ci) == 1L && ci > 0 && ci < 1
  )
  draws <- as.integer(draws)
  if (!is.null(seed)) {
    .assert("`seed` must be NULL or a single number" =
              is.numeric(seed) && length(seed) == 1L)
    .local_seed(seed)
  }

  u <- .bco_units(data, field, by, group, actor, size)
  keep <- u$size >= min_size
  if (sum(keep[u$g]) < 2L || sum(keep[!u$g]) < 2L) {
    stop(errorCondition(sprintf(
      "Fewer than 2 units of size %d or more in a group; nothing to compare.", min_size),
      class = "nestimate_bad_input", call = NULL))
  }
  P <- u$P[keep, , drop = FALSE]; g <- u$g[keep]
  bins <- .bco_bins(u$size[keep], u$g[keep], min_units)
  sz <- bins$id
  cl <- if (is.null(u$cluster)) NULL else u$cluster[keep]
  st <- colnames(P); k <- length(st)
  if (k < 2L) {
    stop(errorCondition("At least 2 states are needed.",
      class = "nestimate_bad_input", call = NULL))
  }
  lev <- sort(unique(sz)); wS <- as.vector(table(factor(sz, lev))) / length(sz)
  prs <- t(utils::combn(k, 2L))
  probs <- c((1 - ci) / 2, 1 - (1 - ci) / 2)

  # ---- Pooled model: Dirichlet draws per pair and size ----
  Px <- P[g, , drop = FALSE]; Py <- P[!g, , drop = FALSE]; sx <- sz[g]; sy <- sz[!g]
  lift_draws <- function(Pg, sg, a, b) {
    num <- den <- 0
    for (h in seq_along(lev)) {
      Q <- Pg[sg == lev[h], , drop = FALSE]; if (nrow(Q) < 2L) next
      n <- c(sum(Q[, a] & Q[, b]), sum(Q[, a] & !Q[, b]), sum(!Q[, a] & Q[, b]), sum(!Q[, a] & !Q[, b]))
      pa <- (sum(Q[, a]) + .5) / (nrow(Q) + 1); pb <- (sum(Q[, b]) + .5) / (nrow(Q) + 1)
      pri <- (prior / (pa * pb)) * c(pa * pb, pa * (1 - pb), (1 - pa) * pb, (1 - pa) * (1 - pb))
      z <- matrix(stats::rgamma(4L * draws, n + pri), 4L); z <- t(z) / colSums(z)
      num <- num + wS[h] * z[, 1L]; den <- den + wS[h] * (z[, 1L] + z[, 2L]) * (z[, 1L] + z[, 3L])
    }
    num / den
  }
  np <- nrow(prs)
  LX <- LY <- matrix(NA_real_, np, draws)
  for (r in seq_len(np)) {
    LX[r, ] <- lift_draws(Px, sx, prs[r, 1L], prs[r, 2L])
    LY[r, ] <- lift_draws(Py, sy, prs[r, 1L], prs[r, 2L])
  }
  pooled_ratio <- log(LX) - log(LY)

  # ---- With actor: Bayesian bootstrap over actors ----
  if (!is.null(cl)) {
    lift_mat <- function(Pg, sg, w) {
      num <- den <- matrix(0, k, k)
      for (h in seq_along(lev)) {
        sel <- sg == lev[h]; if (sum(sel) < 2L) next
        Q <- Pg[sel, , drop = FALSE] * 1; wq <- w[sel]; N <- sum(wq)
        C <- crossprod(Q * wq, Q); na <- diag(C)
        pa <- (na + .5) / (N + 1)
        cc <- prior / outer(pa, pa)
        th11 <- (C + prior) / (N + cc)
        pia <- (outer(na, rep(1, k)) + cc * outer(pa, rep(1, k))) / (N + cc)
        pib <- (outer(rep(1, k), na) + cc * outer(rep(1, k), pa)) / (N + cc)
        num <- num + wS[h] * th11; den <- den + wS[h] * pia * pib
      }
      num / den
    }
    uc <- unique(cl); ci_idx <- match(cl, uc)
    BX <- BY <- matrix(NA_real_, np, draws)
    for (d in seq_len(draws)) {
      w <- stats::rexp(length(uc)); w <- (w / mean(w))[ci_idx]
      BX[, d] <- lift_mat(Px, sx, w[g])[prs]; BY[, d] <- lift_mat(Py, sy, w[!g])[prs]
    }
    LXr <- BX; LYr <- BY
  } else {
    LXr <- LX; LYr <- LY
  }
  lr <- log(LXr) - log(LYr)
  lr[!is.finite(lr)] <- NA
  qs <- t(apply(lr, 1L, stats::quantile, probs = c(probs[1L], .5, probs[2L]), na.rm = TRUE, names = FALSE))
  above <- rowMeans(lr > 0, na.rm = TRUE)

  # ---- Consistency across sizes (crude within-size ratios) ----
  size_ratios <- function(a, b) {
    out <- c()
    for (h in seq_along(lev)) {
      Qx <- Px[sx == lev[h], , drop = FALSE]; Qy <- Py[sy == lev[h], , drop = FALSE]
      if (nrow(Qx) < 2L || nrow(Qy) < 2L || sum(Qx[, a] & Qx[, b]) < 5L || sum(Qy[, a] & Qy[, b]) < 5L) next
      out <- c(out, (mean(Qx[, a] & Qx[, b]) / (mean(Qx[, a]) * mean(Qx[, b]))) /
                    (mean(Qy[, a] & Qy[, b]) / (mean(Qy[, a]) * mean(Qy[, b]))))
    }
    out
  }
  res <- data.frame(a = st[prs[, 1L]], b = st[prs[, 2L]], stringsAsFactors = FALSE)
  res$both_x <- vapply(seq_len(np), function(r) sum(Px[, prs[r, 1L]] & Px[, prs[r, 2L]]), numeric(1))
  res$both_y <- vapply(seq_len(np), function(r) sum(Py[, prs[r, 1L]] & Py[, prs[r, 2L]]), numeric(1))
  res$share_x <- res$both_x / nrow(Px); res$share_y <- res$both_y / nrow(Py)
  res$lift_x <- apply(LXr, 1L, stats::median, na.rm = TRUE)
  res$lift_y <- apply(LYr, 1L, stats::median, na.rm = TRUE)
  res$ratio <- exp(qs[, 2L]); res$ratio_lower <- exp(qs[, 1L]); res$ratio_upper <- exp(qs[, 3L])
  res$p_difference <- pmax(above, 1 - above)
  sr <- lapply(seq_len(np), function(r) size_ratios(prs[r, 1L], prs[r, 2L]))
  res$n_sizes <- lengths(sr)
  res$consistent <- vapply(seq_len(np), function(r) {
    v <- sr[[r]]; length(v) >= 2L && (all(v > 1) && res$ratio[r] > 1 || all(v < 1) && res$ratio[r] < 1)
  }, logical(1))
  res$rare <- pmin(res$both_x, res$both_y) < min_pair
  res$sig <- !res$rare & ((res$ratio_lower > 1 & res$ratio > ratio_threshold) |
                            (res$ratio_upper < 1 & res$ratio < 1 / ratio_threshold))
  if (!is.null(cl)) {
    pq <- t(apply(pooled_ratio, 1L, stats::quantile, probs = probs, na.rm = TRUE, names = FALSE))
    res$pooled_lower <- exp(pq[, 1L]); res$pooled_upper <- exp(pq[, 2L])
    res$width_ratio <- (qs[, 3L] - qs[, 1L]) / (pq[, 2L] - pq[, 1L])
  }

  # ---- Prevalence (node level): share of units with each state ----
  prev_draws <- function(Q, w = NULL) {
    if (is.null(w)) {
      n <- colSums(Q); N <- nrow(Q)
      vapply(seq_len(k), function(j) stats::rbeta(draws, n[j] + .5, N - n[j] + .5), numeric(draws))
    } else {
      t(vapply(seq_len(draws), function(d) colSums(Q * w[, d]) / sum(w[, d]), numeric(k)))
    }
  }
  if (is.null(cl)) {
    PX <- prev_draws(Px); PY <- prev_draws(Py)
  } else {
    uc <- unique(cl); ci_idx <- match(cl, uc)
    W <- matrix(stats::rexp(length(uc) * draws), length(uc))[ci_idx, , drop = FALSE]
    PX <- prev_draws(Px, W[g, , drop = FALSE]); PY <- prev_draws(Py, W[!g, , drop = FALSE])
  }
  pr <- log(PX) - log(PY)
  pq <- t(apply(pr, 2L, stats::quantile, probs = c(probs[1L], .5, probs[2L]), names = FALSE))
  prevalence <- data.frame(state = st, share_x = colMeans(Px), share_y = colMeans(Py),
                           ratio = exp(pq[, 2L]), ratio_lower = exp(pq[, 1L]),
                           ratio_upper = exp(pq[, 3L]), stringsAsFactors = FALSE)
  prevalence$sig <- (prevalence$ratio_lower > 1 | prevalence$ratio_upper < 1) &
    abs(log(prevalence$ratio)) > log(ratio_threshold)

  sym <- function(v, fill) {
    M <- matrix(fill, k, k, dimnames = list(st, st)); M[prs] <- v; M[prs[, 2:1, drop = FALSE]] <- v; M
  }
  out <- list(
    results = res, prevalence = prevalence,
    ratio = sym(res$ratio, 1), ratio_lower = sym(res$ratio_lower, 1),
    ratio_upper = sym(res$ratio_upper, 1), sig = sym(res$sig, FALSE),
    diff = sym(log(res$ratio), 0),
    p_values = sym(2 * (1 - res$p_difference), 1),
    groups = u$levels, n_units = c(x = nrow(Px), y = nrow(Py)),
    n_dropped = c(x = sum(!keep & u$g), y = sum(!keep & !u$g)),
    sizes = bins$labels, size_range = range(u$size[keep]), actor = actor,
    n_actors = if (is.null(cl)) NULL else c(x = length(unique(cl[g])), y = length(unique(cl[!g]))),
    settings = list(prior = prior, min_size = min_size, min_units = min_units,
                    ratio_threshold = ratio_threshold, min_pair = min_pair,
                    draws = draws, ci = ci, size = u$size_type),
    units = list(P = P, g = g, size = sz, cluster = cl),
    args = list(data = data, field = field, by = by, group = group, actor = actor,
                size = size,
                prior = prior, min_size = min_size, min_units = min_units,
                ratio_threshold = ratio_threshold, min_pair = min_pair,
                draws = draws, ci = ci)
  )
  class(out) <- "net_bayes_cooc"
  out
}


#' Group unit sizes so every size group has enough units in both groups
#'
#' Sizes are taken in order and neighbouring sizes combined until the group
#' holds at least `min_units` units in each of the two groups; a short last
#' group joins the one before. Returns a group id per unit and a label per
#' group ("3" or "13-20").
#' @noRd
.bco_bins <- function(size, g, min_units) {
  s <- sort(unique(size))
  cx <- as.vector(table(factor(size[g], s))); cy <- as.vector(table(factor(size[!g], s)))
  bin <- integer(length(s)); b <- 1L; ax <- 0; ay <- 0
  for (i in seq_along(s)) {
    bin[i] <- b; ax <- ax + cx[i]; ay <- ay + cy[i]
    if (ax >= min_units && ay >= min_units && i < length(s)) { b <- b + 1L; ax <- 0; ay <- 0 }
  }
  if (b > 1L && (ax < min_units || ay < min_units)) bin[bin == b] <- b - 1L
  labels <- vapply(sort(unique(bin)), function(k) {
    r <- range(s[bin == k]); if (r[1L] == r[2L]) format(r[1L]) else paste0(r[1L], "-", r[2L])
  }, character(1))
  list(id = bin[match(size, s)], labels = labels)
}


#' Parse the units of a co-occurrence comparison
#' @noRd
.bco_units <- function(data, field, by, group, actor, size) {
  one_per_unit <- function(v, unit, what) {
    f <- tapply(v, unit, function(z) length(unique(z)))
    if (any(f > 1L)) {
      stop(errorCondition(sprintf(
        "`%s` must have one value per unit; %d units have more than one.", what, sum(f > 1L)),
        class = "nestimate_bad_input", call = NULL))
    }
    tapply(v, unit, function(z) z[[1L]])
  }
  col_or_stop <- function(nm, what) {
    if (!is.character(nm) || length(nm) != 1L || !nm %in% names(data)) {
      stop(errorCondition(sprintf("`%s` must name a column of `data`.", what),
        class = "nestimate_bad_input", call = NULL))
    }
    data[[nm]]
  }
  if (!is.null(by)) {
    # long: one row per event
    items <- as.character(col_or_stop(field, "field")); unit <- as.character(col_or_stop(by, "by"))
    ok <- !is.na(items) & nzchar(items) & !is.na(unit); items <- items[ok]; unit <- unit[ok]
    uids <- unique(unit); st <- sort(unique(items))
    P <- matrix(FALSE, length(uids), length(st), dimnames = list(uids, st))
    P[cbind(match(unit, uids), match(items, st))] <- TRUE
    grp <- one_per_unit(col_or_stop(group, "group")[ok], unit, "group")[uids]
    clu <- if (is.null(actor)) NULL else
      as.character(one_per_unit(col_or_stop(actor, "actor")[ok], unit, "actor")[uids])
    size_type <- if (is.null(size)) "events" else size
    sz <- if (identical(size_type, "events")) {
      as.vector(table(factor(unit, uids)))
    } else if (identical(size_type, "states")) {
      rowSums(P)
    } else {
      as.numeric(one_per_unit(col_or_stop(size_type, "size")[ok], unit, "size")[uids])
    }
  } else {
    # 0/1: one row per unit
    if (!is.character(field) || length(field) < 2L || !all(field %in% names(data))) {
      stop(errorCondition("For 0/1 data, `field` must name at least 2 state columns of `data`.",
        class = "nestimate_bad_input", call = NULL))
    }
    M <- as.matrix(data[, field, drop = FALSE])
    if (!all(M[!is.na(M)] %in% c(0, 1, TRUE, FALSE))) {
      stop(errorCondition("The `field` columns must hold 0/1 or TRUE/FALSE (use `by` for long data).",
        class = "nestimate_bad_input", call = NULL))
    }
    P <- M == 1; P[is.na(P)] <- FALSE
    grp <- if (length(group) == 1L && is.character(group) && group %in% names(data)) data[[group]] else group
    if (length(grp) != nrow(P)) {
      stop(errorCondition("`group` must be a column of `data` or have one value per row.",
        class = "nestimate_bad_input", call = NULL))
    }
    clu <- if (is.null(actor)) NULL else {
      a <- if (length(actor) == 1L && actor %in% names(data)) data[[actor]] else actor
      if (length(a) != nrow(P)) {
        stop(errorCondition("`actor` must be a column of `data` or have one value per row.",
          class = "nestimate_bad_input", call = NULL))
      }
      as.character(a)
    }
    size_type <- if (is.null(size)) "states" else size
    sz <- if (identical(size_type, "states")) rowSums(P) else {
      if (identical(size_type, "events")) {
        stop(errorCondition("`size = \"events\"` needs long data; give a size column for 0/1 data.",
          class = "nestimate_bad_input", call = NULL))
      }
      as.numeric(col_or_stop(size_type, "size"))
    }
  }
  if (anyNA(grp)) {
    stop(errorCondition("`group` has missing values.", class = "nestimate_bad_input", call = NULL))
  }
  lv <- if (is.factor(grp)) levels(droplevels(grp)) else sort(unique(as.character(grp)))
  if (length(lv) != 2L) {
    stop(errorCondition(sprintf("`group` must have exactly 2 values; it has %d.", length(lv)),
      class = "nestimate_bad_input", call = NULL))
  }
  if (!is.null(clu) && anyNA(clu)) {
    stop(errorCondition("`actor` has missing values.", class = "nestimate_actor_missing", call = NULL))
  }
  list(P = P, g = as.character(grp) == lv[1L], size = as.numeric(sz), cluster = clu,
       levels = lv, size_type = size_type)
}


#' @rdname bayes_cooccurrence
#' @export
print.net_bayes_cooc <- function(x, ...) {
  r <- x$results; s <- x$settings
  cat("Bayesian Co-occurrence Comparison:", x$groups[1L], "(x) vs", x$groups[2L], "(y)\n")
  cat(sprintf("  Units: %d vs %d (size >= %d; %d and %d smaller units excluded)  |  Unit size: %s, %s\n",
              x$n_units[["x"]], x$n_units[["y"]], as.integer(s$min_size),
              x$n_dropped[["x"]], x$n_dropped[["y"]], s$size,
              paste0(paste(unique(x$size_range), collapse = " to "),
                     if (length(x$sizes) > 1L) sprintf(" (%d size groups)", length(x$sizes)) else "")))
  if (!is.null(x$actor)) {
    cat(sprintf("  Nested in: %s (%d in x, %d in y); intervals from a Bayesian bootstrap over actors\n",
                x$actor, x$n_actors[["x"]], x$n_actors[["y"]]))
    cat(sprintf("  Interval width, nested / independent (pairs not rare): median %.2f\n",
                stats::median(r$width_ratio[!r$rare], na.rm = TRUE)))
  }
  cat(sprintf("  Pairs: %d  |  Rare (fewer than %d units with both): %d  |  Flagged: %d (consistent across sizes: %d)\n",
              nrow(r), as.integer(s$min_pair), sum(r$rare), sum(r$sig), sum(r$sig & r$consistent)))
  cat(sprintf("  States flagged for prevalence: %d of %d\n",
              sum(x$prevalence$sig), nrow(x$prevalence)))
  f <- r[r$sig, , drop = FALSE]
  if (nrow(f)) {
    f <- f[order(-abs(log(f$ratio))), , drop = FALSE]
    cat("\n  Flagged pairs (lift ratio = lift x / lift y):\n")
    print(data.frame(pair = paste(f$a, "-", f$b), both = paste(f$both_x, "/", f$both_y),
                     lift_x = round(f$lift_x, 2), lift_y = round(f$lift_y, 2),
                     ratio = sprintf("%.2f [%.2f, %.2f]", f$ratio, f$ratio_lower, f$ratio_upper),
                     consistent = f$consistent), row.names = FALSE)
  }
  invisible(x)
}


#' @rdname bayes_cooccurrence
#' @export
summary.net_bayes_cooc <- function(object, what = c("pairs", "prevalence"), ...) {
  what <- match.arg(what)
  if (identical(what, "pairs")) object$results else object$prevalence
}


#' @rdname bayes_cooccurrence
#' @export
plot.net_bayes_cooc <- function(x, significant_only = TRUE, title = NULL,
                                state_colors = NULL, ...) {
  W <- if (isTRUE(significant_only)) x$diff * x$sig else x$diff
  W <- round(W, 2)
  pos <- which(W != 0 & upper.tri(W), arr.ind = TRUE)
  if (nrow(pos) == 0L) {
    stop(errorCondition(paste0("No pairs to plot",
         if (significant_only) " (none flagged; try significant_only = FALSE)" else "", "."),
      class = "nestimate_bad_input", call = NULL))
  }
  if (requireNamespace("cograph", quietly = TRUE)) {
    # nodes in the states' own colours; a credible prevalence difference
    # shows the prevalence ratio under the name
    fill <- .bc_state_fill(NULL, rownames(W), state_colors)
    args <- list(...)
    lab <- .bc_edge_labels(x$ratio[pos], x$ratio_lower[pos], x$ratio_upper[pos],
                           x$p_values[pos])
    if (is.null(args[["edge_labels"]])) args[["edge_labels"]] <- lab
    if (is.null(args[["edge_label_size"]])) args[["edge_label_size"]] <- 0.36
    if (is.null(args[["layout"]])) args[["layout"]] <- "oval"
    if (is.null(args[["directed"]])) args[["directed"]] <- FALSE
    if (is.null(args[["node_fill"]])) args[["node_fill"]] <- fill
    if (is.null(args[["label_color"]])) args[["label_color"]] <- .label_contrast(args[["node_fill"]])
    if (is.null(args[["labels"]])) args[["labels"]] <- .bc_node_labels(rownames(W), x$prevalence)
    if (is.null(args[["edge_positive_color"]])) args[["edge_positive_color"]] <- "#4A6FE3"
    if (is.null(args[["edge_negative_color"]])) args[["edge_negative_color"]] <- "#D33F6A"
    if (is.null(args[["title"]])) {
      args[["title"]] <- title %||% sprintf("Lift ratio (%s / %s)", x$groups[1L], x$groups[2L])
    }
    if (is.null(args[["title_size"]])) args[["title_size"]] <- 0.82
    return(do.call(cograph::splot, c(list(x = W), args)))
  }
  ed <- data.frame(from = rownames(W)[pos[, 1L]], to = colnames(W)[pos[, 2L]],
                   signed = W[pos], value = abs(W[pos]))
  return(.magdiff_circular(ed, value_col = "signed", abs_col = "value",
                           title = title %||% "Co-occurrence difference (log lift ratio)"))
}


#' Break one pair of a co-occurrence comparison into its parts
#'
#' @description
#' `cooccurrence_pair()` decomposes a single state pair from a co-occurrence
#' comparison so researchers can see why two groups differ or agree. The share
#' of units containing both states equals the product of the prevalence of the
#' two states and their unadjusted lift, and lift itself depends on unit size.
#' The function reports each component for both groups alongside 2 x 2 tables
#' for each unit size.
#'
#' @details
#' ## Components and tables
#'
#' For each group, `cooccurrence_pair()` computes the share of units with both
#' states, the share with `a`, the share with `b`, and the unadjusted lift
#' (`share_both / (share_a * share_b)`). It pairs those values with the
#' size-adjusted lift from `x` and their ratios between the two groups. For
#' every non-empty combination of unit size and group, it also builds a 2 x 2
#' table with totals, expected count under independence, and
#' observed-to-expected lift.
#'
#' @param x A co-occurrence comparison object returned by
#'   [bayes_cooccurrence()]. It supplies the unit-level indicators, group labels,
#'   unit sizes, and pairwise results.
#' @param a The name of the first state in the pair to inspect. It must be one
#'   of the states in `x` and differ from `b`.
#' @param b The name of the second state in the pair to inspect. It must be one
#'   of the states in `x` and differ from `a`.
#' @param ... Ignored.
#' @return
#' A list containing:
#'
#' * `parts`: A data frame with the share of units with both states, the share
#'   with each state, the unadjusted lift, and the size-adjusted lift for each
#'   group, and the ratio between groups.
#' * `tables`: Named entries, one per non-empty unit size and group, each
#'   holding a 2 x 2 table with totals, expected count under independence, and
#'   lift.
#'
#' Calling `print()` displays both summaries.
#' @references
#' Johnston, L. & Jendoubi, T. (2026). How Delivery Mode Reshapes Resource
#' Engagement: A Bayesian Differential Network Analysis. TNA Workshop 2026.
#' @seealso
#' [bayes_cooccurrence()]
#' @examples
#' \donttest{
#' co <- bayes_cooccurrence(group_regulation_long, field = "Action", by = "Actor",
#'                          group = "Achiever", seed = 1)
#' cooccurrence_pair(co, "adapt", "synthesis")
#' }
#' @export
cooccurrence_pair <- function(x, a, b) {
  if (!inherits(x, "net_bayes_cooc")) {
    stop(errorCondition("`x` must be a result of bayes_cooccurrence().",
      class = "nestimate_bad_input", call = NULL))
  }
  st <- colnames(x$units$P)
  if (!all(c(a, b) %in% st) || identical(a, b)) {
    stop(errorCondition(sprintf("`a` and `b` must be two different states of: %s.", paste(st, collapse = ", ")),
      class = "nestimate_bad_input", call = NULL))
  }
  P <- x$units$P; g <- x$units$g; sz <- x$units$size
  part <- function(sel) {
    Q <- P[sel, , drop = FALSE]
    sh <- mean(Q[, a] & Q[, b]); pa <- mean(Q[, a]); pb <- mean(Q[, b])
    c(share_both = sh, share_a = pa, share_b = pb, lift_crude = sh / (pa * pb))
  }
  ex <- part(g); ey <- part(!g)
  row <- x$results[(x$results$a == a & x$results$b == b) | (x$results$a == b & x$results$b == a), ]
  parts <- data.frame(
    part = c("Proportion of units with both",
             paste("Proportion of units with", a), paste("Proportion of units with", b),
             "Lift, unadjusted", "Lift, adjusted for unit size"),
    x = c(ex, row$lift_x), y = c(ey, row$lift_y), stringsAsFactors = FALSE)
  parts$ratio <- parts$x / parts$y
  names(parts)[2:3] <- x$groups
  tables <- list()
  for (s in sort(unique(sz))) for (h in c(TRUE, FALSE)) {
    sel <- g == h & sz == s; Q <- P[sel, , drop = FALSE]; if (nrow(Q) == 0L) next
    A <- Q[, a]; B <- Q[, b]
    m <- matrix(c(sum(A & B), sum(A & !B), sum(!A & B), sum(!A & !B)), 2L, byrow = TRUE)
    m <- rbind(cbind(m, rowSums(m)), c(colSums(m), sum(m)))
    dimnames(m) <- list(c(a, paste("no", a), "Total"), c(b, paste("no", b), "Total"))
    expct <- m[3, 3] * (m[1, 3] / m[3, 3]) * (m[3, 1] / m[3, 3])
    lab <- sprintf("size %s, %s", x$sizes[s],
                   x$groups[if (h) 1L else 2L])
    tables[[lab]] <- list(table = m, expected = expct, lift = m[1, 1] / expct)
  }
  out <- list(a = a, b = b, groups = x$groups, parts = parts, tables = tables,
              min_size = x$settings$min_size,
              size_share = c(x = mean(sz[g] > min(sz)), y = mean(sz[!g] > min(sz))),
              result = row)
  class(out) <- "net_bayes_cooc_pair"
  out
}


#' @rdname cooccurrence_pair
#' @export
print.net_bayes_cooc_pair <- function(x, ...) {
  cat(sprintf("Co-occurrence of %s and %s: %s vs %s (units of size %d or more)\n\n", x$a, x$b,
              x$groups[1L], x$groups[2L], as.integer(x$min_size)))
  p <- x$parts; num <- vapply(p, is.numeric, logical(1)); p[num] <- lapply(p[num], round, 3)
  print(p, row.names = FALSE)
  r <- x$result
  cat(sprintf("\nLift ratio, adjusted for unit size: %.2f [%.2f, %.2f]%s\n", r$ratio, r$ratio_lower, r$ratio_upper,
              if (isTRUE(r$sig)) ", flagged" else ""))
  cat("\n2 x 2 tables by unit size (rows: ", x$a, "; columns: ", x$b, ")\n", sep = "")
  for (nm in names(x$tables)) {
    t <- x$tables[[nm]]
    cat("\n", nm, ":  expected under independence ", sprintf("%.0f", t$expected),
        ", observed ", t$table[1, 1], ", lift ",
        if (is.finite(t$lift)) sprintf("%.2f", t$lift) else "-", "\n", sep = "")
    print(t$table)
  }
  invisible(x)
}

