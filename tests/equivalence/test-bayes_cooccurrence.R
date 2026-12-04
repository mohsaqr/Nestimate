# bayes_cooccurrence(), summary.net_bayes_cooc(), cooccurrence_pair(): two groups' co-occurrence compared pair by
# pair. Units are the actors of group_regulation_long (a state is present in a unit when it occurs at least once),
# the groups are Achiever (High / Low), unit size is given as two classes so the standardisation has two strata.
# References written from the definition (Johnston & Jendoubi, 2026): the counts with table() and colMeans(); the
# posterior of each stratum's 2 x 2 table, Dirichlet(n + c m) with m the independence table of the smoothed shares
# (n_a + 0.5) / (N + 1) and c giving the "both" cell `prior` units, drawn with gtools::rdirichlet(); the
# size-standardised lift sum_s w_s theta_11 / sum_s w_s pi_a pi_b with w_s the pooled share of stratum s; with
# `actor`, Rubin's (1981) Bayesian bootstrap over teams, its weights drawn with gtools::rdirichlet(1, rep(1, A)).
# Monte Carlo tolerances: 4 standard errors of a sample quantile, sqrt(q (1 - q) (1 / n_package + 1 / n_reference))
# / f(x_q), with the density f estimated from the reference draws; fixed before the run.

co_units <- local({
  d <- group_regulation_long
  events <- table(d$Actor)
  d$size_class <- ifelse(events[as.character(d$Actor)] <= stats::median(events), 10, 20)
  d
})
co_draws <- 20000L
co_fit <- bayes_cooccurrence(co_units, field = "Action", by = "Actor", group = "Achiever", size = "size_class",
                             min_units = 30, draws = co_draws, seed = 21)
co_fit_actor <- bayes_cooccurrence(co_units, field = "Action", by = "Actor", group = "Achiever", actor = "Group",
                                   size = "size_class", min_units = 30, draws = co_draws, seed = 22)

# One row per unit: presence of every state, group, size class, team.
co_presence <- local({
  units <- sort(unique(co_units$Actor))
  states <- sort(unique(co_units$Action))
  P <- unclass(table(factor(co_units$Actor, levels = units), factor(co_units$Action, levels = states))) > 0
  first <- co_units[match(units, co_units$Actor), ]
  list(P = P, high = first$Achiever == "High", size = first$size_class, team = as.character(first$Group),
       states = states)
})

co_pairs <- t(utils::combn(length(co_presence$states), 2L))
co_strata <- sort(unique(co_presence$size))
co_weights <- as.vector(table(factor(co_presence$size, co_strata))) / length(co_presence$size)

# Posterior draws of one group's standardised lift for pair (a, b).
co_lift_draws <- function(rows, a, b, draws, prior = 0.5) {
  num <- den <- 0
  parts <- lapply(seq_along(co_strata), \(h) {
    Q <- co_presence$P[rows & co_presence$size == co_strata[h], , drop = FALSE]
    n <- c(sum(Q[, a] & Q[, b]), sum(Q[, a] & !Q[, b]), sum(!Q[, a] & Q[, b]), sum(!Q[, a] & !Q[, b]))
    pa <- (sum(Q[, a]) + 0.5) / (nrow(Q) + 1)
    pb <- (sum(Q[, b]) + 0.5) / (nrow(Q) + 1)
    m <- c(pa * pb, pa * (1 - pb), (1 - pa) * pb, (1 - pa) * (1 - pb))
    theta <- gtools::rdirichlet(draws, n + prior / (pa * pb) * m)
    list(num = co_weights[h] * theta[, 1L],
         den = co_weights[h] * (theta[, 1L] + theta[, 2L]) * (theta[, 1L] + theta[, 3L]))
  })
  Reduce(`+`, lapply(parts, `[[`, "num")) / Reduce(`+`, lapply(parts, `[[`, "den"))
}

# 4 standard errors of the q-quantile of x, from n_package and n_reference draws.
co_quantile_tolerance <- function(x, q, n_package) {
  f <- stats::density(x)
  at <- stats::quantile(x, q, names = FALSE)
  4 * sqrt(q * (1 - q) * (1 / n_package + 1 / length(x))) / stats::approx(f$x, f$y, at)$y
}

test_that("units with both states, their shares and the prevalence shares equal table() counts", {
  P <- co_presence$P
  high <- co_presence$high
  pairs <- co_pairs
  expected <- data.frame(a = co_presence$states[pairs[, 1L]], b = co_presence$states[pairs[, 2L]],
                         both_x = colSums(P[high, pairs[, 1L], drop = FALSE] & P[high, pairs[, 2L], drop = FALSE]),
                         both_y = colSums(P[!high, pairs[, 1L], drop = FALSE] & P[!high, pairs[, 2L], drop = FALSE]))
  expected$share_x <- expected$both_x / sum(high)
  expected$share_y <- expected$both_y / sum(!high)
  rownames(expected) <- NULL
  found <- summary(co_fit)
  expect_reference(found[c("a", "b", "both_x", "both_y", "share_x", "share_y")], expected,
                   reference = "independent: presence counts with table()", covers = c("bayes_cooccurrence()",
                   "summary.net_bayes_cooc()"), quantity = "units with both states", tolerance = 1e-12, key = c("a", "b"))
  prevalence <- summary(co_fit, what = "prevalence")
  expect_reference(prevalence[c("state", "share_x", "share_y")],
                   data.frame(state = co_presence$states, share_x = colMeans(P[high, ]), share_y = colMeans(P[!high, ])),
                   reference = "independent: presence counts with table()", covers = "summary.net_bayes_cooc()",
                   quantity = "share of units with each state", tolerance = 1e-12, key = "state")
})

test_that("lifts and lift ratios equal a gtools::rdirichlet() simulation of the stratified posterior", {
  skip_without_reference("gtools")
  set.seed(31)
  high <- co_presence$high
  sims <- lapply(seq_len(nrow(co_pairs)), \(r) {
    lx <- co_lift_draws(high, co_pairs[r, 1L], co_pairs[r, 2L], 50000L)
    ly <- co_lift_draws(!high, co_pairs[r, 1L], co_pairs[r, 2L], 50000L)
    list(lx = lx, ly = ly, lr = log(lx) - log(ly))
  })
  ref <- data.frame(a = co_presence$states[co_pairs[, 1L]], b = co_presence$states[co_pairs[, 2L]],
                    lift_x = vapply(sims, \(s) stats::median(s$lx), numeric(1)),
                    log_ratio = vapply(sims, \(s) stats::median(s$lr), numeric(1)),
                    log_lower = vapply(sims, \(s) stats::quantile(s$lr, 0.025, names = FALSE), numeric(1)),
                    log_upper = vapply(sims, \(s) stats::quantile(s$lr, 0.975, names = FALSE), numeric(1)))
  found <- summary(co_fit)
  found <- data.frame(a = found$a, b = found$b, lift_x = found$lift_x, log_ratio = log(found$ratio),
                      log_lower = log(found$ratio_lower), log_upper = log(found$ratio_upper))
  tol <- function(field, q) max(vapply(sims, \(s) co_quantile_tolerance(s[[field]], q, co_draws), numeric(1)))
  expect_reference(found[c("a", "b", "lift_x")], ref[c("a", "b", "lift_x")], reference = "gtools",
                   covers = "bayes_cooccurrence()", quantity = "posterior median lift, first group",
                   tolerance = tol("lx", 0.5), key = c("a", "b"))
  expect_reference(found[c("a", "b", "log_ratio")], ref[c("a", "b", "log_ratio")], reference = "gtools",
                   covers = "bayes_cooccurrence()", quantity = "posterior median log lift ratio",
                   tolerance = tol("lr", 0.5), key = c("a", "b"))
  expect_reference(found[c("a", "b", "log_lower", "log_upper")], ref[c("a", "b", "log_lower", "log_upper")],
                   reference = "gtools", covers = "bayes_cooccurrence()", quantity = "95% interval of the log lift ratio",
                   tolerance = max(tol("lr", 0.025), tol("lr", 0.975)), key = c("a", "b"))
})

# The weighted lift of one Bayesian bootstrap draw: the smoothed posterior means of each stratum's table with the
# units' weights in place of counts, standardised over strata.
co_weighted_lift <- function(rows, w, prior = 0.5) {
  k <- length(co_presence$states)
  parts <- lapply(seq_along(co_strata), \(h) {
    sel <- rows & co_presence$size == co_strata[h]
    Q <- co_presence$P[sel, , drop = FALSE] * 1
    wq <- w[sel]
    N <- sum(wq)
    C <- crossprod(Q * wq, Q)
    na <- diag(C)
    pa <- (na + 0.5) / (N + 1)
    cc <- prior / outer(pa, pa)
    list(num = co_weights[h] * (C + prior) / (N + cc),
         den = co_weights[h] * ((outer(na, rep(1, k)) + cc * outer(pa, rep(1, k))) / (N + cc)) *
           ((outer(rep(1, k), na) + cc * outer(rep(1, k), pa)) / (N + cc)))
  })
  Reduce(`+`, lapply(parts, `[[`, "num")) / Reduce(`+`, lapply(parts, `[[`, "den"))
}

test_that("with actor the lift ratio equals a Bayesian bootstrap over teams with gtools::rdirichlet() weights", {
  skip_without_reference("gtools")
  set.seed(32)
  teams <- unique(co_presence$team)
  index <- match(co_presence$team, teams)
  high <- co_presence$high
  draws <- 4000L
  lr <- vapply(seq_len(draws), \(d) {
    w <- as.vector(gtools::rdirichlet(1L, rep(1, length(teams))))[index] * length(teams)
    lx <- co_weighted_lift(high, w)[co_pairs]
    ly <- co_weighted_lift(!high, w)[co_pairs]
    log(lx) - log(ly)
  }, numeric(nrow(co_pairs)))
  ref <- data.frame(a = co_presence$states[co_pairs[, 1L]], b = co_presence$states[co_pairs[, 2L]],
                    log_ratio = apply(lr, 1L, stats::median),
                    log_lower = apply(lr, 1L, stats::quantile, probs = 0.025, names = FALSE),
                    log_upper = apply(lr, 1L, stats::quantile, probs = 0.975, names = FALSE))
  found <- summary(co_fit_actor)
  found <- data.frame(a = found$a, b = found$b, log_ratio = log(found$ratio), log_lower = log(found$ratio_lower),
                      log_upper = log(found$ratio_upper))
  tol <- function(q) max(apply(lr, 1L, co_quantile_tolerance, q = q, n_package = co_draws))
  expect_reference(found[c("a", "b", "log_ratio")], ref[c("a", "b", "log_ratio")], reference = "gtools",
                   covers = "bayes_cooccurrence()", quantity = "median log lift ratio, Bayesian bootstrap over teams",
                   tolerance = tol(0.5), key = c("a", "b"))
  expect_reference(found[c("a", "b", "log_lower", "log_upper")], ref[c("a", "b", "log_lower", "log_upper")],
                   reference = "gtools", covers = "bayes_cooccurrence()",
                   quantity = "95% interval of the log lift ratio, Bayesian bootstrap over teams",
                   tolerance = max(tol(0.025), tol(0.975)), key = c("a", "b"))
})

test_that("cooccurrence_pair() reports the shares, the crude lift and the 2 x 2 tables of table()", {
  pair <- cooccurrence_pair(co_fit, "consensus", "plan")
  P <- co_presence$P
  high <- co_presence$high
  crude <- function(rows) {
    both <- mean(P[rows, "consensus"] & P[rows, "plan"])
    pa <- mean(P[rows, "consensus"]); pb <- mean(P[rows, "plan"])
    c(both, pa, pb, both / (pa * pb))
  }
  parts <- pair$parts
  expect_reference(data.frame(part = parts$part[1:4], x = parts[[2]][1:4], y = parts[[3]][1:4]),
                   data.frame(part = parts$part[1:4], x = crude(high), y = crude(!high)),
                   reference = "independent: presence counts with table()", covers = "cooccurrence_pair()",
                   quantity = "shares and unadjusted lift, consensus and plan", tolerance = 1e-12, key = "part")
  cells <- do.call(rbind, lapply(names(pair$tables), \(nm) {
    m <- pair$tables[[nm]]$table
    data.frame(table = nm, both = m[1, 1], a_only = m[1, 2], b_only = m[2, 1], neither = m[2, 2])
  }))
  stratum <- match(co_presence$size, co_strata)
  expected <- do.call(rbind, lapply(seq_along(co_strata), \(h) do.call(rbind, lapply(c(TRUE, FALSE), \(g) {
    rows <- high == g & stratum == h
    tab <- table(factor(P[rows, "consensus"], c(TRUE, FALSE)), factor(P[rows, "plan"], c(TRUE, FALSE)))
    data.frame(table = sprintf("size %s, %s", co_fit$sizes[h], if (g) "High" else "Low"),
               both = tab[1, 1], a_only = tab[1, 2], b_only = tab[2, 1], neither = tab[2, 2])
  }))))
  expect_reference(cells, expected, reference = "independent: presence counts with table()",
                   covers = "cooccurrence_pair()", quantity = "2 x 2 tables by unit size", tolerance = 0, key = "table")
})
