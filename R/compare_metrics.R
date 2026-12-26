# ==============================================================================
# compare_metrics(): sequence metrics compared between groups, across periods,
# or both, with analysis of variance on one value per person (and period).
# ==============================================================================

.mc_core <- c("valid_n", "dominant_proportion", "transition_rate",
              "mean_spell_duration", "longitudinal_entropy",
              "complexity_index")

#' Compare sequence metrics across groups or periods
#'
#' @description
#' `compare_metrics()` computes the sequence metrics from [sequence_metrics()]
#' for each sequence and tests whether those metrics differ between groups of
#' people, across periods of the same people, or both with their interaction.
#' The `print()` method shows a table of means and test results, `plot()` draws
#' those results over the distributions, and `summary()` returns the underlying
#' tables.
#'
#' The unit of analysis is the actor. When an actor has several sequences in
#' one period, such as several sessions in a week, that actor enters with their
#' mean so one person with many sequences does not count multiple times.
#'
#' @details
#' ## Statistical tests
#'
#' * Groups: Welch's analysis of variance tests between-group differences
#'   without assuming equal variances. With two groups, it equals the squared
#'   Welch's `t` test.
#' * Periods: Repeated-measures analysis of variance compares each person
#'   against themselves. With three or more periods, degrees of freedom receive
#'   the Greenhouse-Geisser correction (`epsilon`). People missing from some
#'   periods contribute the periods they have; `epsilon` is estimated from
#'   those present in all periods, or set to the lower bound
#'   `1 / (periods - 1)` when there are too few of them to estimate it.
#' * Both: A mixed design tests the group effect between people using the mean
#'   across periods for people present in all periods. Averaging over only some
#'   periods would mix the group with the periods covered. The period effect,
#'   tested before the interaction enters, and the interaction are tested
#'   within people. The interaction asks whether groups change differently
#'   across periods.
#'
#' `eta_squared` gives the share of variance explained by an effect. For the
#' group effect, it is a share of the between-person variance; for the period
#' effect and interaction, it is partial, a share of the variance of the effect
#' and its error. `p_adj` adjusts each effect across the metrics tested.
#' Pairwise comparisons use Welch's `t` test for two groups and the paired `t`
#' test for two periods, with Holm's correction within each metric. With both
#' factors, groups are compared within each period and periods within each
#' group.
#'
#' `hedges_g` equals `(mean_b - mean_a) / s_pooled` times the small-sample
#' correction `1 - 3 / (4 * (n_a + n_b) - 9)`, keeping the sign of
#' `difference`. Here `s_pooled` is the pooled standard deviation of both sets
#' of values, ignoring pairing for periods so values remain comparable across
#' designs.
#'
#' ## Interpretation notes
#'
#' Clusters formed from the sequences themselves differ by construction. Their
#' `F` and `p` values describe those clusters and are not evidence that they
#' exist.
#'
#' Period and interaction tests pool variation across all groups, assuming
#' similar variance across groups. Unequal variances affect the interaction
#' most: it appears too often when a smaller group varies more, too rarely when
#' a larger group varies more, and somewhat too often when one of several
#' equal-sized groups varies far more than the others.
#'
#' The tests compare means. Very short sequences produce few distinct values on
#' a metric, so inspect the boxplot before reading `F`. Most metrics also
#' depend on sequence length because longer sequences allow more states. Groups
#' or periods with different lengths can differ for that reason alone.
#' `print()` shows mean steps per period, and `valid_n` can be compared as a
#' metric.
#'
#' @param x The sequences to compare. It can be a network, a group of networks,
#'   an event log with actor, action, and usually time columns, or a wide table.
#' @param group The column holding each person's group, such as a condition or
#'   achievement level. The value must be the same in all sequences of a person,
#'   and the default is `NULL`.
#' @param period The column holding the period of each sequence, such as
#'   `"phase"` from [mark_phases()]. An event log is split by this column, and
#'   the default is `NULL`. When both `group` and `period` are `NULL`, a grouped
#'   network, also one from the tna package, is compared by its own groups: as
#'   periods when the same people appear in several of them, and as groups
#'   otherwise. A network grouped by two columns, one for group and one for
#'   period, is compared by both.
#' @param indices Names of the numeric metrics to compare, or `"all"`. The
#'   default is `NULL`, which selects `dominant_proportion`, `transition_rate`,
#'   `mean_spell_duration`, `longitudinal_entropy`, and `complexity_index`, plus
#'   `valid_n` when `period` is `NULL`.
#' @param actor The column identifying the person. The default is `NULL`, which
#'   uses the actor from the network or treats each sequence as its own person
#'   when there is none. Comparing periods requires an actor column. Naming a
#'   team here counts each team once by averaging its members' sequences. An
#'   event log is cut into sequences by `actor`, so team members should go in
#'   `session`; otherwise the team's events are read as one sequence.
#' @param action The action column of an event log. The default is `NULL`.
#' @param time The timestamp column of an event log. The default is `NULL`.
#' @param cols The state columns of a wide table. The default is `NULL`.
#' @param adjust The method passed to `stats::p.adjust()` for `p_adj`. The
#'   default is `"BH"`.
#' @param ... For `compare_metrics()`, extra arguments passed to
#'   [sequence_metrics()], such as `burn_in` or `favorable`. The methods ignore
#'   these arguments.
#' @param digits For `print()` and the `"report"` table, the number of decimal
#'   places for means and `F` statistics. The default is `2`.
#' @param object For `summary()`, the result returned by `compare_metrics()`.
#' @param table For `summary()`, which table to return: `"tests"` (default),
#'   `"means"`, `"pairs"`, `"report"`, `"data"`, `"raw"`, or `"meta"`. See Value
#'   for details.
#' @param type For `plot()`, the chart style. `"anova"` (default) plots
#'   distributions with the mean beside them, the `F` test above, and brackets
#'   over differing pairs (Holm-adjusted `p` below `0.05`, up to six per metric);
#'   with both factors it draws an interaction plot connecting group means across
#'   periods. `"box"` draws boxplots across people with the mean as a white
#'   point. `"bar"` draws bars for the means. Intervals are 95%.
#' @param ncol For `plot()`, the number of panel columns. The default is `3`.
#' @return
#' An object holding the tables below as `x$tests`, `x$means`, and so on.
#' `summary(x, table = )` returns one table as a data frame. The object also
#' stores `metrics`, `group`, `period`, `actor`, `adjust`, and `steps` (the
#' mean observed positions per sequence in each period, or `NULL` without
#' `period`).
#'
#' * `"tests"`: One row per metric and effect, with columns `metric`, `effect`
#'   (`"group"`, `"period"`, or `"group:period"`), `statistic` (`F`), `df1`,
#'   `df2`, `epsilon`, `p_value`, `p_adj`, and `eta_squared`. A metric with no
#'   variation has `NA`.
#' * `"means"`: One row per metric and cell, with `group`, `period`, `n`
#'   (people), `mean`, `sd`, `median`, and 95% bounds `ci_lower` and
#'   `ci_upper`. With `period`, the interval is the within-person interval
#'   (Morey, 2008), which suits comparisons between periods and whose width
#'   uses people present in every period.
#' * `"pairs"`: One row per metric and pair. With both factors, `comparison`
#'   names whether groups or periods are compared, and `within` names the
#'   period or group held fixed. Also includes `a`, `b`, `difference`
#'   (`b - a`), `ci_lower`, `ci_upper`, `statistic` (`t`), `df`, `p_value`,
#'   `p_adj`, and `hedges_g`.
#' * `"report"`: The printed test table as text, ready for `knitr::kable()`.
#'   With one factor it includes each level's mean (SD); with both factors the
#'   means are in `"means"`.
#' * `"data"`: The tested values, one row per person (and per period with
#'   `period`), with `id`, `group`, `period`, and one column per metric.
#' * `"raw"`: One row per sequence before averaging, containing covariates and
#'   every metric from [sequence_metrics()], including metrics not compared.
#' * `"meta"`: Sequence covariates alone (`actor`, `session`, `group`,
#'   metadata) aligned to the rows of `"raw"`.
#'
#' `plot()` returns a ggplot object.
#' @references
#' Welch, B. L. (1951). On the comparison of several mean values: an
#' alternative approach. _Biometrika_, 38(3/4), 330-336.
#'
#' Greenhouse, S. W., & Geisser, S. (1959). On methods in the analysis of
#' profile data. _Psychometrika_, 24(2), 95-112.
#'
#' Morey, R. D. (2008). Confidence intervals from normalized data: A correction
#' to Cousineau (2005). _Tutorials in Quantitative Methods for Psychology_,
#' 4(2), 61-64.
#' @seealso
#' [sequence_metrics()] for the metrics and their permutation comparison,
#' [mark_phases()] for periods.
#' @examples
#' # groups of people
#' groups <- compare_metrics(group_regulation_long, group = "Achiever",
#'                           actor = "Actor", action = "Action", time = "Time")
#' groups
#' plot(groups)
#'
#' # a grouped network is compared by its own groups
#' courses <- build_network(group_regulation_long, actor = "Actor",
#'                          action = "Action", time = "Time",
#'                          group = "Course", method = "relative")
#' compare_metrics(courses)
#'
#' # periods of the same people, and both
#' phased <- mark_phases(group_regulation_long, actor = "Actor",
#'                       time = "Time", n = 2, labels = c("early", "late"))
#' both <- compare_metrics(phased, group = "Achiever", period = "phase",
#'                         actor = "Actor", action = "Action", time = "Time",
#'                         indices = c("transition_rate", "complexity_index"))
#' both
#' summary(both, table = "pairs")
#' plot(both, type = "bar")
#'
#' @export
compare_metrics <- function(x, group = NULL, period = NULL, indices = NULL,
                            actor = NULL, action = NULL, time = NULL,
                            cols = NULL, adjust = "BH", ...) {
  one_name <- \(v) is.null(v) ||
    (is.character(v) && length(v) == 1L && !is.na(v) && nzchar(v))
  .assert(
    "`group` must be NULL or one column name" = one_name(group),
    "`period` must be NULL or one column name" = one_name(period),
    "`group` and `period` must be different columns" =
      is.null(group) || is.null(period) || group != period,
    "`adjust` must be one of p.adjust.methods" = is.character(adjust) &&
      length(adjust) == 1L && adjust %in% stats::p.adjust.methods)
  all_metrics <- identical(indices, "all")
  if (inherits(x, "group_tna")) {
    x <- .tna_input(x, "Comparing metrics", need_data = TRUE)
  }
  args <- list(x = x, meta = TRUE, indices = NULL, cols = cols,
               action = action, time = time, ...)
  is_log <- !is.null(action)
  if (is_log || is.data.frame(x)) args$actor <- actor
  # checked on the events: one value per sequence is all that is left later
  if (is_log && is.data.frame(x) && !is.null(group) && !is.null(actor) &&
      all(c(group, actor) %in% names(x))) {
    .mc_check_group(x[[group]], .observed_group_id(x[actor], "actor"), group)
  }
  # the events of an actor are split by the period, as by a session
  if (is_log && !is.null(period)) {
    args$session <- unique(c(period, args$session))
  }
  computed <- do.call(.sequence_metrics, args)
  # the covariates come first, then the metrics, of which `valid_n` is the
  # first: neither may be read for the other, whatever its name
  from <- max(which(names(computed) == "valid_n"))
  table <- computed[seq_len(from - 1L)]
  table <- table[!duplicated(names(table))]
  scores <- computed[seq(from, ncol(computed))]
  meta <- table

  factors <- if (inherits(x, "netobject_group")) attr(x, "group_col")
  if (length(factors) > 1L) table <- .mc_split_groups(table, factors)
  if (is.null(group) && is.null(period)) {
    if (!inherits(x, "netobject_group")) {
      .mc_stop("give `group`, `period` or both: the columns to compare by.")
    }
    factor_col <- if (length(factors) > 1L) factors else .group_col_name(x)
  } else factor_col <- NULL
  missing_cols <- setdiff(c(group, period, actor, factor_col), names(table))
  if (length(missing_cols)) {
    .mc_stop(sprintf("column(s) not found beside the sequences: %s.",
                     paste(missing_cols, collapse = ", ")))
  }
  person <- .mc_person(x, table, actor)
  if (!is.null(factor_col)) {
    recur <- vapply(factor_col, \(col) any(tapply(
      as.character(table[[col]]), person$id,
      \(v) length(unique(v[!is.na(v)])) > 1L)), logical(1))
    if (sum(recur) > 1L || sum(!recur) > 1L) {
      .mc_stop(sprintf(paste(
        "the networks are grouped by %s, which are %s. Name the one to",
        "compare in `%s`."), paste(factor_col, collapse = " and "),
        if (any(recur)) "both periods of the same people" else
          "both groups of people", if (any(recur)) "period" else "group"))
    }
    if (any(recur)) period <- factor_col[recur]
    if (any(!recur)) group <- factor_col[!recur]
  }

  # the length of a period is often set by how the periods were cut
  wanted <- indices %||% setdiff(.mc_core, if (!is.null(period)) "valid_n")
  .assert("`indices` must be metric names or \"all\"" =
            is.character(wanted) && length(wanted) > 0L && !anyNA(wanted))
  numeric <- names(scores)[vapply(scores, is.numeric, logical(1))]
  unknown <- if (!all_metrics) setdiff(wanted, names(scores))
  if (length(unknown)) {
    .mc_stop(sprintf("unknown metric(s) in `indices`: %s. Available: %s.",
                     paste(unknown, collapse = ", "),
                     paste(numeric, collapse = ", ")))
  }
  metrics <- if (all_metrics) numeric else unique(wanted)
  text <- setdiff(metrics, numeric)
  if (length(text)) {
    .mc_stop(sprintf("not numeric, so it has no mean to compare: %s.",
                     paste(text, collapse = ", ")))
  }
  cells <- .mc_cells(table, scores[metrics], person, group, period)

  per_metric <- lapply(metrics, \(m) {
    d <- cells[!is.na(cells[[m]]), c("id", "group", "period")]
    d$y <- cells[[m]][!is.na(cells[[m]])]
    .mc_one(d, m, !is.null(group), !is.null(period))
  })
  bind <- \(part) {
    out <- do.call(rbind, lapply(per_metric, `[[`, part))
    rownames(out) <- NULL
    out
  }
  tests <- bind("tests")
  tests$p_adj <- stats::ave(tests$p_value, tests$effect,
                            FUN = \(p) stats::p.adjust(p, method = adjust))
  tests <- tests[c("metric", "effect", "statistic", "df1", "df2", "epsilon",
                   "p_value", "p_adj", "eta_squared")]
  steps <- if (!is.null(period)) {
    at <- factor(as.character(table[[period]]), levels(cells$period))
    counted <- if (is.null(group)) TRUE else !is.na(table[[group]])
    tapply(scores$valid_n[counted], at[counted], mean)
  }
  out <- structure(
    list(tests = tests, means = bind("means"), pairs = bind("pairs"),
         data = cells, raw = .sm_with_units(scores, meta, quiet = TRUE),
         meta = meta, steps = steps, metrics = metrics, group = group, period = period,
         actor = person$name, adjust = adjust),
    class = "net_metric_comparison")
  out$report <- .mc_report(out)
  out
}

.mc_stop <- function(msg) {
  stop(errorCondition(paste0("compare_metrics(): ", msg),
                      class = "nestimate_bad_input", call = NULL))
}

# A group of people: everybody has one value of it.
#' @noRd
.mc_check_group <- function(value, id, group) {
  seen <- unique(data.frame(id = id, value = as.character(value)))
  if (anyDuplicated(seen$id[!is.na(seen$value)])) {
    .mc_stop(sprintf(paste0(
      "the same people are in several levels of `%s`, so it is not a group ",
      "of people. Use `period = \"%s\"` to compare them with themselves."),
      group, group))
  }
}

# Networks grouped by two columns are named "High-2": the two columns again.
# The hyphens of mark_phases()' own labels ("burn-in", "2026-03-02") are known;
# any other hyphen inside a level leaves the name ambiguous.
#' @noRd
.mc_split_groups <- function(table, factors) {
  label <- as.character(table[[paste(factors, collapse = "-")]])
  own <- "burn-in|[0-9]{4}-[0-9]{2}-[0-9]{2}"
  at <- gregexpr(own, label)
  masked <- label
  regmatches(masked, at) <- lapply(regmatches(label, at),
                                   \(m) gsub("-", "\r", m, fixed = TRUE))
  parts <- strsplit(masked, "-", fixed = TRUE)
  if (length(factors) != 2L || any(lengths(parts) != 2L)) {
    .mc_stop(sprintf(paste(
      "the networks are grouped by %s, and their names cannot be taken apart.",
      "Give the data itself with `group` and `period`."),
      paste(factors, collapse = " and ")))
  }
  table[factors] <- lapply(1:2, \(k) gsub("\r", "-", fixed = TRUE,
                                          vapply(parts, `[[`, "", k)))
  table
}

# Who each sequence belongs to: the actor named, the one the network was built
# with, or the sequence itself.
#' @noRd
.mc_person <- function(x, table, actor) {
  if (is.null(actor)) {
    net <- if (inherits(x, "netobject_group")) x[[1L]] else x
    built <- if (inherits(net, "netobject")) net$build_args$actor
    if (!is.null(built) && all(built %in% names(table))) actor <- built
  }
  if (is.null(actor)) {
    return(list(id = as.character(seq_len(nrow(table))), name = NULL))
  }
  if (anyNA(table[actor])) .mc_stop("`actor` has missing values.")
  # numbered by observed combination: pasting could join two people
  id <- if (length(actor) == 1L) as.character(table[[actor]]) else
    as.character(.observed_group_id(table[actor], "actor"))
  list(id = id, name = actor)
}

# One row per person and period with the mean of each metric. People without
# a group or sequences without a period are left out.
#' @noRd
.mc_cells <- function(table, scores, person, group, period) {
  of <- \(col) if (is.null(col)) rep("all", nrow(table)) else
    as.character(table[[col]])
  lev <- \(col, v) {
    if (is.null(col)) return("all")
    given <- table[[col]]
    if (is.factor(given)) return(intersect(levels(given), v))
    v <- unique(v[!is.na(v)])
    c(intersect("burn-in", v),
      .sort_labels(if (is.numeric(given)) unique(given[!is.na(given)])
                   else setdiff(v, "burn-in")))
  }
  g <- of(group)
  p <- of(period)
  if (!is.null(group)) .mc_check_group(g, person$id, group)
  if (!is.null(period) && is.null(person$name)) {
    .mc_stop(paste("`period` compares people with themselves; name the column",
                   "that identifies them in `actor`."))
  }
  keep <- !is.na(g) & !is.na(p)
  out <- stats::aggregate(
    scores[keep, , drop = FALSE],
    list(id = person$id[keep], group = g[keep], period = p[keep]),
    \(v) if (all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE))
  out$group <- factor(out$group, levels = lev(group, g))
  out$period <- factor(out$period, levels = lev(period, p))
  check <- \(col, f) {
    if (!is.null(col) && nlevels(droplevels(f)) < 2L) {
      .mc_stop(sprintf("`%s` has fewer than two levels.", col))
    }
  }
  check(group, out$group)
  check(period, out$period)
  # a level seen only on rows left out is not part of the design
  out$group <- droplevels(out$group)
  out$period <- droplevels(out$period)
  if (all(is.na(out[names(scores)]))) {
    .mc_stop(sprintf("no sequence has a value of %s.",
                     paste(names(scores), collapse = ", ")))
  }
  if (!is.null(period) && !anyDuplicated(out$id)) {
    .mc_stop(sprintf("nobody is in more than one level of `%s`; compare it as `group`.",
                     period))
  }
  out[order(out$group, out$period, out$id), ]
}


# ---- Tests -------------------------------------------------------------------

.mc_row <- function(metric, effect, f = NA_real_, df1 = NA_real_,
                    df2 = NA_real_, epsilon = NA_real_, eta = NA_real_) {
  data.frame(metric = metric, effect = effect, statistic = f, df1 = df1,
             df2 = df2, epsilon = epsilon,
             p_value = stats::pf(f, df1, df2, lower.tail = FALSE),
             eta_squared = eta, stringsAsFactors = FALSE)
}

# Everything for one metric; `d` has id, group, period, y.
#' @noRd
.mc_one <- function(d, metric, by_group, by_period) {
  rows <- list()
  if (by_group) {
    # people missing from a period would enter with a mean over others
    full <- if (by_period) d[.mc_complete(d$id, d$period), ] else d
    y <- tapply(full$y, full$id, mean)
    g <- full$group[match(names(y), full$id)]
    rows$group <- do.call(.mc_row, c(metric, "group",
                                     .mc_between(as.numeric(y), g)))
  }
  if (by_period) {
    within <- .mc_within(d$y, d$id, d$period, if (by_group) d$group)
    rows$period <- do.call(.mc_row, c(metric, "period", within$period))
    if (by_group) {
      rows$both <- do.call(.mc_row,
                           c(metric, "group:period", within$interaction))
    }
  }
  list(tests = do.call(rbind, unname(rows)),
       means = .mc_means(d, metric, by_group, by_period),
       pairs = .mc_pairs(d, metric, by_group, by_period))
}

# Welch's F between groups; eta squared from the sums of squares. A group
# without variance has infinite weight: F is then the limit of Welch's F as
# that variance goes to 0, in which the weighted mean is the group's own. With
# two such groups the limit does not exist and there is no test.
#' @noRd
.mc_between <- function(y, g) {
  g <- droplevels(g)
  y <- .mc_unit(y)
  n <- tabulate(g)
  k <- nlevels(g)
  if (k < 2L || any(n < 2L) || .mc_flat(y)) return(list())
  values <- split(y, g)
  means <- vapply(values, mean, numeric(1))
  flat <- vapply(values, .mc_flat, logical(1), scale = 1)
  if (sum(flat) > 1L) return(list())
  weight <- n / vapply(values, stats::var, numeric(1))
  centre <- if (any(flat)) means[flat] else sum(weight * means) / sum(weight)
  share <- if (any(flat)) as.numeric(flat) else weight / sum(weight)
  lambda <- sum((1 - share)^2 / (n - 1))
  f <- sum((weight * (means - centre)^2)[!flat]) / (k - 1) /
    (1 + 2 * (k - 2) / (k^2 - 1) * lambda)
  list(f = f, df1 = k - 1, df2 = (k^2 - 1) / (3 * lambda),
       eta = sum(n * (means - mean(y))^2) / sum((y - mean(y))^2))
}

# Rows of the people with a value in every period of the design, also one in
# which nobody has a value of this metric.
.mc_complete <- function(id, period) {
  tabulate(match(id, id), length(id))[match(id, id)] == nlevels(period)
}

# No variation beyond rounding, on the scale of the values themselves.
.mc_flat <- function(y, scale = max(abs(y))) {
  length(y) < 2L || diff(range(y)) <= 1e-10 * scale
}

# F and epsilon do not depend on the unit; in this one the limits below can
# be fixed numbers.
.mc_unit <- function(y) {
  largest <- if (length(y)) max(abs(y)) else 0
  if (largest > 0) y / largest else y
}

# Repeated measures: people are removed by centring every column on the
# person's mean, which equals giving each person an intercept. With complete
# data the F values are those of aov(y ~ group * period + Error(id)).
#' @noRd
.mc_within <- function(y, id, period, group = NULL) {
  none <- list(period = list(), interaction = list())
  y <- .mc_unit(y)
  period <- droplevels(period)
  id <- match(id, unique(id))
  n_id <- max(id)
  if (nlevels(period) < 2L || n_id == length(y)) return(none)
  times <- tabulate(id)
  centre <- \(M) M - (rowsum(M, id, reorder = TRUE) / times)[id, , drop = FALSE]
  P <- stats::model.matrix(~ period)[, -1L, drop = FALSE]
  y_c <- drop(centre(matrix(y)))
  if (.mc_flat(y_c, scale = 1)) return(none)
  first <- qr(centre(P))
  full <- first
  if (!is.null(group)) group <- droplevels(group)
  # one group left with values of this metric: no interaction to test
  if (!is.null(group) && nlevels(group) > 1L) {
    X <- stats::model.matrix(~ period * group)
    X <- X[, attr(X, "assign") == 3L, drop = FALSE]
    full <- qr(cbind(centre(P), centre(X)))
  }
  rss <- \(fit) sum(qr.resid(fit, y_c)^2)
  error <- rss(full)
  df_error <- length(y) - n_id - full$rank
  if (df_error < 1L || error <= 1e-20 * sum(y_c^2)) return(none)
  eps <- .mc_epsilon(y, id, period, group)
  effect <- \(ss, df) {
    if (df < 1L) return(list())
    list(f = (ss / df) / (error / df_error), df1 = df * eps,
         df2 = df_error * eps, epsilon = eps, eta = ss / (ss + error))
  }
  list(
    period = effect(sum(y_c^2) - rss(first), first$rank),
    interaction = effect(rss(first) - error, full$rank - first$rank))
}

# Greenhouse-Geisser epsilon from the people present in every period, their
# group means removed; its lower bound when none are left to estimate it.
#' @noRd
.mc_epsilon <- function(y, id, period, group = NULL) {
  k <- nlevels(period)
  if (k == 2L) return(1)
  wide <- matrix(NA_real_, max(id), k)
  wide[cbind(id, as.integer(period))] <- y
  complete <- rowSums(is.na(wide)) == 0L
  Y <- wide[complete, , drop = FALSE]
  g <- if (is.null(group)) rep(1L, nrow(Y)) else
    as.integer(group)[match(which(complete), id)]
  if (nrow(Y) - length(unique(g)) < 1L) return(1 / (k - 1))
  means <- rowsum(Y, g) / as.vector(table(g))
  Y <- Y - means[match(g, as.integer(rownames(means))), , drop = FALSE]
  contrasts <- stats::contr.helmert(k)
  contrasts <- sweep(contrasts, 2L, sqrt(colSums(contrasts^2)), "/")
  M <- crossprod(Y %*% contrasts)
  if (sum(M^2) <= 1e-20) return(1 / (k - 1))
  sum(diag(M))^2 / ((k - 1) * sum(M^2))
}


# ---- Means and pairs -----------------------------------------------------------

.mc_means <- function(d, metric, by_group, by_period) {
  # by number: pasted level names could join two cells
  cell <- (as.integer(d$group) - 1L) * nlevels(d$period) + as.integer(d$period)
  spread_of <- d$y
  inflate <- 1
  used <- rep(TRUE, nrow(d))
  if (by_period) {
    # within-person interval (Cousineau 2005, corrected by Morey 2008), which
    # is defined for the people present in every period
    k <- nlevels(d$period)
    used <- .mc_complete(d$id, d$period)
    spread_of <- d$y - stats::ave(d$y, d$id)
    inflate <- sqrt(k / (k - 1))
  }
  rows <- lapply(split(seq_along(d$y), cell), \(i) {
    n <- length(i)
    from <- i[used[i]]
    m <- length(from)
    half <- if (m > 1L) stats::qt(0.975, m - 1) * inflate *
      stats::sd(spread_of[from]) / sqrt(m) else NA_real_
    data.frame(metric = metric, group = as.character(d$group[i[1L]]),
               period = as.character(d$period[i[1L]]), n = n,
               mean = mean(d$y[i]), sd = stats::sd(d$y[i]),
               median = stats::median(d$y[i]), ci_lower = mean(d$y[i]) - half,
               ci_upper = mean(d$y[i]) + half, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out[c("metric", if (by_group) "group", if (by_period) "period", "n", "mean",
        "sd", "median", "ci_lower", "ci_upper")]
}

# Two vectors of values: Welch, or paired when `paired`.
#' @noRd
.mc_t <- function(a, b, paired) {
  na <- data.frame(difference = NA_real_, ci_lower = NA_real_,
                   ci_upper = NA_real_, statistic = NA_real_, df = NA_real_,
                   p_value = NA_real_, hedges_g = NA_real_)
  if (!length(a) || !length(b)) return(na)
  na$difference <- mean(b) - mean(a)
  if (length(a) < 2L || length(b) < 2L) return(na)
  size <- max(abs(c(a, b)))
  if (if (paired) .mc_flat(b - a, size) else
    .mc_flat(a, size) && .mc_flat(b, size)) return(na)
  fit <- stats::t.test(b, a, paired = paired)
  data.frame(difference = na$difference, ci_lower = fit$conf.int[1L],
             ci_upper = fit$conf.int[2L], statistic = unname(fit$statistic),
             df = unname(fit$parameter), p_value = fit$p.value,
             hedges_g = .sm_hedges_g(length(a), mean(a), stats::sd(a),
                                     length(b), mean(b), stats::sd(b))$hedges_g)
}

.mc_pairs <- function(d, metric, by_group, by_period) {
  compare <- function(part, by, paired, within) {
    present <- levels(droplevels(part[[by]]))
    if (length(present) < 2L) return(NULL)
    idx <- utils::combn(length(present), 2L)
    do.call(rbind, lapply(seq_len(ncol(idx)), \(j) {
      a <- part[part[[by]] == present[idx[1L, j]], ]
      b <- part[part[[by]] == present[idx[2L, j]], ]
      if (paired) {
        shared <- intersect(a$id, b$id)
        a <- a[match(shared, a$id), ]
        b <- b[match(shared, b$id), ]
      }
      cbind(data.frame(metric = metric, comparison = by, within = within,
                       a = present[idx[1L, j]], b = present[idx[2L, j]],
                       stringsAsFactors = FALSE),
            .mc_t(a$y, b$y, paired))
    }))
  }
  each <- \(of, by, paired) do.call(rbind, lapply(
    levels(droplevels(d[[of]])),
    \(l) compare(d[d[[of]] == l, ], by, paired, l)))
  out <- if (by_group && by_period) {
    rbind(each("period", "group", FALSE), each("group", "period", TRUE))
  } else if (by_group) compare(d, "group", FALSE, "all") else
    compare(d, "period", TRUE, "all")
  if (is.null(out)) {
    out <- cbind(data.frame(metric = character(0), comparison = character(0),
                            within = character(0), a = character(0),
                            b = character(0)), .mc_t(0, 0, FALSE)[0L, ])
  }
  out$p_adj <- stats::p.adjust(out$p_value, "holm")
  out[c("metric", if (by_group && by_period) c("comparison", "within"), "a",
        "b", "difference",
        "ci_lower", "ci_upper", "statistic", "df", "p_value", "p_adj",
        "hedges_g")]
}


# ---- Methods -------------------------------------------------------------------

.mc_p <- function(p) {
  ifelse(is.na(p), "-", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

# The table as text: the means (SD) of every cell beside the test; with both
# factors one row per metric and effect, the means in the metric's rows.
#' @noRd
.mc_report <- function(x, digits = 2L) {
  num <- \(v) ifelse(is.na(v), "-", formatC(v, digits = digits, format = "f"))
  tests <- x$tests
  out <- data.frame(Metric = gsub("_", " ", tests$metric, fixed = TRUE),
                    stringsAsFactors = FALSE)
  both <- !is.null(x$group) && !is.null(x$period)
  if (both) {
    out$Effect <- unname(c(group = x$group, period = x$period,
                           "group:period" = paste(x$group, "x", x$period))[
                             tests$effect])
  } else {
    means <- x$means
    col <- if (is.null(x$group)) "period" else "group"
    cells <- intersect(levels(x$data[[col]]), means[[col]])
    # a group called "F" must not be overwritten by the statistic
    heads <- if (any(cells %in% c("", "Metric", "F", "df", "p", "p adj.",
                                  "eta sq."))) {
      paste(x[[col]], "=", cells)
    } else cells
    out[heads] <- lapply(cells, \(cl) {
      row <- match(paste(tests$metric, cl), paste(means$metric, means[[col]]))
      sprintf("%s (%s)", num(means$mean[row]), num(means$sd[row]))
    })
  }
  whole <- \(v) ifelse(is.na(v), "-", ifelse(
    abs(v - round(v)) < 1e-8, formatC(v, digits = 0, format = "f"),
    formatC(v, digits = 1, format = "f")))
  out$F <- num(tests$statistic)
  out$df <- ifelse(is.na(tests$df1), "-",
                   paste0(whole(tests$df1), ", ", whole(tests$df2)))
  out$p <- .mc_p(tests$p_value)
  out[["p adj."]] <- .mc_p(tests$p_adj)
  out[["eta sq."]] <- ifelse(is.na(tests$eta_squared), "-",
                             sprintf("%.3f", tests$eta_squared))
  out
}

# With both factors: the means (SD), one row per metric and group.
#' @noRd
.mc_cell_means <- function(x, digits = 2L) {
  num <- \(v) formatC(v, digits = digits, format = "f")
  means <- x$means
  rows <- unique(means[c("metric", "group")])
  out <- data.frame(Metric = gsub("_", " ", rows$metric, fixed = TRUE),
                    rows$group, stringsAsFactors = FALSE)
  names(out)[2L] <- x$group
  cells <- intersect(levels(x$data$period), means$period)
  heads <- if (any(cells %in% c("", names(out)))) paste(x$period, "=", cells) else
    cells
  out[heads] <- lapply(cells, \(cl) {
    row <- match(paste(rows$metric, rows$group, cl, sep = "\r"),
                 paste(means$metric, means$group, means$period, sep = "\r"))
    ifelse(is.na(row), "-", sprintf("%s (%s)", num(means$mean[row]),
                                    num(means$sd[row])))
  })
  out
}

#' @rdname compare_metrics
#' @export
print.net_metric_comparison <- function(x, digits = 2L, ...) {
  by_group <- !is.null(x$group)
  by_period <- !is.null(x$period)
  people <- x$data[!duplicated(x$data$id), ]
  unit <- if (is.null(x$actor)) "sequences" else
    sprintf("cases (one per %s)", paste(x$actor, collapse = " and "))
  cat(sprintf("Sequence metrics by %s\n",
              paste(c(x$group, x$period), collapse = " and ")))
  cat(sprintf("  %s %s%s\n", format(nrow(people), big.mark = ","), unit,
              if (by_group) paste0(": ", paste(
                levels(people$group), format(tabulate(people$group),
                                             big.mark = ",", trim = TRUE),
                collapse = ", ")) else ""))
  if (by_period) {
    cat(sprintf("  %d periods; %s cases in all of them\n",
                nlevels(x$data$period),
                format(sum(table(x$data$id) == nlevels(x$data$period)),
                       big.mark = ",")))
    cat(sprintf("  mean steps per sequence: %s\n", paste(
      names(x$steps), sprintf("%.1f", x$steps), collapse = ", ")))
  }
  cat(sprintf("  %s\n\n", paste(c(
    if (by_group) paste0(x$group, ": Welch ANOVA",
                         if (by_period) " on the cases in all periods"),
    if (by_period) paste0(x$period, if (by_group) " and interaction",
                          ": repeated-measures ANOVA")), collapse = "; ")))
  if (by_group && by_period) {
    cat("Mean (SD)\n")
    print(.mc_cell_means(x, digits), row.names = FALSE, right = FALSE)
    cat("\nTests\n")
  } else cat("Mean (SD) and test\n")
  print(.mc_report(x, digits), row.names = FALSE, right = FALSE)
  cat(sprintf("\np adj.: %s over the metrics. Pairwise comparisons: summary(x, table = \"pairs\")\n",
              x$adjust))
  invisible(x)
}

#' @rdname compare_metrics
#' @export
summary.net_metric_comparison <- function(object,
                                          table = c("tests", "means", "pairs",
                                                    "report", "data", "raw",
                                                    "meta"),
                                          digits = 2L, ...) {
  table <- match.arg(table)
  if (table == "report") return(.mc_report(object, digits))
  if (table != "data") return(object[[table]])
  # `group` and `period` only when they are compared
  unused <- c(if (is.null(object$group)) "group",
              if (is.null(object$period)) "period")
  out <- object$data[setdiff(names(object$data), unused)]
  rownames(out) <- NULL
  out
}

#' @rdname compare_metrics
#' @export
plot.net_metric_comparison <- function(x, type = c("anova", "box", "bar"),
                                       ncol = 3L, ...) {
  type <- match.arg(type)
  # a metric without any value has nothing to draw
  x$metrics <- intersect(x$metrics, x$means$metric)
  both <- !is.null(x$group) && !is.null(x$period)
  along <- if (is.null(x$period)) "group" else "period"
  fill <- if (both) "group" else along
  name <- \(m) gsub("_", " ", m, fixed = TRUE)
  # the tests: in the title with one factor, under it otherwise
  in_title <- !both && type != "anova"
  tests <- split(x$tests, factor(x$tests$metric, x$metrics))
  titles <- vapply(x$metrics, \(m) if (in_title) {
    paste0(name(m), "\n", .mc_p_text(tests[[m]]$p_adj))
  } else name(m), character(1))
  panel <- \(m) factor(titles[m], levels = unname(titles))
  colours <- rep_len(.okabe_ito, nlevels(x$data[[fill]]))
  dodge <- ggplot2::position_dodge(width = if (both) 0.8 else 0.1)

  values <- do.call(rbind, lapply(x$metrics, \(m) data.frame(
    metric = m, group = x$data$group, period = x$data$period,
    value = x$data[[m]])))
  values <- values[!is.na(values$value), ]
  values$panel <- panel(values$metric)
  means <- x$means
  means$panel <- panel(means$metric)
  present <- intersect(c("group", "period"), names(means))
  means[present] <- lapply(present, \(v) {
    factor(means[[v]], levels(x$data[[v]]))
  })
  means$text <- sprintf("%.2f", means$mean)

  p <- switch(
    type,
    box = ggplot2::ggplot(values, ggplot2::aes(
      x = .data[[along]], y = .data$value, fill = .data[[fill]])) +
      ggplot2::geom_boxplot(position = dodge, width = if (both) 0.7 else 0.55,
                            linewidth = 0.4, outlier.size = 0.7,
                            outlier.alpha = 0.25, alpha = 0.75) +
      ggplot2::stat_summary(ggplot2::aes(group = .data[[fill]]), fun = mean,
                            geom = "point", position = dodge, shape = 21,
                            size = 2, fill = "white", colour = "grey15") +
      ggplot2::labs(y = .mc_value_label(x)),
    bar = ggplot2::ggplot(means, ggplot2::aes(
      x = .data[[along]], y = .data$mean, fill = .data[[fill]])) +
      ggplot2::geom_col(position = dodge, width = if (both) 0.7 else 0.5,
                        alpha = 0.75, colour = "grey30", linewidth = 0.3) +
      ggplot2::geom_errorbar(
        ggplot2::aes(ymin = .data$ci_lower, ymax = .data$ci_upper),
        position = dodge, width = if (both) 0.2 else 0.12, linewidth = 0.5,
        colour = "grey15", na.rm = TRUE) +
      ggplot2::geom_text(
        ggplot2::aes(label = .data$text,
                     y = ifelse(is.na(.data$ci_upper), .data$mean,
                                .data$ci_upper)),
        position = dodge, vjust = -0.6, size = if (both) 2.6 else 3.2,
        colour = "grey25") +
      ggplot2::labs(y = "Mean and 95% interval"),
    anova = if (both) .mc_interaction_plot(means) else
      .mc_anova_plot(x, values, means, along, panel))

  notes <- paste0("p values of the F tests: ",
                  if (x$adjust == "none") "not adjusted" else
                    paste(x$adjust, "over the metrics"))
  if (!in_title) {
    # room above the drawing for the tests
    drawn <- if (type == "box") {
      data.frame(panel = values$panel, y = values$value)
    } else data.frame(panel = rep(means$panel, 3L),
                      y = c(means$mean, means$ci_lower, means$ci_upper))
    if (type != "anova" || both) {
      drawn <- drawn[!is.na(drawn$y), ]
      head <- do.call(rbind, lapply(split(drawn, drawn$panel), \(d) {
        low <- if (type == "bar") 0 else min(d$y)
        data.frame(panel = d$panel[1L],
                   y = max(d$y) + 0.36 * (max(d$y) - low))
      }))
      p <- p + ggplot2::geom_blank(
        ggplot2::aes(y = .data$y), data = head, inherit.aes = FALSE)
    }
    short <- c(group = x$group, period = x$period,
               "group:period" = "interaction")
    label <- data.frame(
      panel = panel(x$metrics),
      text = vapply(tests, \(t) if (both) {
        paste(strwrap(paste(short[t$effect], .mc_p_text(t$p_adj),
                            collapse = ", "), 40L), collapse = "\n")
      } else .mc_f_text(t), character(1)))
    p <- p + ggplot2::geom_text(
      ggplot2::aes(label = .data$text), data = label, x = -Inf, y = Inf,
      hjust = -0.02, vjust = 1.2, size = 2.9, lineheight = 0.95,
      colour = "grey35", parse = !both, inherit.aes = FALSE)
  }
  if (type == "anova" && !both) {
    notes <- paste0(notes, ". Brackets: pairs with p < 0.05, Holm")
  }
  line <- type == "anova" && both
  tilt <- sum(nchar(levels(x$data[[along]]))) > 24L
  p +
    ggplot2::facet_wrap(~ panel, ncol = ncol, scales = "free_y") +
    ggplot2::scale_y_continuous(
      # no grid line behind the tests
      breaks = if (in_title) ggplot2::waiver() else \(l) {
        at <- pretty(l, 5L)
        at[at <= l[1L] + 0.8 * diff(l)]
      },
      expand = if (type == "bar") ggplot2::expansion(mult = c(0, 0.12)) else
        ggplot2::waiver()) +
    ggplot2::scale_fill_manual(values = colours) +
    (if (line) ggplot2::scale_colour_manual(values = colours)) +
    ggplot2::labs(x = x[[along]], fill = x[[fill]], caption = notes,
                  colour = if (line) x[[fill]]) +
    ggplot2::guides(fill = if (both) "legend" else "none") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      legend.position = "bottom",
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(hjust = 0, face = "bold"),
      plot.caption = ggplot2::element_text(colour = "grey45", size = 8),
      panel.spacing = ggplot2::unit(1.2, "lines"),
      axis.text.x = if (tilt) ggplot2::element_text(angle = 45, hjust = 1)
                    else ggplot2::element_text())
}

.mc_value_label <- function(x) {
  paste("Value per", if (is.null(x$actor)) "sequence" else
    paste(x$actor, collapse = " and "))
}

.mc_p_text <- function(p, label = "p") {
  ifelse(is.na(p), paste(label, "= -"),
         ifelse(p < 0.001, paste(label, "< 0.001"),
                sprintf("%s = %.3f", label, p)))
}

# "F(2, 1026.4) = 11.80, p < 0.001, eta^2 = 0.011" as plotmath.
#' @noRd
.mc_f_text <- function(t) {
  if (is.na(t$statistic)) return("'no test'")
  df <- formatC(c(t$df1, t$df2), digits = 1, format = "f")
  sprintf("paste(italic(F), '(%s) = %.2f, ', italic(p), '%s, ', eta^2, ' = %.3f')",
          paste(sub("\\.0$", "", df), collapse = ", "), t$statistic,
          sub("^p", "", .mc_p_text(t$p_adj)), t$eta_squared)
}

# One factor: distribution, box, labelled mean, and a bracket over each pair
# that differs.
#' @noRd
.mc_anova_plot <- function(x, values, means, along, panel) {
  steps <- levels(values[[along]])
  ranges <- vapply(split(values$value, values$panel), range, numeric(2))
  high <- ranges[2L, ]
  span <- pmax(ranges[2L, ] - ranges[1L, ], 1e-8)
  pairs <- x$pairs[!is.na(x$pairs$p_adj) & x$pairs$p_adj < 0.05, ]
  brackets <- do.call(rbind, lapply(split(pairs, pairs$metric), \(d) {
    d <- utils::head(d[order(d$p_adj), ], 6L)
    from <- match(d$a, steps)
    to <- match(d$b, steps)
    d <- data.frame(panel = panel(d$metric), from = from, to = to,
                    text = .mc_p_text(d$p_adj))[order(to - from, from), ]
    at <- as.character(d$panel)
    d$y <- high[at] + span[at] * (0.07 + 0.115 * (seq_len(nrow(d)) - 1))
    d$drop <- d$y - 0.02 * span[at]
    d
  }))
  top <- data.frame(panel = factor(colnames(ranges), colnames(ranges)),
                    y = high + 0.2 * span)
  if (!is.null(brackets)) {
    above <- tapply(brackets$y, brackets$panel, max)
    top$y <- pmax(top$y, above + 0.22 * span, na.rm = TRUE)
  }
  # people with a value; a range where it differs between the metrics
  n <- vapply(steps, \(l) {
    of <- range(vapply(x$metrics, \(m) {
      sum(means$n[means[[along]] == l & means$metric == m])
    }, numeric(1)))
    paste(unique(format(of, big.mark = ",", trim = TRUE)), collapse = "-")
  }, character(1))
  p <- ggplot2::ggplot(values, ggplot2::aes(
    x = .data[[along]], y = .data$value, fill = .data[[along]])) +
    ggplot2::geom_violin(colour = NA, alpha = 0.35, width = 0.85,
                         scale = "width") +
    ggplot2::geom_boxplot(width = 0.16, linewidth = 0.4, outlier.shape = NA,
                          colour = "grey30", alpha = 0.9) +
    ggplot2::geom_point(ggplot2::aes(y = .data$mean), data = means,
                        shape = 21, size = 2.4, fill = "white",
                        colour = "grey15") +
    ggplot2::geom_text(ggplot2::aes(y = .data$mean, label = .data$text),
                       data = means, size = 3, colour = "grey15", hjust = 0,
                       position = ggplot2::position_nudge(x = 0.12)) +
    ggplot2::geom_blank(ggplot2::aes(y = .data$y), data = top,
                        inherit.aes = FALSE) +
    # every level keeps its place, also one without values of a metric
    ggplot2::scale_x_discrete(limits = steps, labels = stats::setNames(
      sprintf("%s\nn = %s", steps, n), steps)) +
    ggplot2::labs(y = .mc_value_label(x))
  if (is.null(brackets)) return(p)
  p +
    ggplot2::geom_segment(
      ggplot2::aes(x = .data$from, xend = .data$to, y = .data$y,
                   yend = .data$y),
      data = brackets, inherit.aes = FALSE, colour = "grey35",
      linewidth = 0.35) +
    ggplot2::geom_segment(
      ggplot2::aes(x = .data$at, xend = .data$at, y = .data$y,
                   yend = .data$drop),
      data = rbind(cbind(brackets, at = brackets$from),
                   cbind(brackets, at = brackets$to)),
      inherit.aes = FALSE, colour = "grey35", linewidth = 0.35) +
    ggplot2::geom_text(
      ggplot2::aes(x = (.data$from + .data$to) / 2, y = .data$y,
                   label = .data$text),
      data = brackets, inherit.aes = FALSE, vjust = -0.35, size = 2.7,
      colour = "grey25")
}

# Both factors: the means of each group over the periods.
#' @noRd
.mc_interaction_plot <- function(means) {
  dodge <- ggplot2::position_dodge(width = 0.18)
  ggplot2::ggplot(means, ggplot2::aes(
    x = .data$period, y = .data$mean, colour = .data$group,
    fill = .data$group, group = .data$group)) +
    ggplot2::geom_line(position = dodge, linewidth = 0.8) +
    ggplot2::geom_linerange(
      ggplot2::aes(ymin = .data$ci_lower, ymax = .data$ci_upper),
      position = dodge, linewidth = 0.8, na.rm = TRUE) +
    ggplot2::geom_point(position = dodge, shape = 21, size = 2.8,
                        colour = "white", stroke = 0.8) +
    ggplot2::labs(y = "Mean and 95% interval")
}
