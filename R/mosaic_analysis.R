# ---- mosaic_analysis(): two-variable chi-square + flat mosaic ----
#
# A self-contained categorical association analysis for two columns of a
# data.frame: contingency table -> min-count filtering -> chi-square (or
# Fisher) test -> Cramer's V effect size -> standardized residuals -> a flat
# ggplot2 mosaic (shared .mosaic_flat_draw renderer, ColorBrewer RdBu
# ramp). Ported from Saqrmisc::mosaic_analysis(), rewritten in base R
# (no dplyr / tibble / vcd) with tidy one-row-per-cell output.


# Cramer's V effect-size interpretation, using Cohen's df-adjusted thresholds.
#' @noRd
.interpret_cramers_v <- function(v, df) {
  if (is.na(v)) return(NA_character_)
  thr <- if (df <= 1L) {
    c(small = 0.10, medium = 0.30, large = 0.50)
  } else if (df == 2L) {
    c(small = 0.07, medium = 0.21, large = 0.35)
  } else if (df == 3L) {
    c(small = 0.06, medium = 0.17, large = 0.29)
  } else {
    c(small = 0.05, medium = 0.15, large = 0.25)
  }
  if (v < thr["small"])  return("negligible")
  if (v < thr["medium"]) return("small")
  if (v < thr["large"])  return("medium")
  "large"
}


#' Test and draw the association of two categorical variables
#'
#' @description
#' `mosaic_analysis()` tests whether two categorical columns of a data frame
#' are associated and draws the result as a mosaic. It builds a contingency
#' table of the two variables, drops categories with fewer than `min_count`
#' rows, and runs a test of independence. For unnested data, it runs a Pearson
#' chi-square test or a Fisher exact test. It computes Cramer's V with an
#' effect-size label, and builds a flat mosaic in which tile area shows cell
#' count and tile fill shows the standardised residual. It also returns a
#' per-cell data frame with one row per cell.
#'
#' The p-value tests the null hypothesis that the two variables are
#' independent. In large samples, almost any departure reaches statistical
#' significance, so read Cramer's V to judge the size of the association. The
#' label uses Cohen's (1988) thresholds for `k - 1` (Cohen's w divided by the
#' square root of `k - 1`), where `k` is the smaller of the row and column
#' counts after dropping sparse categories (not the test degrees of freedom
#' `(rows - 1) * (columns - 1)`):
#'
#' * `0.10`, `0.30`, and `0.50` for small, medium, and large when `k - 1 = 1`
#' * `0.07`, `0.21`, and `0.35` when `k - 1 = 2`
#' * `0.06`, `0.17`, and `0.29` when `k - 1 = 3`
#' * `0.05`, `0.15`, and `0.25` when `k - 1` is `4` or more
#'
#' A value below the small threshold receives the label `"negligible"`.
#' Standardised residuals are roughly standard normal under independence, so
#' values beyond about plus or minus `2` mark cells with more or fewer rows
#' than independence predicts. With many cells, some residuals cross that
#' threshold by chance.
#'
#' @details
#' ## Nested data
#'
#' Standard Pearson tests assume every row is independent. When observations
#' repeat inside learners, classrooms, or other clusters, set `nested = TRUE`
#' and supply `actor`. Each method below computes a cluster-aware test and a
#' residual matrix used to fill the mosaic.
#'
#' * `"rao_scott"`: Applies Rao-Scott second-order adjustment to chi-square,
#'   reported as an F statistic with fractional degrees of freedom (as
#'   `survey::svychisq()`). `design_effect` is the mean generalised design
#'   effect, and each cell residual is the standardised residual divided by the
#'   square root of that cell's design effect.
#' * `"donner_klar"`: Divides Pearson's chi-square within each group by
#'   `1 + (m - 1) * rho`, where `m` is the cluster size and `rho` (`icc`) is
#'   the ANOVA intracluster correlation of the variable that varies within
#'   clusters. One variable must be constant within each cluster, and residuals
#'   divide the standardised residual by the square root of the group factor.
#' * `"cmh"`: Runs a generalised Cochran-Mantel-Haenszel test that treats each
#'   cluster as a stratum. Both variables must vary within clusters, and
#'   residuals equal summed observed minus expected counts over the square root
#'   of summed hypergeometric variances.
#' * `"gee"`: Fits a marginal model for `var2` given `var1` with an identity
#'   link and independence working correlation, using a cluster-robust sandwich
#'   covariance and Wald chi-square on `(rows - 1) * (columns - 1)` degrees of
#'   freedom. Residuals divide the share of `var2` within a `var1` level minus
#'   the pooled share by its cluster-robust standard error.
#' * `"glmm"`: Fits a log-linear Poisson mixed model of cluster-by-cell counts
#'   with random intercepts for cluster-by-`var1` and cluster-by-`var2` at
#'   every `actor` level (`lme4::glmer(nAGQ = 0)`), reporting a Wald chi-square
#'   on the interaction. Residuals divide observed minus expected counts under
#'   independence by their cluster-robust standard error.
#' * `"gee_adjusted"`: Applies the bias-reduced (`CR2`) cluster-robust
#'   covariance of Bell and McCaffrey (2002) to the `"gee"` test, reported as
#'   an F statistic with estimated denominator degrees of freedom (Pustejovsky
#'   and Tipton 2018). Residuals match `"gee"`.
#' * `"permutation"`: Compares Pearson's chi-square against 10,000 permutations
#'   of whole actors across levels of the variable that is constant within
#'   actors, so the p-value depends on the random seed. `df` is `NA`,
#'   `design_effect` is the mean permuted statistic divided by
#'   `(rows - 1) * (columns - 1)`, and residuals are each cell count minus its
#'   permutation mean, divided by its permutation standard deviation.
#'
#' When `actor` has multiple columns, methods other than `"glmm"` use the first
#' (outermost) column. Regardless of the test chosen, Cramer's V stays the
#' pooled-table effect size.
#'
#' ## Plotting and redrawing
#'
#' Constructing the object builds the plot without drawing it on the active
#' device. `plot()` redraws the flat mosaic from the stored table and residuals
#' so you can change styling arguments without re-running the test. Undefined
#' clustered residuals are replaced by `0` when drawn.
#'
#' @param data A data frame containing `var1` and `var2`. Rows missing values
#'   on either variable (or on `actor` columns) are removed before filtering. The
#'   function stops if `var1` or `var2` is missing from `data` or if no complete
#'   rows remain.
#' @param var1 The name of the first variable, drawn as the columns of the
#'   mosaic. Column width reflects its marginal share in the filtered table.
#' @param var2 The name of the second variable, stacked within each column.
#' @param min_count The minimum number of rows required to keep a category.
#'   Categories of either variable below this count in the full complete-case
#'   table are dropped in one pass before testing, with default `10L`. If fewer
#'   than two categories remain on either axis, the function stops.
#' @param test The test reported when `nested = FALSE`, defaulting to `"chisq"`
#'   for Pearson's chi-square test. `"fisher"` requests Fisher's exact test,
#'   which is exact for 2 by 2 tables and uses 10,000 simulated tables otherwise
#'   (so the p-value depends on the random seed and cannot fall below
#'   `1 / 10001`). Cramer's V and the residuals always come from Pearson's
#'   chi-square without Yates' continuity correction; the chi-square test
#'   reported for a 2 by 2 table keeps the correction. Supplying `test` when
#'   `nested = TRUE` triggers a warning and is ignored.
#' @param percentage_base Controls the denominator for `pct` in `counts` and
#'   for `"percent"` tile labels. `"total"` (default) uses the full filtered
#'   table, `"row"` uses each level of `var1`, and `"column"` uses each level of
#'   `var2`.
#' @param tile_label Controls the text printed inside each mosaic tile. Options
#'   are `"count"` (default), `"percent"`, `"residual"`, `"category"` (the `var2`
#'   level), and `"none"`.
#' @param title The plot title, defaulting to `""` for no title.
#' @param ... Extra styling options for the flat mosaic or for `plot()`.
#'   Accepted names are:
#'   * Labels: `col_label_side`, `row_label_side`, `col_label_angle`,
#'     `row_label_angle`, `label_size`, `min_label_h`, `min_label_w`
#'   * Legend: `show_legend`, `legend_position`, `legend_size`, `legend_title`
#'   * Fill: `range`, `palette` (defaulting to the ColorBrewer RdBu ramp)
#'   * Override: `pct_base`, which overrides `percentage_base` in the plot only
#'     Column labels rotate vertically when more than six columns are present,
#'     and `col_label_angle` sets a custom angle. Any other name in `...` stops
#'     the call. In `plot()`, these options, `title`, and `tile_label` override
#'     stored settings; in `print()` and `summary()`, they are ignored.
#' @param nested Controls whether rows are treated as clustered within actors
#'   (`TRUE`) or as independent observations (`FALSE`, default). Setting
#'   `nested = TRUE` switches the reported test to `nested_method` and requires
#'   `actor`.
#' @param nested_method Selects the clustered test when `nested = TRUE`:
#'   `"rao_scott"` (default), `"donner_klar"`, `"cmh"`, `"gee"`, `"glmm"`,
#'   `"permutation"`, or `"gee_adjusted"`. `"glmm"` requires the `lme4` package.
#'   If a method cannot run on the design, the call stops.
#' @param actor Column name or character vector of column names identifying
#'   clusters when `nested = TRUE`, ordered from outermost to innermost (for
#'   example, `c("Group", "Actor")`). Supplying `actor` or `nested_method` when
#'   `nested = FALSE` triggers a warning and ignores them.
#' @param report Controls whether the test summary is added as the plot
#'   subtitle and printed during construction as a one-row data frame with the
#'   columns of [mosaic_test()] except `note` (`TRUE` or `FALSE`, default). The
#'   test always appears in `stats` and in `print()`.
#' @param x A fitted result object passed to `plot()` or `print()`.
#' @param object A fitted result object passed to `summary()`.
#' @return
#' A result object containing the mosaic, tables, and test metadata. Calling
#' `print()` displays the sample size, test summary, Cramer's V with its label,
#' and dropped categories, then returns the object invisibly. Calling
#' `summary()` returns `counts` with a one-row test summary attached as the
#' `"stats"` attribute. Calling `plot()` draws the mosaic with any supplied
#' overrides and returns the plot invisibly.
#'
#' * `plot`: The flat mosaic plot. Building the object does not draw it.
#' * `counts`: A data frame with one row per `(var1, var2)` cell containing the
#'   two variable columns, `observed`, `expected` (rounded to 3 decimals),
#'   `residual` (the standardised residual, or the nested test's residual,
#'   rounded to 3 decimals, `NA` where undefined and drawn at `0`), and `pct`
#'   (rounded to 2 decimals on `percentage_base`).
#' * `stats`: A one-row data frame with `test`, `statistic` (rounded to 3
#'   decimals), `df`, `p_value` (4 significant digits), `cramers_v` (rounded to
#'   3 decimals), `effect_size`, and `n`. For Fisher's exact test, `statistic`
#'   and `df` are `NA`. When `nested = TRUE`, `df` is rounded to 3 decimals,
#'   `df2` (the denominator degrees of freedom of an F statistic, rounded to 1
#'   decimal, `NA` for the other tests) follows `df`, and `clusters`,
#'   `design_effect`, and `icc` (rounded to 3 decimals) follow `n`; when
#'   `nested = FALSE`, those four columns are absent.
#' * `test`: The test result object for unnested tests, or `NULL` for nested
#'   tests.
#' * `actor`: Present only when `nested = TRUE`, holding the `actor` column
#'   names.
#' * `cramers_v`, `effect_size`: Unrounded Cramer's V (from uncorrected Pearson
#'   chi-square so a perfect 2 by 2 table equals `1`) and its effect-size
#'   label.
#' * `table`: The filtered contingency table.
#' * `removed`: A list with `var1` and `var2` naming the dropped categories.
#' * `n_original`, `n_filtered`: Complete-case row counts before and after
#'   dropping sparse categories.
#' * `vars`: Named character vector of the two variable names.
#' * `plot_parts`, `plot_args`: Stored residual matrix, table, optional
#'   subtitle, and styling arguments used by `plot()`.
#' @references
#' Cohen, J. (1988). _Statistical power analysis for the behavioral sciences_
#' (2nd ed.). Lawrence Erlbaum.
#'
#' Rao, J. N. K., & Scott, A. J. (1984). On chi-squared tests for multiway
#' contingency tables with cell proportions estimated from survey data. _The
#' Annals of Statistics_, 12(1), 46-60. \doi{10.1214/aos/1176346391}
#'
#' Donner, A., & Klar, N. (1994). Methods for comparing event rates in
#' intervention studies when the unit of allocation is a cluster. _American
#' Journal of Epidemiology_, 140(3), 279-289.
#' \doi{10.1093/oxfordjournals.aje.a117247}
#'
#' Gail, M. H., Mark, S. D., Carroll, R. J., Green, S. B., & Pee, D. (1996). On
#' design considerations and randomization-based inference for community
#' intervention trials. _Statistics in Medicine_, 15(11), 1069-1092.
#'
#' Bell, R. M., & McCaffrey, D. F. (2002). Bias reduction in standard errors
#' for linear regression with multi-stage samples. _Survey Methodology_, 28(2),
#' 169-181.
#'
#' Pustejovsky, J. E., & Tipton, E. (2018). Small-sample methods for
#' cluster-robust variance estimation and hypothesis testing in fixed effects
#' models. _Journal of Business & Economic Statistics_, 36(4), 672-683.
#' \doi{10.1080/07350015.2016.1247004}
#'
#' Phipson, B., & Smyth, G. K. (2010). Permutation p-values should never be
#' zero: Calculating exact p-values when permutations are randomly drawn.
#' _Statistical Applications in Genetics and Molecular Biology_, 9(1),
#' Article 39. \doi{10.2202/1544-6115.1585}
#'
#' Landis, J. R., Heyman, E. R., & Koch, G. G. (1978). Average partial
#' association in three-way contingency tables: A review and discussion of
#' alternative tests. _International Statistical Review_, 46(3), 237-254.
#' \doi{10.2307/1402373}
#'
#' Liang, K.-Y., & Zeger, S. L. (1986). Longitudinal data analysis using
#' generalized linear models. _Biometrika_, 73(1), 13-22.
#' \doi{10.1093/biomet/73.1.13}
#'
#' Agresti, A. (2013). _Categorical data analysis_ (3rd ed.), chapter
#' 13. Wiley.
#' @seealso
#' `mosaic_plot` for the network/table mosaic (which also accepts
#' `style = "flat"`); `mosaic_test` for every test, clustered or not, side by
#' side in one table.
#' @examples
#' data(group_regulation_long, package = "Nestimate")
#' res <- mosaic_analysis(group_regulation_long, "Course", "Action",
#'                        min_count = 20)
#' res
#' head(summary(res))
#' \donttest{
#' plot(res, tile_label = "percent")
#'
#' # Actions are nested in students: Rao-Scott test by student
#' nested <- mosaic_analysis(group_regulation_long, "Course", "Action",
#'                           nested = TRUE, actor = "Actor")
#' nested
#' }
#' @export
mosaic_analysis <- function(data, var1, var2, min_count = 10L,
                            test = c("chisq", "fisher"),
                            percentage_base = c("total", "row", "column"),
                            tile_label = c("count", "percent", "residual",
                                           "category", "none"),
                            title = "", ..., nested = FALSE,
                            nested_method = c("rao_scott", "donner_klar",
                                              "cmh", "gee", "glmm",
                                              "permutation",
                                              "gee_adjusted"),
                            actor = NULL, report = FALSE) {
  .assert(
    "'data' must be a data.frame" = is.data.frame(data),
    "'data' has no rows"          = nrow(data) > 0L,
    "'var1' must be a single column name" =
      is.character(var1) && length(var1) == 1L,
    "'var2' must be a single column name" =
      is.character(var2) && length(var2) == 1L
  )
  method <- .resolve_nesting(nested, match.arg(nested_method),
                             !missing(test), !missing(nested_method), actor,
                             other = "test")
  test            <- if (is.null(method)) match.arg(test) else "chisq"
  percentage_base <- match.arg(percentage_base)
  tile_label      <- match.arg(tile_label)
  min_count       <- as.integer(min_count)
  if (!var1 %in% names(data)) stop(errorCondition(
    paste0("Variable '", var1, "' not found in data."),
    class = "nestimate_bad_input", call = NULL))
  if (!var2 %in% names(data)) stop(errorCondition(
    paste0("Variable '", var2, "' not found in data."),
    class = "nestimate_bad_input", call = NULL))
  nested <- !is.null(method)
  if (nested) {
    .assert("`actor` must name one or more columns of `data` when nested = TRUE" =
              is.character(actor) && length(actor) >= 1L &&
              !anyNA(actor) && !anyDuplicated(actor))
    missing_cols <- setdiff(actor, names(data))
    if (length(missing_cols)) stop(errorCondition(
      sprintf("`actor` column(s) not found in data: %s.",
              paste(missing_cols, collapse = ", ")),
      class = "nestimate_bad_input", call = NULL))
    if (any(c(var1, var2) %in% actor)) stop(errorCondition(
      "`actor` must not include `var1` or `var2`.",
      class = "nestimate_bad_input", call = NULL))
  } else {
    actor <- NULL   # already warned by .resolve_nesting()
  }

  # Complete cases on the two variables (and the actor columns), coerced
  # to factors.
  used <- c(var1, var2, actor)
  keep_rows <- Reduce(`&`, lapply(used, function(v) !is.na(data[[v]])))
  clean <- data[keep_rows, used, drop = FALSE]
  if (nrow(clean) == 0L) {
    stop(errorCondition("No complete cases after removing missing values.",
                        class = "nestimate_bad_input", call = NULL))
  }
  clean[[var1]] <- factor(clean[[var1]])
  clean[[var2]] <- factor(clean[[var2]])

  full_tab <- table(clean[[var1]], clean[[var2]])
  keep1 <- names(which(rowSums(full_tab) >= min_count))
  keep2 <- names(which(colSums(full_tab) >= min_count))
  removed <- list(var1 = setdiff(rownames(full_tab), keep1),
                  var2 = setdiff(colnames(full_tab), keep2))

  filtered <- clean[clean[[var1]] %in% keep1 & clean[[var2]] %in% keep2, ,
                    drop = FALSE]
  filtered[[var1]] <- droplevels(filtered[[var1]])
  filtered[[var2]] <- droplevels(filtered[[var2]])
  tab <- table(filtered[[var1]], filtered[[var2]])
  if (nrow(tab) < 2L || ncol(tab) < 2L) {
    stop(errorCondition(
      "Not enough categories remain after filtering; lower 'min_count'.",
      class = "nestimate_bad_input", call = NULL))
  }

  # Chi-square is always computed (for residuals + Cramer's V); the reported
  # test object is Fisher's when requested.
  chi <- suppressWarnings(stats::chisq.test(tab))
  if (identical(test, "fisher")) {
    htest    <- stats::fisher.test(tab, simulate.p.value = TRUE, B = 10000L)
    p_value  <- htest$p.value
    stat_val <- NA_real_
    df_val   <- NA_real_
  } else {
    htest    <- chi
    p_value  <- chi$p.value
    stat_val <- as.numeric(chi$statistic)
    df_val   <- as.numeric(chi$parameter)
  }

  # Cramer's V is defined on the uncorrected Pearson statistic (Cramer
  # 1946): with Yates' correction a perfect 2 x 2 association gave V < 1.
  n  <- sum(tab)
  k  <- min(dim(tab))
  cramers_v   <- sqrt(.nest_pearson(unclass(tab))$x2 / (n * (k - 1L)))
  effect_size <- .interpret_cramers_v(cramers_v, k - 1L)

  # Clustered test: one table per actor, the residuals and the test from
  # the chosen method. Cramer's V stays the pooled-table effect size.
  residual_mat <- chi$stdres
  nested_test <- NULL
  if (nested) {
    lv <- filtered[, actor, drop = FALSE]
    key <- do.call(paste, c(unname(lapply(lv, as.character)), sep = "\r"))
    first <- !duplicated(key)
    arr <- unclass(table(filtered[[var1]], filtered[[var2]],
                         factor(key, levels = unique(key))))
    fit <- .nested_association(arr, method,
                               levels = lv[first, , drop = FALSE],
                               predictor = "rows")
    residual_mat <- fit$residuals
    nested_test <- fit$test
    htest    <- NULL
    p_value  <- fit$test$p_value
    stat_val <- fit$test$statistic
    df_val   <- fit$test$df
  }

  # Tidy one-row-per-cell output: observed / expected / std residual / percent.
  cells <- expand.grid(v1 = rownames(tab), v2 = colnames(tab),
                       KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  idx <- cbind(cells$v1, cells$v2)
  observed <- as.numeric(tab[idx])
  base_den <- switch(percentage_base,
    total  = n,
    row    = as.numeric(rowSums(tab)[cells$v1]),
    column = as.numeric(colSums(tab)[cells$v2]))
  counts <- data.frame(
    observed = observed,
    expected = round(as.numeric(chi$expected[idx]), 3),
    residual = round(as.numeric(residual_mat[idx]), 3),
    pct      = round(observed / base_den * 100, 2),
    stringsAsFactors = FALSE
  )
  counts <- cbind(stats::setNames(cells, c(var1, var2)), counts)

  # The default table keeps its 1.0.12 columns; a nested test adds df2,
  # clusters, design_effect and icc.
  stats_df <- data.frame(
    test        = if (nested) nested_test$test else
      if (identical(test, "fisher")) "Fisher's exact" else "Chi-square",
    statistic   = round(stat_val, 3),
    df          = if (nested) round(df_val, 3) else df_val,
    p_value     = signif(p_value, 4),
    cramers_v   = round(cramers_v, 3),
    effect_size = effect_size,
    n           = n,
    stringsAsFactors = FALSE
  )
  if (nested) {
    stats_df <- data.frame(
      stats_df[c("test", "statistic", "df")],
      df2 = round(nested_test$df2, 1),
      stats_df[c("p_value", "cramers_v", "effect_size", "n")],
      clusters = nested_test$clusters,
      design_effect = round(nested_test$design_effect, 3),
      icc = round(nested_test$icc, 3),
      stringsAsFactors = FALSE)
  }

  # Flat mosaic via the shared renderer, fed the residual matrix directly
  # (no second decomposition). An undefined clustered residual (NA) is drawn
  # at 0, as mosaic_plot() draws undefined residuals. `tile_label`/`pct_base`
  # default from the named args but the caller's `...` overrides win, so
  # passing e.g. pct_base = "row" never collides. The plot is stored, not
  # drawn -- construction is silent; call plot() (or print $plot) to draw.
  draw_res <- residual_mat
  draw_res[!is.finite(draw_res)] <- 0
  flat_args <- utils::modifyList(
    c(list(title = title, tile_label = tile_label, pct_base = percentage_base),
      if (nested) list(legend_title = "Cluster-adjusted\nresidual")),
    list(...))
  .mosaic_flat_check_args(names(flat_args))
  # report = TRUE: the test reported, as the subtitle and a printed row.
  .assert("`report` must be TRUE or FALSE" =
            is.logical(report) && length(report) == 1L && !is.na(report))
  subtitle <- NULL
  if (report) {
    reported <- if (nested) nested_test else
      data.frame(test = stats_df$test, statistic = stat_val, df = df_val,
                 df2 = NA_real_, p_value = p_value, clusters = NA_integer_,
                 design_effect = NA_real_, icc = NA_real_,
                 stringsAsFactors = FALSE)
    subtitle <- .nested_test_label(reported)
    .mosaic_report(reported, method %||% test, n)
  }
  p <- do.call(.mosaic_flat_draw,
               c(list(res = draw_res, tab = tab), flat_args))
  if (!is.null(subtitle)) p <- p + ggplot2::labs(subtitle = subtitle)

  # Default objects keep their 1.0.12 fields; `actor` and the stored
  # subtitle are added only when used.
  plot_parts <- list(res = draw_res, tab = tab)
  if (!is.null(subtitle)) plot_parts$subtitle <- subtitle
  out <- list(
    plot        = p,
    counts      = counts,
    stats       = stats_df,
    test        = htest,
    cramers_v   = cramers_v,
    effect_size = effect_size,
    table       = tab,
    removed     = removed,
    n_original  = nrow(clean),
    n_filtered  = nrow(filtered),
    vars        = c(var1 = var1, var2 = var2),
    plot_parts  = plot_parts,
    plot_args   = flat_args
  )
  if (nested) out <- append(out, list(actor = actor), after = 11L)
  structure(out, class = c("mosaic_analysis", "list"))
}


#' @rdname mosaic_analysis
#' @export
plot.mosaic_analysis <- function(x, ...) {
  args <- utils::modifyList(x$plot_args, list(...))
  .mosaic_flat_check_args(names(args))
  p <- do.call(.mosaic_flat_draw,
               c(list(res = x$plot_parts$res, tab = x$plot_parts$tab), args))
  if (!is.null(x$plot_parts$subtitle)) {
    p <- p + ggplot2::labs(subtitle = x$plot_parts$subtitle)
  }
  print(p)
  invisible(p)
}


#' @rdname mosaic_analysis
#' @export
print.mosaic_analysis <- function(x, ...) {
  cat(sprintf("Mosaic analysis: %s x %s\n", x$vars[["var1"]], x$vars[["var2"]]))
  cat(sprintf("  N = %d (filtered from %d); table %d x %d\n",
              x$n_filtered, x$n_original, nrow(x$table), ncol(x$table)))
  s <- x$stats
  # A p-value below machine precision is stored as 0; it is not zero.
  p_text <- if (isTRUE(s$p_value < .Machine$double.eps)) {
    "p < 2.2e-16"
  } else {
    paste("p =", format(s$p_value))
  }
  if ("clusters" %in% names(s)) {        # a nested test
    cat(sprintf("  %s\n", .nested_test_label(x$stats)))
    cat(sprintf("  Actor: %s\n", paste(x$actor, collapse = " / ")))
  } else if (is.na(s$statistic)) {
    cat(sprintf("  %s: %s\n", s$test, p_text))
  } else {
    cat(sprintf("  %s: X2 = %.3f, df = %g, %s\n",
                s$test, s$statistic, s$df, p_text))
  }
  cat(sprintf("  Cramer's V = %.3f (%s)\n", s$cramers_v, s$effect_size))
  rm1 <- x$removed$var1; rm2 <- x$removed$var2
  if (length(rm1) || length(rm2)) {
    cat(sprintf("  Dropped (min_count): %s\n",
                paste(c(rm1, rm2), collapse = ", ")))
  }
  invisible(x)
}


#' @rdname mosaic_analysis
#' @export
summary.mosaic_analysis <- function(object, ...) {
  out <- object$counts
  attr(out, "stats") <- object$stats
  out
}
