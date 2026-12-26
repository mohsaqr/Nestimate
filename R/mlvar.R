# ---- Multilevel Vector Autoregression (mlVAR) ----

#' Estimate multilevel vector autoregression networks
#'
#' @description
#' `build_mlvar()` fits a multilevel vector autoregression to intensive
#' longitudinal panel data and returns three networks. Researchers use it with
#' experience sampling or ecological momentary assessment data, where many
#' people are measured on many occasions.
#'
#' The temporal network is directed and holds fixed-effect lagged regression
#' coefficients. The weight in row `i`, column `j` is the effect of variable
#' `i` at an earlier occasion on variable `j` now, so edges run from the
#' earlier variable to the one it predicts. The contemporaneous network is
#' undirected and holds partial correlations of within-person residuals at the
#' same occasion. The between-subjects network is also undirected and holds
#' partial correlations of person means.
#'
#' Each variable is regressed, in a mixed model, on every variable `lag`
#' occasions earlier and on the other variables' person means. Temporal and
#' contemporaneous effects are fixed, and only intercepts are random. Temporal
#' and contemporaneous edges describe within-person relations averaged over
#' people. Between-subjects edges describe how people who differ in one
#' variable on average differ in another (Epskamp et al., 2018).
#'
#' Because only random intercepts are estimated, the networks do not show how
#' people differ in their dynamics. A temporal edge is a lagged predictive
#' association, and a contemporaneous edge has no temporal order. Call
#' [coefs()] for each temporal coefficient with its standard error, p-value,
#' and confidence interval, and inspect those values before interpreting any
#' single temporal edge.
#'
#' @details
#' Estimation is delegated to `idiographic::fit_mlvar()` with fixed temporal
#' and contemporaneous effects and `estimator = "lmer"`. The pipeline follows
#' these steps:
#'
#' 1. Drop rows with missing values in `id`, `day`, or `beep`, and grand-mean
#'    standardise each variable when `standardize = TRUE`.
#' 2. Expand the per-person, per-day occasion grid and right-join the original
#'    values to form the augmented panel.
#' 3. Add within-person lagged predictors and person-mean predictors.
#' 4. Fit a mixed model with `REML = FALSE` for each outcome on the
#'    within-person predictors, the other variables' person means, and a random
#'    intercept for `id`.
#' 5. Compute the contemporaneous partial correlations from the within-person
#'    residuals as `cor2pcor(D %*% cov2cor(cor(resid)) %*% D)`, where `D` holds
#'    the residual standard deviations of the models on its diagonal.
#' 6. Compute the between-subjects partial correlations as
#'    `cor2pcor(pseudoinverse(forcePositive(D (I - Gamma))))`. Here `Gamma`
#'    holds the coefficients of the person means, and `D` holds the inverse
#'    variances of the random intercepts on its diagonal.
#'
#' The p-values of the temporal coefficients are two-sided and come from the
#' normal distribution, and `significant` marks rows with `p < 0.05`.
#'
#' Results agree with `mlVAR::mlVAR()` to machine precision (largest difference
#' below `1e-10`) on 25 real ESM datasets from `openesm` and 20 simulated
#' configurations. They also match exactly the implementation that Nestimate
#' carried before 0.9.0, on all layers, coefficients, and observation counts,
#' across settings of `lag`, `standardize`, `day`, and `beep`.
#'
#' The temporal weight matrix has predictors in rows and outcomes in columns,
#' matching `mlVAR::getNet(, "temporal")`. It is the transpose of the matrix
#' `Beta` in `mlVAR`. Because edges are read from row to column, temporal edges
#' run from the predictor at `t - lag` to the outcome at `t`. Earlier versions
#' of Nestimate (1.0.9 and before) did not transpose this matrix, so edges
#' pointed the opposite way.
#'
#' When there is no between-person variance (a random-intercept standard
#' deviation of zero), the between-subjects network cannot be estimated. Since
#' Nestimate 0.9.0 this raises a warning and returns a zero matrix by
#' convention; earlier versions of Nestimate returned the zero matrix silently.
#'
#' ## Plotting and dispatch
#'
#' `plot()` draws all three networks side by side, or one network when `layer`
#' is set. It uses `cograph::splot()` when `cograph` is installed and base
#' graphics otherwise, and each network layer can also be drawn on its own.
#'
#' Because each layer is a wrapper around its weight matrix and carries no raw
#' data, the verbs that resample or reread the data, [bootstrap_network()],
#' [network_reliability()], and [centrality_stability()], fail on the fit and
#' on each layer. [bayes_certainty()] also refuses them because they are not
#' transition networks. [net_centrality()] and `summary()` read the weights and
#' work on each layer, and [coefs()] gives the model output.
#'
#' @param data A data frame with one row per measurement occasion. All column
#'   names listed in `vars`, `id`, `day`, and `beep` must exist in this table.
#' @param vars A character vector of at least two column names to model.
#' @param id A single column name identifying the person on each row.
#' @param day An optional column name identifying the day or session of each
#'   row. When supplied, lagged pairs are formed only within the same day. The
#'   default is `NULL`.
#' @param beep An optional column name numbering the measurement occasions.
#'   When `NULL` (the default), row position within each person and day is used.
#'   A column given here must number each occasion of a person, or of a person
#'   and day, only once.
#' @param lag A single number greater than or equal to `1` setting how many
#'   occasions back the temporal predictors lie. Setting `lag = 2` regresses each
#'   variable on every variable two occasions earlier, not lags `1` and `2`. The
#'   default is `1L`.
#' @param standardize A single logical value controlling whether each variable
#'   is grand-mean centred and divided by its pooled standard deviation before
#'   augmentation. The default is `FALSE`, matching the `scale = FALSE` setting
#'   in `mlVAR::mlVAR()` rather than that package's own `TRUE` default; `FALSE`
#'   is the only setting validated against `mlVAR`.
#' @param x A fitted object passed to `print()` or `plot()`.
#' @param ... Additional arguments passed to plotting helpers; not used by
#'   `print()` or `summary()`.
#' @param object A fitted object passed to `summary()`.
#' @param layer An optional character string choosing `"temporal"`,
#'   `"contemporaneous"`, or `"between"` for `plot()`. The default is `NULL`,
#'   which draws all three networks side by side.
#' @return
#' A list of three networks with model-level results stored as attributes. Each
#' layer is a network wrapper built from its weight matrix without raw data.
#'
#' * `temporal`: Directed network (method `"mlvar_temporal"`) of fixed-effect
#'   lagged coefficients, where entry `(i, j)` runs from predictor `i` at
#'   `t - lag` to outcome `j` at `t`.
#' * `contemporaneous`: Undirected network (method `"mlvar_contemporaneous"`)
#'   of partial correlations among within-person residuals.
#' * `between`: Undirected network (method `"mlvar_between"`) of partial
#'   correlations among person means.
#' * `coefs` attribute: Data frame returned by [coefs()], with one row per
#'   outcome-predictor pair and columns `outcome`, `predictor`, `beta`, `se`,
#'   `t`, `p`, `ci_lower`, `ci_upper`, and `significant`.
#' * `n_obs` attribute: Number of rows in the augmented panel after removing
#'   missing values.
#' * `n_subjects` attribute: Number of remaining subjects.
#' * `lag` attribute: Lag value used.
#' * `standardize` attribute: Whether variables were standardised before
#'   augmentation.
#'
#' `print()` reports the counts of subjects, observations, variables, lag, and
#' significant temporal edges, then returns its input invisibly. `summary()`
#' prints the three weight matrices and significant temporal edges, then
#' returns the [coefs()] table visibly, so at the console the table follows the
#' matrices. The package `idiographic` has its own `print()` and `summary()`
#' for this result, but those of Nestimate are the ones that run.
#' @references
#' Epskamp, S., Waldorp, L. J., M\enc{õ}{o}ttus, R., & Borsboom, D. (2018). The
#' Gaussian graphical model in cross-sectional and time-series data.
#' _Multivariate Behavioral Research_, 53(4), 453-480.
#' \doi{10.1080/00273171.2018.1454823}
#' @seealso
#' [build_network()]
#' @examples
#' # A three-variable ESM panel: 20 people x 20 beeps. `tired` is driven by
#' # `happy` one beep earlier, so the temporal network should recover it.
#' if (requireNamespace("lme4", quietly = TRUE)) {
#'   set.seed(1)
#'   n_beep <- 20
#'   ar1 <- function(n, phi) as.numeric(stats::filter(stats::rnorm(n), phi,
#'                                                    method = "recursive"))
#'   panel <- do.call(rbind, lapply(seq_len(20), function(i) {
#'     happy <- ar1(n_beep, 0.4)
#'     data.frame(
#'       id    = i,
#'       beep  = seq_len(n_beep),
#'       happy = happy + stats::rnorm(1),
#'       calm  = ar1(n_beep, 0.3) + stats::rnorm(1),
#'       tired = 0.5 * c(0, happy[-n_beep]) + stats::rnorm(n_beep) +
#'               stats::rnorm(1)
#'     )
#'   }))
#'   fit <- build_mlvar(panel, vars = c("happy", "calm", "tired"),
#'                      id = "id", beep = "beep")
#'   fit
#'   coefs(fit)
#'   summary(fit)
#' }
#'
#' @importFrom idiographic fit_mlvar
#' @export
build_mlvar <- function(data, vars, id,
                        day = NULL, beep = NULL,
                        lag = 1L,
                        standardize = FALSE) {
  # ---- Input validation ----
  .assert(
    "`data` must be a data.frame" = is.data.frame(data),
    "`vars` must be a character vector of at least 2 column names" =
      is.character(vars) && length(vars) >= 2L,
    "`id` must be a single column name" =
      is.character(id) && length(id) == 1L,
    "`lag` must be a single number >= 1" =
      is.numeric(lag) && length(lag) == 1L && !is.na(lag) && lag >= 1L,
    "`standardize` must be TRUE or FALSE" =
      is.logical(standardize) && length(standardize) == 1L
  )

  required <- c(vars, id)
  if (!is.null(day))  required <- c(required, day)
  if (!is.null(beep)) required <- c(required, beep)
  missing_cols <- setdiff(required, names(data))
  if (length(missing_cols) > 0L) {
    stop(errorCondition(paste0("Columns not found in data: ",
         paste(missing_cols, collapse = ", ")),
                        class = "nestimate_bad_input", call = NULL))
  }

  lag <- as.integer(lag)

  # The importFrom(idiographic, fit_mlvar) above is load-bearing: it loads
  # idiographic's namespace before Nestimate registers its S3 methods, so
  # Nestimate's print/summary.net_mlvar are registered last and win. Without
  # it idiographic loaded lazily here and replaced them on the first fit.
  # Estimation is owned by idiographic; verified exactly equal (max abs
  # delta == 0 on all three layers, coefs, and n_obs) to the former
  # in-package lmer pipeline across lag/standardize/day/beep configs.
  fit <- idiographic::fit_mlvar(
    data, vars = vars, id = id, day = day, beep = beep,
    lags = lag,
    estimator = "lmer", temporal = "fixed", contemporaneous = "fixed",
    scale = standardize
  )

  stopifnot(
    "idiographic::fit_mlvar() did not return the three network layers" =
      all(c("temporal", "contemporaneous", "between") %in% names(fit)),
    "idiographic::fit_mlvar() result carries no coefficient table" =
      is.data.frame(attr(fit, "coefs"))
  )

  # Re-wrap each layer through Nestimate's own constructor so the return
  # contract (fields, meta, class) is byte-identical to the pre-delegation
  # object regardless of idiographic's internal netobject flavour.
  # idiographic (like mlVAR's Beta) stores the temporal matrix as outcome x
  # predictor. A netobject reads its weights from row to column, so the
  # matrix is transposed to predictor x outcome: the edge then runs from the
  # lagged predictor to the outcome, as mlVAR::getNet(, "temporal") and
  # plot.mlVAR() draw it (both use t(Beta)).
  nets <- list(
    temporal        = .wrap_netobject(t(fit$temporal$weights),
                                      method   = "mlvar_temporal",
                                      directed = TRUE),
    contemporaneous = .wrap_netobject(fit$contemporaneous$weights,
                                      method   = "mlvar_contemporaneous",
                                      directed = FALSE),
    between         = .wrap_netobject(fit$between$weights,
                                      method   = "mlvar_between",
                                      directed = FALSE)
  )

  # Model-level metadata lives in attributes so the list stays a pure
  # netobject_group (each element is a netobject). Use coefs(fit) to
  # retrieve the tidy coefs data.frame.
  # Two-sided normal p-values from the upper tail, 2 * pnorm(-|t|):
  # idiographic's 2 * (1 - pnorm(|t|)) underflows to exactly 0 once |t|
  # exceeds about 8.3.
  coef_table <- attr(fit, "coefs")
  coef_table$p <- 2 * stats::pnorm(-abs(coef_table$t))
  coef_table$significant <- coef_table$p < 0.05
  attr(nets, "coefs")       <- coef_table
  attr(nets, "n_obs")       <- attr(fit, "n_obs")
  attr(nets, "n_subjects")  <- attr(fit, "n_subjects")
  attr(nets, "lag")         <- lag
  attr(nets, "standardize") <- standardize
  attr(nets, "group_col")   <- "network_type"

  class(nets) <- c("net_mlvar", "netobject_group")
  nets
}

#' Tabulate the temporal coefficients of an mlVAR fit
#'
#' @description
#' `coefs()` returns the temporal coefficients of a [build_mlvar()] fit as a
#' data frame, one row per `(outcome, predictor)` pair: the fixed-effect
#' lagged regression coefficients that make up the temporal network, with
#' their standard errors and tests.
#'
#' Only the within-person (temporal) coefficients are tabulated. The
#' between-subjects effects that enter the between-subjects network through
#' the `D (I - Gamma)` transformation are not given as a table of their own.
#' The p-values are not adjusted for the number of coefficients, and
#' `significant` is `p < 0.05` for each coefficient on its own.
#'
#' @param x A `net_mlvar` from [build_mlvar()]. A `net_gimme` from
#'   [build_gimme()] has a method too, which returns idiographic's table of
#'   per-person coefficients (see [build_gimme()]). Any other object raises
#'   an error of class `nestimate_bad_input`.
#' @param ... Not used.
#' @return A data frame with one row per `(outcome, predictor)` pair and the
#'   columns `outcome` (the variable predicted), `predictor` (the variable at
#'   the earlier occasion), `beta` (the fixed-effect coefficient), `se` (its
#'   standard error), `t` (`beta / se`), `p` (the two-sided p-value from the
#'   normal distribution, `2 * pnorm(-abs(t))`, which stays above zero for
#'   large `t`), `ci_lower` and `ci_upper` (the 95% Wald interval,
#'   `beta` plus or minus `qnorm(0.975)` standard errors) and `significant`
#'   (`p < 0.05`).
#' @inherit build_mlvar examples
#' @note The \pkg{idiographic} package exports a function with the same
#'   name. With both packages attached, the one attached last masks the
#'   other; write `Nestimate::coefs()` to call this one.
#' @export
coefs <- function(x, ...) {
  UseMethod("coefs")
}

#' @rdname coefs
#' @export
coefs.net_mlvar <- function(x, ...) {
  attr(x, "coefs")
}

#' @rdname coefs
#' @export
coefs.default <- function(x, ...) {
  stop(errorCondition(paste0("No coefs() method for object of class '",
       class(x)[1], "'"),
                      class = "nestimate_bad_input", call = NULL))
}

# ---- S3 methods --------------------------------------------------------

#' @rdname build_mlvar
#' @export
print.net_mlvar <- function(x, ...) {
  coef_df <- attr(x, "coefs")
  d <- nrow(x[[1L]]$weights)
  n_sig <- sum(coef_df$significant, na.rm = TRUE)
  n_tot <- nrow(coef_df)

  cat(sprintf("mlVAR result: %d subjects, %d observations, %d variables (lag %d)\n",
              attr(x, "n_subjects"),
              attr(x, "n_obs"),
              d,
              attr(x, "lag")))
  cat(sprintf("  temporal        %d x %d directed    (%d/%d edges significant at p<0.05)\n",
              d, d, n_sig, n_tot))
  cat(sprintf("  contemporaneous %d x %d undirected\n", d, d))
  cat(sprintf("  between         %d x %d undirected\n", d, d))
  cat("coefs(fit) for the coefficient table;",
      "plot(fit, layer = \"temporal\") to draw one network.\n")
  invisible(x)
}

#' @rdname build_mlvar
#' @export
summary.net_mlvar <- function(object, ...) {
  coef_df <- attr(object, "coefs")
  # The layers are read by position (temporal, contemporaneous, between), so
  # a fit whose layers were renamed with rename_models() still summarises.
  vars    <- rownames(object[[1L]]$weights)
  d       <- length(vars)

  cat("=== mlVAR Summary ===\n")
  cat("Subjects:",      attr(object, "n_subjects"),
      " | Observations:", attr(object, "n_obs"),
      " | Variables:",  d,
      " | Lag:",        attr(object, "lag"), "\n")
  cat("Standardized:",  attr(object, "standardize"), "\n\n")

  cat("--- Temporal Network (rows: predictor at t - lag; columns: outcome) ---\n")
  print(round(object[[1L]]$weights, 4))
  cat("\n")

  sig_rows <- coef_df[coef_df$significant, , drop = FALSE]
  if (nrow(sig_rows) > 0L) {
    cat("Significant temporal edges (p < 0.05):\n")
    sig_print <- sig_rows[, c("outcome", "predictor",
                              "beta", "se", "t", "p"), drop = FALSE]
    sig_print$beta <- round(sig_print$beta, 4)
    sig_print$se   <- round(sig_print$se, 4)
    sig_print$t    <- round(sig_print$t, 3)
    sig_print$p    <- signif(sig_print$p, 3)
    rownames(sig_print) <- NULL
    print(sig_print)
  } else {
    cat("No significant temporal edges at p < 0.05.\n")
  }
  cat("\n")

  cat("--- Contemporaneous Network ---\n")
  print(round(object[[2L]]$weights, 4))
  cat("\n")

  cat("--- Between-Subjects Network ---\n")
  print(round(object[[3L]]$weights, 4))
  cat("\n")

  coef_df
}

#' @rdname build_mlvar
#' @export
plot.net_mlvar <- function(x, layer = NULL, ...) {
  # Nestimate draws its own layers: idiographic's plot.net_mlvar transposes
  # the temporal matrix (it stores outcome x predictor), which would reverse
  # the predictor -> outcome edges Nestimate stores.
  layers <- c("temporal", "contemporaneous", "between")
  if (!is.null(layer)) layers <- .ho_match_arg(layer, "layer", layers)
  if (length(layers) > 1L) {
    op <- graphics::par(mfrow = c(1L, length(layers)), mar = c(2, 2, 3, 2))
    on.exit(graphics::par(op), add = TRUE, after = FALSE)
  }
  # by position, so a fit renamed with rename_models() still draws
  all_layers <- c("temporal", "contemporaneous", "between")
  lapply(layers, \(nm) .mlvar_draw_layer(x[[match(nm, all_layers)]], nm, ...))
  invisible(x)
}

# One mlVAR layer: cograph::splot() when installed, otherwise the base
# graphics circle shared with compare_networks().
.mlvar_draw_layer <- function(net, nm, ...) {
  ttl <- paste0(toupper(substring(nm, 1L, 1L)), substring(nm, 2L))
  if (requireNamespace("cograph", quietly = TRUE)) {
    cograph::splot(net, title = ttl, ...)
  } else {
    .cn_draw_network_base(net$weights, ttl, signed = TRUE,
                          directed = isTRUE(net$directed))
  }
  invisible(NULL)
}
