# Mixed transition regression: the multinomial logit of each origin state with random
# intercepts for the nesting of transitions in sequences in actors.

# The engine of transition_regression(mixed = TRUE). For each origin state the counts of
# sequence s moving to next state j are given a Poisson model with the linear predictor of
# a baseline-category logit: log E[n_sj] = gamma_s + alpha_j + beta_j' z_s + a_uj + b_vj,
# with an intercept gamma_s per sequence, a random intercept a_uj ~ N(0, sd_actor^2) per
# actor and next state and b_vj ~ N(0, sd_unit^2) per unit and next state: exchangeable
# across next states, one variance per level. Integrating exp(gamma_s) out under a flat
# prior on gamma_s leaves the multinomial likelihood of the sequence's moves given its
# departures, so gamma_s is a random intercept with a fixed, very wide spread
# (.tm_sequence_sd). Estimating gamma_s as fixed intercepts instead absorbs part of the
# differences between actors: their spread came out at a third to two thirds of the truth.
# Maximum a posteriori with weak priors (.tm_priors).
.tm_fit <- function(x, covariates, actor, unit = NULL, drop_missing = FALSE,
                    covariate_data = NULL, by = NULL, session_progress = NULL,
                    within_between = NULL, standardize = TRUE) {
  bad <- function(msg) stop(errorCondition(msg, class = "nestimate_bad_input", call = NULL))
  if (!.tr_has_package("glmmTMB", "1.1.9")) {
    stop(errorCondition(paste0(
      "`mixed = TRUE` fits the model with the glmmTMB package (version 1.1.9 or later), which is not installed. ",
      "Install it with install.packages(\"glmmTMB\") and run the call again."),
      class = "nestimate_missing_package", call = NULL))
  }
  is_network <- inherits(x, c("netobject", "netobject_group", "net_clustering"))
  if (!is_network && !is.null(c(covariate_data, by, session_progress))) {
    bad("`covariate_data`, `by` and `session_progress` are read only when `x` is a network.")
  }
  trans <- if (is_network) {
    transition_data(x, covariate_data = covariate_data, by = by, session_progress = session_progress)
  } else x
  if (!is.data.frame(trans) || !all(c("sequence", "from", "to") %in% names(trans))) {
    bad("`x` must be a network or a table from transition_data().")
  }
  unit <- unit %||% "sequence"
  .tr_check_names(covariates)
  if (!is.character(covariates) || !length(covariates) || !all(covariates %in% names(trans))) {
    bad("With `mixed = TRUE`, `covariates` must name at least one column of the transitions.")
  }
  if (!is.character(actor) || length(actor) != 1L || !actor %in% names(trans) || actor %in% covariates) {
    bad("With `mixed = TRUE`, `actor` must name the column of the outer level of the nesting (for example the student).")
  }
  if (!is.character(unit) || length(unit) != 1L || !unit %in% names(trans) || unit %in% covariates) {
    bad("`unit` must be a column of the transitions and not a covariate.")
  }
  missing <- !stats::complete.cases(trans[covariates])
  if (any(missing)) {
    if (!isTRUE(drop_missing)) {
      stop(errorCondition(sprintf(
        "%d transitions have a missing covariate; pass drop_missing = TRUE to leave them out.",
        sum(missing)), class = "nestimate_missing_covariate", call = NULL))
    }
    message(sprintf("Left out %d of %d transitions (%d sequences) with a missing covariate.",
                    sum(missing), nrow(trans), length(unique(trans$sequence[missing]))))
    trans <- trans[!missing, , drop = FALSE]
  }
  if (!nrow(trans) || anyNA(trans$from) || anyNA(trans$to) || anyNA(trans[[actor]]) || anyNA(trans[[unit]]) ||
      anyNA(trans$sequence)) {
    bad("The transitions must have at least one row and no missing states, sequences, actors or units.")
  }
  within <- function(v) any(tapply(as.character(trans[[v]]), as.character(trans$sequence), function(z) length(unique(z))) > 1L)
  if (within(actor) || within(unit)) {
    bad("With `mixed = TRUE`, every sequence must belong to one `actor` and one `unit`.")
  }
  varies <- vapply(covariates, within, logical(1))
  if (any(varies)) {
    bad(sprintf("With `mixed = TRUE`, covariates must be constant within a sequence: %s varies. Fit it with `mixed = FALSE`.",
                paste(covariates[varies], collapse = ", ")))
  }
  # checked before the split: centred per actor and origin, the parts stay constant within a
  # sequence among one origin's departures, which is what each origin's model reads
  trans[covariates] <- lapply(trans[covariates], .tr_logical_levels)
  wb <- .tr_within_between(trans, covariates, within_between, actor)
  trans <- wb$transitions; covariates <- wb$covariates
  states <- unique(c(if (is.factor(trans$from)) levels(trans$from) else as.character(trans$from),
                     if (is.factor(trans$to)) levels(trans$to) else as.character(trans$to)))
  trans$from <- factor(trans$from, levels = states)
  trans$to <- factor(trans$to, levels = states)
  fit <- .tm_fit_states(trans, covariates, actor, unit, standardize)
  fit$within_between <- within_between
  fit
}

# The fit of every origin state on a checked table whose covariates are already prepared
# (split by `within_between` where asked). transition_cv() refits through it on each
# training fold, where the split parts vary within a sequence across origin states.
.tm_fit_states <- function(trans, covariates, actor, unit, standardize = TRUE) {
  states <- levels(trans$from)
  # the unit is nested in the actor: the same unit id under two actors is two units
  nested <- paste(trans[[actor]], trans[[unit]], sep = "\r")
  fits <- lapply(states, function(s) {
    rows <- trans$from == s
    # with one unit per actor among these departures the two levels are the same grouping:
    # only the actor's is fitted
    two_levels <- length(unique(nested[rows])) > length(unique(trans[[actor]][rows]))
    .tm_fit_row(trans[rows, , drop = FALSE], nested[rows], covariates, actor, two_levels, standardize)
  })
  names(fits) <- states
  conv <- vapply(fits, function(f) is.null(f$beta) || isTRUE(f$converged), logical(1))
  if (!all(conv)) {
    warning(warningCondition(sprintf("The fit did not converge for: %s.", paste(states[!conv], collapse = ", ")),
                             class = "nestimate_no_converge"))
  }
  structure(list(fits = fits, transitions = trans, covariates = covariates, actor = actor, unit = unit,
                 converged = conv, standardize = standardize), class = "net_transition_mixed")
}

# Is `package` installed, at `version` or later? A function of its own so that tests can
# stand in for a missing package.
.tr_has_package <- function(package, version = "0") {
  requireNamespace(package, quietly = TRUE) && utils::packageVersion(package) >= version
}

# Columns of the fixed part for next state `to`: next-state intercepts and next-state by
# covariate slopes, the reference next state dropped.
.tm_design <- function(to, newdata, covariates, to_levels) {
  z <- .tm_covariate_matrix(newdata, covariates)
  others <- to_levels[-1L]
  is_next <- outer(as.character(to), others, `==`) * 1
  # the next-state intercepts, then each covariate column for every next state, named as
  # model.matrix() names the interaction of the next state with the covariate
  blocks <- lapply(colnames(z), function(t) is_next * z[, t])
  mm <- do.call(cbind, blocks)
  colnames(mm) <- unlist(lapply(colnames(z), function(t)
    if (t == "(Intercept)") paste0(".next", others) else paste0(".next", others, ":", t)))
  mm
}

# The covariate columns with an intercept: a numeric covariate as one column, a categorical
# one as one column per level against the first (treatment coding, whatever the session's
# contrasts option).
.tm_covariate_matrix <- function(newdata, covariates) {
  df <- newdata[covariates]
  factors <- covariates[vapply(df, is.factor, logical(1))]
  stats::model.matrix(stats::as.formula(paste("~", paste(sprintf("`%s`", covariates), collapse = " + "))), df,
                      contrasts.arg = stats::setNames(rep(list("contr.treatment"), length(factors)), factors))
}

# Categorical covariates as factors over the levels seen among one origin state's
# departures, so that fitting and prediction build the same columns. A value outside those
# levels becomes missing.
.tm_as_levels <- function(d, xlevels) {
  d[names(xlevels)] <- lapply(names(xlevels), function(v) factor(as.character(d[[v]]), levels = xlevels[[v]]))
  d
}

# The spread, in log units, of the sequence intercepts that are integrated out: wide enough
# to be flat over any count of moves.
.tm_sequence_sd <- 20

.tm_priors <- data.frame(prior = c("normal(0, 5)", "gamma(1, 2)"), class = c("fixef", "ranef_sd"))

.tm_fit_row <- function(d, nested, covariates, actor, two_levels = TRUE, standardize = TRUE) {
  if (nrow(d) == 0L) return(list(empty = TRUE))
  to_levels <- levels(droplevels(d$to))
  if (length(to_levels) < 2L) return(list(single = to_levels))
  # a covariate with one value among this state's departures has no effect to estimate
  used <- covariates[vapply(covariates, function(v) length(unique(d[[v]])) > 1L, logical(1))]
  if (!length(used)) return(list(unestimable = TRUE, to_levels = to_levels))
  categorical <- used[!vapply(used, function(v) is.numeric(d[[v]]), logical(1))]
  # a factor keeps the order of its levels, so its first one is the reference, as in the plain fit
  xlevels <- lapply(stats::setNames(categorical, categorical), function(v)
    if (is.factor(d[[v]])) levels(droplevels(d[[v]])) else sort(unique(as.character(d[[v]]))))
  d <- .tm_as_levels(d, xlevels)
  # counts per sequence and next state, zeros included. The covariates (`grid`) and the
  # columns of the model (`cells`) are separate tables, so no covariate name can clash.
  sequences <- !duplicated(d$sequence)
  each <- rep(which(sequences), times = length(to_levels))
  grid <- d[each, used, drop = FALSE]
  next_state <- rep(to_levels, each = sum(sequences))
  ids <- as.character(d$sequence)
  n <- table(factor(ids, levels = ids[sequences]), factor(d$to, levels = to_levels))
  cells <- data.frame(n = as.vector(n), sequence = factor(ids[each]),
                      actor_to = paste(d[[actor]][each], next_state, sep = "\r"),
                      unit_to = paste(nested[each], next_state, sep = "\r"))
  # as in .tr_fit_rows(): fitted on the standardized covariates, reported in original units
  map <- .tr_standardizer(d[used], standardize)
  scaled <- grid
  scaled[names(map$center)] <- Map(function(v, m, s) (v - m) / s, grid[names(map$center)], map$center, map$scale)
  cells$X <- .tm_design(next_state, scaled, used, to_levels)
  n_warn <- 0L
  model <- if (two_levels) n ~ 0 + X + (1 | sequence) + (1 | actor_to) + (1 | unit_to) else
    n ~ 0 + X + (1 | sequence) + (1 | actor_to)
  # the first spread is held at its value, the others are estimated
  estimated <- if (two_levels) 2L else 1L
  spreads <- list(theta = c(log(.tm_sequence_sd), rep(0, estimated)))
  held <- list(theta = factor(c(NA, seq_len(estimated))))
  fit <- withCallingHandlers(
    glmmTMB::glmmTMB(model, family = stats::poisson, data = cells, priors = .tm_priors,
                     start = spreads, map = held),
    warning = function(w) {
      n_warn <<- n_warn + 1L
      invokeRestart("muffleWarning")
    })
  beta_all <- glmmTMB::fixef(fit)$cond
  keep <- grepl("^X", names(beta_all))
  covariance <- stats::vcov(fit)$cond
  spread <- sqrt(unlist(glmmTMB::VarCorr(fit)$cond))
  beta <- beta_all[keep]
  covariance <- covariance[keep, keep, drop = FALSE]
  if (length(map$center)) {
    # blocks of one term over the next states: the unit matrix acts on the terms
    terms <- colnames(.tm_covariate_matrix(grid, used))
    back <- kronecker(solve(.tr_unit_matrix(terms, map)), diag(length(to_levels) - 1L))
    aliased <- is.na(beta)
    beta[] <- back %*% replace(beta, aliased, 0)
    beta[aliased] <- NA_real_
    unknown <- !is.finite(covariance)
    covariance[] <- back %*% replace(covariance, unknown, 0) %*% t(back)
    covariance[unknown] <- NaN
  }
  list(beta = beta, vcov = covariance, to_levels = to_levels, covariates = used, xlevels = xlevels,
       units = length(unique(nested)), warnings = n_warn,
       sd = c(actor = unname(spread[["actor_to"]]),
              unit = if (two_levels) unname(spread[["unit_to"]]) else NA_real_),
       # an aliased coefficient or a covariance that is not finite cannot be drawn from
       converged = isTRUE(fit$fit$convergence == 0) && isTRUE(fit$sdr$pdHess) &&
         all(is.finite(beta)) && all(is.finite(covariance)))
}

#' @rdname transition_regression
#' @export
summary.net_transition_mixed <- function(object, ...) {
  rows <- lapply(names(object$fits), function(s) {
    f <- object$fits[[s]]
    base <- data.frame(from = s, transitions = sum(object$transitions$from == s))
    if (is.null(f$beta)) {
      return(cbind(base, units = NA_integer_, converged = NA, warnings = NA_integer_, sd_actor = NA_real_,
                   sd_unit = NA_real_, share_actor = NA_real_, share_unit = NA_real_))
    }
    total <- sum(f$sd^2, na.rm = TRUE) + pi^2 / 6   # the Gumbel error of one next state
    cbind(base, units = f$units, converged = f$converged, warnings = f$warnings, sd_actor = f$sd[["actor"]],
          sd_unit = f$sd[["unit"]], share_actor = f$sd[["actor"]]^2 / total, share_unit = f$sd[["unit"]]^2 / total)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' @rdname transition_regression
#' @export
print.net_transition_mixed <- function(x, ...) {
  fitted <- vapply(x$fits, function(f) !is.null(f$beta), logical(1))
  cat("Mixed transition regression (mixed = TRUE)\n")
  cat(sprintf("  %d transitions, %d origin states (%d with a mixed model), covariates: %s\n",
              nrow(x$transitions), length(x$fits), sum(fitted), paste(x$covariates, collapse = ", ")))
  nested <- any(vapply(x$fits, function(f) !is.null(f$sd) && !is.na(f$sd[["unit"]]), logical(1)))
  cat(sprintf("  random intercepts per %s%s, for every next state\n", x$actor,
              if (nested) sprintf(" and per %s within it", x$unit) else ""))
  cat("  summary() gives the fit of every origin state; transition_effects() and predicted_network() read the model.\n")
  invisible(x)
}

# Fixed-part probabilities of every next state (random effects at zero), averaged over the
# rows of `newdata`, for every row of `betas` (one set of fixed effects per row). Computed
# once per distinct covariate pattern and weighted by its count. Returns states x draws.
.tm_probabilities <- function(f, betas, newdata, states) {
  out <- matrix(0, length(states), nrow(betas), dimnames = list(states, NULL))
  if (isTRUE(f$empty)) return(out * NA_real_)
  if (is.null(f$beta)) {
    # one next state, or no covariate to estimate: the observed proportions at every value
    observed <- prop.table(table(factor(newdata$to, levels = states)))
    return(out + as.vector(observed))
  }
  newdata <- .tm_as_levels(newdata, f$xlevels)
  if (anyNA(newdata[f$covariates]) || !all(is.finite(betas))) return(out * NA_real_)
  key <- do.call(paste, c(newdata[f$covariates], sep = "\r"))
  first <- !duplicated(key)
  patterns <- newdata[first, f$covariates, drop = FALSE]
  weight <- as.vector(table(factor(key, levels = key[first])))
  k <- length(f$to_levels)
  # linear predictor of every pattern and next state under every draw
  design <- do.call(rbind, lapply(f$to_levels, function(j)
    .tm_design(rep(j, nrow(patterns)), patterns, f$covariates, f$to_levels)))
  eta <- array(design %*% t(betas[, paste0("X", colnames(design)), drop = FALSE]),
               dim = c(nrow(patterns), k, nrow(betas)))
  # softmax over the next states, the largest predictor subtracted for stability
  peak <- matrix(apply(eta, c(1L, 3L), max), nrow(patterns))
  p <- exp(sweep(eta, c(1L, 3L), peak))
  total <- matrix(apply(p, c(1L, 3L), sum), nrow(patterns))
  share <- vapply(seq_len(k), function(j)
    colSums(matrix(p[, j, ], nrow(patterns)) / total * weight) / sum(weight), numeric(nrow(betas)))
  out[f$to_levels, ] <- t(matrix(share, nrow = nrow(betas)))
  out
}

# Draws of the fixed effects from their estimated normal sampling distribution.
.tm_draws <- function(f, iter) {
  if (is.null(f$beta)) return(matrix(numeric(0), iter, 0L))
  if (!all(is.finite(f$beta)) || !all(is.finite(f$vcov))) {
    return(matrix(NA_real_, iter, length(f$beta), dimnames = list(NULL, names(f$beta))))
  }
  decomposition <- eigen(f$vcov, symmetric = TRUE)
  root <- decomposition$vectors %*% (sqrt(pmax(decomposition$values, 0)) * t(decomposition$vectors))
  draws <- matrix(stats::rnorm(iter * length(f$beta)), iter) %*% root
  draws <- sweep(draws, 2L, f$beta, `+`)
  colnames(draws) <- names(f$beta)
  draws
}

# A covariate of the departures `d` set to `value` (a named list of one value), on the scale
# of the fitted transitions.
.tm_set <- function(trans, d, value) {
  for (v in names(value)) {
    d[[v]] <- if (is.numeric(trans[[v]])) rep(value[[v]], nrow(d)) else
      factor(rep(as.character(value[[v]]), nrow(d)),
             levels = if (is.factor(trans[[v]])) levels(trans[[v]]) else sort(unique(as.character(trans[[v]]))))
  }
  d
}

# Per origin state: its fit, its departures, the estimate and (with `iter`) draws of the
# fixed effects. The draws are taken in the order of the origin states.
.tm_per_state <- function(x, iter = NULL) {
  trans <- x$transitions
  lapply(levels(trans$from), function(s) {
    f <- x$fits[[s]]
    list(f = f, d = trans[trans$from == s, , drop = FALSE],
         point = if (is.null(f$beta)) matrix(numeric(0), 1L, 0L) else matrix(f$beta, 1L, dimnames = list(NULL, names(f$beta))),
         draws = if (is.null(iter)) NULL else .tm_draws(f, iter))
  })
}

# Predicted probabilities with `value` set in every departure (g-computation, random effects
# at zero), as an array origin state x next state x draw (one draw for "point"). `value` is
# a named list of one value, or empty for the observed covariates. A level of a categorical
# covariate that never occurs among an origin state's departures has no estimate there: its
# probabilities are missing.
.tm_at <- function(x, per_state, value, which) {
  trans <- x$transitions
  states <- levels(trans$from)
  n <- if (which == "point") 1L else nrow(per_state[[1L]]$draws)
  slices <- lapply(per_state, function(st) {
    absent <- length(value) && !is.numeric(trans[[names(value)]]) &&
      !as.character(value[[1L]]) %in% as.character(st$d[[names(value)]])
    if (!nrow(st$d) || absent) return(matrix(NA_real_, length(states), n))
    .tm_probabilities(st$f, st[[which]], .tm_set(trans, st$d, value), states)
  })
  aperm(array(unlist(slices), dim = c(length(states), n, length(states))), c(3L, 1L, 2L))
}

# transition_effects() of a mixed fit: the same table as for a transition regression.
.tm_effects <- function(x, term, values, iter, level, min_probability, adjust, sort) {
  terms <- term %||% x$covariates
  lapply(terms, .tr_check_term, x = x)
  if (!is.null(values) && (length(terms) != 1L || length(values) != 2L)) {
    stop(errorCondition("`values` must be two values of one `term`, reference first.",
                        class = "nestimate_bad_input", call = NULL))
  }
  specs <- .tr_contrast_specs(x, terms, values)
  trans <- x$transitions
  states <- levels(trans$from)
  per_state <- .tm_per_state(x, iter)
  pooled <- prop.table(table(trans$from, trans$to), 1)
  parts <- Map(function(sp, j) {
    a <- .tm_at(x, per_state, sp$ref, "draws")
    b <- .tm_at(x, per_state, sp$cmp, "draws")
    as_matrix <- function(value) matrix(.tm_at(x, per_state, value, "point"), length(states),
                                        dimnames = list(states, states))
    pt <- list(a = as_matrix(sp$ref), b = as_matrix(sp$cmp))
    # a covariate with one value among an origin state's departures has no estimated effect
    a[states %in% .tr_constant_states(trans, sp$term), , ] <- NA_real_
    .tr_contrast_rows(sp, pt, b - a, .tr_ratio(b, a), level, states, pooled, min_probability, j, adjust)
  }, specs, seq_along(specs))
  out <- do.call(rbind, unname(parts))
  .tr_effects_table(out, specs, adjust, sort, states, iter, x$actor, level)
}

# The predicted network of a mixed fit as a matrix, origin x next state: g-computation over
# each origin state's departures, random effects at zero (a typical actor and unit), as in
# transition_effects().
.tm_marginal_matrix <- function(x, values = list()) {
  states <- levels(x$transitions$from)
  matrix(.tm_at(x, .tm_per_state(x), values, "point"), length(states), dimnames = list(states, states))
}

# transition_curve() of a mixed fit: the estimate and draws of the fixed effects, as arrays
# (origin x next state) x value and (origin x next state) x value x draw. The same draws
# serve every value, so the change along the covariate has an interval from them.
.tm_curve <- function(x, term, at, iter) {
  per_state <- .tm_per_state(x, iter)
  value <- function(v, which) .tm_at(x, per_state, stats::setNames(list(v), term), which)
  est <- vapply(at, function(v) as.vector(value(v, "point")), numeric(length(levels(x$transitions$from))^2))
  states <- levels(x$transitions$from)
  boot <- array(unlist(lapply(at, function(v) value(v, "draws"))), dim = c(length(states)^2, iter, length(at)))
  # without a mixed model the observed proportions stand in for every draw: not an interval
  unfitted <- vapply(per_state, function(st) isTRUE(st$f$unestimable), logical(1))
  boot[rep(unfitted, times = length(states)), , ] <- NA_real_
  list(est = matrix(est, nrow = length(states)^2), boot = aperm(boot, c(1L, 3L, 2L)))
}

# The fixed effects of one origin state as coef() reports them for a transition regression:
# one row per next state but the first, one column per covariate column.
.tm_coef_row <- function(f) {
  d <- data.frame(row.names = 1L)
  for (v in f$covariates) d[[v]] <- if (v %in% names(f$xlevels)) factor(f$xlevels[[v]][1L], levels = f$xlevels[[v]]) else 0
  terms <- colnames(.tm_covariate_matrix(d, f$covariates))
  to <- f$to_levels[-1L]
  data.frame(to = rep(to, times = length(terms)), baseline = f$to_levels[1L],
             term = rep(gsub("`", "", terms, fixed = TRUE), each = length(to)),
             estimate = unname(f$beta[paste0("X", colnames(.tm_design(f$to_levels[1L], d, f$covariates, f$to_levels)))]))
}

#' @rdname logLik.net_transition_regression
#' @export
coef.net_transition_mixed <- function(object, ...) {
  rows <- lapply(names(object$fits), function(s) {
    f <- object$fits[[s]]
    if (is.null(f$beta)) return(NULL)
    cbind(from = s, .tm_coef_row(f))
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) {
    out <- data.frame(from = character(0), to = character(0), baseline = character(0),
                      term = character(0), estimate = numeric(0))
  }
  rownames(out) <- NULL
  out
}

#' @rdname logLik.net_transition_regression
#' @export
nobs.net_transition_mixed <- function(object, ...) nrow(object$transitions)

#' @rdname logLik.net_transition_regression
#' @export
logLik.net_transition_mixed <- function(object, ...) {
  stop(errorCondition(paste(
    "A mixed fit has no multinomial log-likelihood: it is fitted through a Poisson model with an",
    "intercept per sequence, whose likelihood is on another scale. Compare it with other",
    "models with transition_cv()."), class = "nestimate_bad_input", call = NULL))
}

# The number of estimated parameters per origin state: fixed effects and standard deviations.
.tm_parameters <- function(x) {
  vapply(x$fits, function(f) if (is.null(f$beta)) 0L else
    length(f$beta) + sum(!is.na(f$sd)), integer(1))
}

# Probabilities of every next state for the rows of `newdata`, averaged over the random
# effects of a new actor and unit: each next state's two random intercepts sum to a normal
# with variance sd_actor^2 + sd_unit^2, integrated over the standard normal draws `z` (one
# row per draw, one column per next state of the fit). Returns rows x states.
.tm_predict_new <- function(f, newdata, states, z) {
  out <- matrix(NA_real_, nrow(newdata), length(states), dimnames = list(NULL, states))
  newdata <- .tm_as_levels(newdata, f$xlevels)
  ok <- stats::complete.cases(newdata[f$covariates])
  if (!any(ok)) return(out)
  spread <- sqrt(sum(f$sd^2, na.rm = TRUE))
  key <- do.call(paste, c(newdata[ok, f$covariates, drop = FALSE], sep = "\r"))
  first <- !duplicated(key)
  patterns <- newdata[ok, , drop = FALSE][first, f$covariates, drop = FALSE]
  k <- length(f$to_levels)
  eta <- matrix(vapply(f$to_levels, function(j) {
    design <- .tm_design(rep(j, nrow(patterns)), patterns, f$covariates, f$to_levels)
    drop(design %*% f$beta[paste0("X", colnames(design))])
  }, numeric(nrow(patterns))), nrow(patterns))
  noise <- spread * z[, seq_len(k), drop = FALSE]
  p <- t(vapply(seq_len(nrow(patterns)), function(r) {
    e <- sweep(noise, 2L, eta[r, ], `+`)
    e <- exp(e - apply(e, 1L, max))
    colMeans(e / rowSums(e))
  }, numeric(k)))
  out[ok, f$to_levels] <- matrix(p, nrow(patterns))[match(key, key[first]), , drop = FALSE]
  out[ok, setdiff(states, f$to_levels)] <- 0
  out
}

# Rows of `newdata` whose categorical covariates take values seen among `departures`. A
# covariate with one value among an origin state's departures is left out of that state's
# model, so its other values are unsupported there although the model never reads them.
.tm_supported <- function(newdata, departures, covariates) {
  categorical <- covariates[!vapply(covariates, function(v) is.numeric(departures[[v]]), logical(1))]
  Reduce(`&`, lapply(categorical, function(v) as.character(newdata[[v]]) %in% as.character(departures[[v]])),
         rep(TRUE, nrow(newdata)))
}

# The predicted probability of each transition's destination from a mixed refit that left
# its actor's fold out, for a new actor: random effects integrated over the standard normal
# draws `z` (draws x states), shared by the models transition_cv() compares. An origin
# state the refit has no model for predicts the training proportions; an origin state
# absent from a training set, or a categorical value its training departures never had,
# predicts nothing (zero). A coefficient the refit could not estimate (aliased in the
# training fold) is set to zero, with a warning.
.tm_cv_log_probability <- function(fit, fold, folds, z) {
  trans <- fit$transitions
  states <- levels(trans$from)
  to <- match(as.character(trans$to), states)
  parts <- lapply(seq_len(folds), function(k) {
    test <- which(fold == k)
    train <- trans[fold != k, , drop = FALSE]
    refit <- .tm_fit_states(train, fit$covariates, fit$actor, fit$unit, isTRUE(fit$standardize))
    from <- as.character(trans$from[test])
    values <- lapply(states[states %in% from], function(s) {
      rows <- test[from == s]
      f <- refit$fits[[s]]
      departures <- train[train$from == s, , drop = FALSE]
      aliased <- !is.null(f$beta) && anyNA(f$beta)
      if (aliased) f$beta[is.na(f$beta)] <- 0
      predicted <- if (isTRUE(f$empty)) {
        matrix(NA_real_, length(rows), length(states))
      } else if (is.null(f$beta)) {
        seen <- prop.table(table(factor(departures$to, levels = states)))
        matrix(as.vector(seen), length(rows), length(states), byrow = TRUE)
      } else .tm_predict_new(f, trans[rows, , drop = FALSE], states, z)
      predicted[!.tm_supported(trans[rows, , drop = FALSE], departures, fit$covariates), ] <- NA_real_
      probability <- predicted[cbind(seq_along(rows), to[rows])]
      data.frame(row = rows, probability = ifelse(is.na(probability), 0, probability),
                 aliased = if (aliased) s else NA_character_)
    })
    do.call(rbind, values)
  })
  all_rows <- do.call(rbind, parts)
  aliased <- unique(stats::na.omit(all_rows$aliased))
  if (length(aliased)) {
    warning(warningCondition(sprintf(
      "A training fold could not estimate every coefficient of %s (aliased covariates); those coefficients were set to zero.",
      paste(aliased, collapse = ", ")), class = "nestimate_rank_deficient"))
  }
  out <- numeric(nrow(trans))
  out[all_rows$row] <- all_rows$probability
  out
}

# With `within_between`, the between part of a covariate is the actor's mean over its
# departures from one origin state. For each split covariate: that mean per actor and
# origin state, looked up by "actor\rorigin".
.tm_split_means <- function(object) {
  vars <- object$within_between
  if (is.null(vars)) return(NULL)
  trans <- object$transitions
  key <- paste(trans[[object$actor]], trans$from, sep = "\r")
  first <- !duplicated(key)
  stats::setNames(lapply(vars, function(v) stats::setNames(trans[[paste0(v, "_between")]][first], key[first])), vars)
}

# Cumulative probabilities of every destination for every transition row, were the sequence
# in origin state `s`, with random intercepts drawn for this copy per actor (`actor_id`),
# unit (`unit_id`) and next state. A covariate split by `within_between` is split again for
# origin `s`: the between part is the actor's mean over its departures from `s` (`split`),
# missing when the actor never left `s`. Rows the model cannot predict (that, a categorical
# value never seen among the departures from `s`, a state never left) are missing.
.tm_cumulative <- function(f, trans, s, states, actor_id, unit_id, object, split = NULL) {
  out <- matrix(NA_real_, nrow(trans), length(states))
  if (isTRUE(f$empty)) return(out)
  d <- .tr_resplit(trans, s, object, split)
  departures <- trans[trans$from == s, , drop = FALSE]
  ok <- .tm_supported(d, departures, object$covariates) & stats::complete.cases(d[object$covariates])
  if (!is.null(f$single) || is.null(f$beta)) {
    # one next state, or no covariate varies among the departures: the observed proportions
    seen <- if (!is.null(f$single)) as.numeric(states == f$single) else
      as.vector(prop.table(table(factor(departures$to, levels = states))))
    out[ok, ] <- rep(cumsum(seen), each = sum(ok))
    return(out)
  }
  d <- .tm_as_levels(d, f$xlevels)
  ok <- ok & stats::complete.cases(d[f$covariates])
  if (!any(ok)) return(out)
  k <- length(f$to_levels)
  a <- matrix(stats::rnorm(max(actor_id) * k, sd = f$sd[["actor"]]), ncol = k)
  b <- if (is.na(f$sd[["unit"]])) matrix(0, max(unit_id), k) else
    matrix(stats::rnorm(max(unit_id) * k, sd = f$sd[["unit"]]), ncol = k)
  eta <- vapply(f$to_levels, function(j) {
    design <- .tm_design(rep(j, sum(ok)), d[ok, , drop = FALSE], f$covariates, f$to_levels)
    drop(design %*% f$beta[paste0("X", colnames(design))])
  }, numeric(sum(ok)))
  eta <- matrix(eta, sum(ok)) + a[actor_id[ok], , drop = FALSE] + b[unit_id[ok], , drop = FALSE]
  p <- exp(eta - apply(eta, 1L, max))
  p <- p / rowSums(p)
  full <- matrix(0, sum(ok), length(states))
  full[, match(f$to_levels, states)] <- p
  out[ok, ] <- t(apply(full, 1L, cumsum))
  out
}
