# Mixed transition regression: the multinomial logit of each origin state with random
# intercepts for the nesting of transitions in sequences in actors.

# The engine of transition_regression(mixed = TRUE). For each origin state the counts of
# sequence s moving to next state j are given a Poisson model with the linear predictor of
# a baseline-category logit: log E[n_sj] = gamma_s + alpha_j + beta_j' z_s + a_uj + b_vj,
# with a fixed intercept per sequence, a random intercept a_uj ~ N(0, sd_actor^2) per actor
# and next state and b_vj ~ N(0, sd_unit^2) per unit and next state: exchangeable across
# next states, one variance per level. Without random effects this is exactly the
# multinomial logit given each sequence's departures (Baker 1994). With them it is a Poisson
# surrogate of the multinomial mixed logit (Chen & Kuo 2001), not the same likelihood: the
# random effects are integrated out with the sequence intercepts held fixed, so a
# sequence's total also informs them. Maximum a posteriori with weak priors (.tm_priors).
.tm_fit <- function(x, covariates, actor, unit = NULL, drop_missing = FALSE,
                    covariate_data = NULL, by = NULL, session_progress = NULL,
                    within_between = NULL) {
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
  if (!nrow(trans) || anyNA(trans$from) || anyNA(trans$to) || anyNA(trans[[actor]]) || anyNA(trans[[unit]])) {
    bad("The transitions must have at least one row and no missing states, actors or units.")
  }
  within <- function(v) any(tapply(as.character(trans[[v]]), trans$sequence, function(z) length(unique(z))) > 1L)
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
  wb <- .tr_within_between(trans, covariates, within_between, actor)
  trans <- wb$transitions; covariates <- wb$covariates
  states <- unique(c(if (is.factor(trans$from)) levels(trans$from) else as.character(trans$from),
                     if (is.factor(trans$to)) levels(trans$to) else as.character(trans$to)))
  trans$from <- factor(trans$from, levels = states)
  trans$to <- factor(trans$to, levels = states)
  # the unit is nested in the actor: the same unit id under two actors is two units
  nested <- paste(trans[[actor]], trans[[unit]], sep = "/")
  # with one unit per actor the two levels are the same grouping: only the actor's is fitted
  two_levels <- length(unique(nested)) > length(unique(trans[[actor]]))
  fits <- lapply(states, function(s) {
    rows <- trans$from == s
    .tm_fit_row(trans[rows, , drop = FALSE], nested[rows], covariates, actor, two_levels)
  })
  names(fits) <- states
  conv <- vapply(fits, function(f) is.null(f$beta) || isTRUE(f$converged), logical(1))
  if (!all(conv)) {
    warning(warningCondition(sprintf("The fit did not converge for: %s.", paste(states[!conv], collapse = ", ")),
                             class = "nestimate_no_converge"))
  }
  structure(list(fits = fits, transitions = trans, covariates = covariates, actor = actor, unit = unit,
                 converged = conv), class = "net_transition_mixed")
}

# Is `package` installed, at `version` or later? A function of its own so that tests can
# stand in for a missing package.
.tr_has_package <- function(package, version = "0") {
  requireNamespace(package, quietly = TRUE) && utils::packageVersion(package) >= version
}

# Columns of the fixed part for next state `to`: next-state intercepts and next-state by
# covariate slopes, the reference next state dropped.
.tm_design <- function(to, newdata, covariates, to_levels) {
  df <- newdata[covariates]
  # the next state under a name no covariate can start with: its columns are picked by name
  df$.next <- factor(to, levels = to_levels)
  terms <- paste(sprintf("`%s`", covariates), collapse = " + ")
  mm <- stats::model.matrix(stats::as.formula(paste("~ .next * (", terms, ")")), df)
  mm[, grepl("^\\.next", colnames(mm)), drop = FALSE]
}

# Categorical covariates as factors over the levels seen among one origin state's
# departures, so that fitting and prediction build the same columns. A value outside those
# levels becomes missing.
.tm_as_levels <- function(d, xlevels) {
  d[names(xlevels)] <- lapply(names(xlevels), function(v) factor(as.character(d[[v]]), levels = xlevels[[v]]))
  d
}

.tm_priors <- data.frame(prior = c("normal(0, 5)", "gamma(1, 2)"), class = c("fixef", "ranef_sd"))

.tm_fit_row <- function(d, nested, covariates, actor, two_levels = TRUE) {
  if (nrow(d) == 0L) return(list(empty = TRUE))
  to_levels <- levels(droplevels(d$to))
  if (length(to_levels) < 2L) return(list(single = to_levels))
  # a covariate with one value among this state's departures has no effect to estimate
  used <- covariates[vapply(covariates, function(v) length(unique(d[[v]])) > 1L, logical(1))]
  if (!length(used)) return(list(unestimable = TRUE, to_levels = to_levels))
  categorical <- used[!vapply(used, function(v) is.numeric(d[[v]]), logical(1))]
  xlevels <- lapply(stats::setNames(categorical, categorical), function(v) sort(unique(as.character(d[[v]]))))
  d <- .tm_as_levels(d, xlevels)
  d$.unit <- nested
  # counts per sequence and next state, zeros included
  units <- unique(d[c("sequence", ".unit", actor, used)])
  grid <- merge(units, data.frame(to = to_levels), by = NULL)
  n <- table(factor(d$sequence, levels = units$sequence), factor(d$to, levels = to_levels))
  grid$n <- as.vector(n[cbind(match(grid$sequence, rownames(n)), match(grid$to, colnames(n)))])
  grid$X <- .tm_design(grid$to, grid, used, to_levels)
  grid$sequence <- factor(grid$sequence)
  grid$actor_to <- paste(grid[[actor]], grid$to)
  grid$unit_to <- paste(grid$.unit, grid$to)
  n_warn <- 0L
  model <- if (two_levels) n ~ 0 + sequence + X + (1 | actor_to) + (1 | unit_to) else
    n ~ 0 + sequence + X + (1 | actor_to)
  fit <- withCallingHandlers(
    glmmTMB::glmmTMB(model, family = stats::poisson, data = grid, priors = .tm_priors),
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
  list(beta = beta, vcov = covariance, to_levels = to_levels, covariates = used, xlevels = xlevels,
       units = length(unique(units$.unit)), warnings = n_warn,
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
    total <- sum(f$sd^2, na.rm = TRUE) + pi^2 / 3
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
  cat(sprintf("  random intercepts per %s and per %s within it, for every next state\n", x$actor, x$unit))
  cat("  summary() gives the fit of every origin state; transition_effects() reads the model.\n")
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
  set_to <- function(d, value) {
    v <- names(value)
    d[[v]] <- if (is.numeric(trans[[v]])) rep(value[[v]], nrow(d)) else
      factor(rep(as.character(value[[v]]), nrow(d)),
             levels = if (is.factor(trans[[v]])) levels(trans[[v]]) else sort(unique(as.character(trans[[v]]))))
    d
  }
  # per origin state: its departures, the estimate and the draws of the fixed effects
  per_state <- lapply(states, function(s) {
    f <- x$fits[[s]]
    list(f = f, d = trans[trans$from == s, , drop = FALSE],
         point = if (is.null(f$beta)) matrix(numeric(0), 1L, 0L) else matrix(f$beta, 1L, dimnames = list(NULL, names(f$beta))),
         draws = .tm_draws(f, iter))
  })
  # next state x draw x origin state. A level of a categorical covariate that never occurs
  # among an origin state's departures has no estimate there: its probabilities are missing.
  at <- function(value, which) {
    n <- if (which == "point") 1L else iter
    v <- names(value)
    slices <- lapply(per_state, function(st) {
      absent <- !is.numeric(trans[[v]]) && !as.character(value[[v]]) %in% as.character(st$d[[v]])
      if (!nrow(st$d) || absent) return(matrix(NA_real_, length(states), n))
      .tm_probabilities(st$f, st[[which]], set_to(st$d, value), states)
    })
    array(unlist(slices), dim = c(length(states), n, length(states)))
  }
  pooled <- prop.table(table(trans$from, trans$to), 1)
  parts <- Map(function(sp, j) {
    # arrays next state x draw x origin state, turned to origin x next state x draw
    a <- aperm(at(sp$ref, "draws"), c(3L, 1L, 2L))
    b <- aperm(at(sp$cmp, "draws"), c(3L, 1L, 2L))
    as_matrix <- function(value) matrix(aperm(at(value, "point"), c(3L, 1L, 2L)), length(states),
                                        dimnames = list(states, states))
    pt <- list(a = as_matrix(sp$ref), b = as_matrix(sp$cmp))
    .tr_contrast_rows(sp, pt, b - a, .tr_ratio(b, a), level, states, pooled, min_probability, j, adjust)
  }, specs, seq_along(specs))
  out <- do.call(rbind, unname(parts))
  .tr_effects_table(out, specs, adjust, sort, states, iter, x$actor, level)
}
