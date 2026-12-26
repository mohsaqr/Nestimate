#' Model a binary outcome from sequential patterns
#'
#' @description
#' `pattern_outcome()` selects the `n` sequential patterns most associated with
#' a two-valued outcome and fits one logistic regression of the outcome on
#' their presence or counts. Each row of the returned table holds one selected
#' pattern with its log odds ratio, odds ratio, and Wald interval. The function
#' accepts any sequence data that [extract_sequences()] reads, takes the
#' outcome from a stored column, a vector, or each sequence's last observed
#' state, and can adjust for covariates or add a random intercept per actor.
#'
#' Each estimate is the association of one pattern with the outcome, adjusted
#' for the other selected patterns and any covariates. Because selection uses
#' the same data as the fit, the reported p-values do not account for selection
#' and overstate the evidence; treat them as a ranking, or confirm the patterns
#' on new data. A pattern and a longer pattern containing it often co-occur,
#' and each coefficient is then adjusted for the other. [sequence_patterns()]
#' shows how often each pattern occurs overall and by group.
#'
#' @details
#' `pattern_outcome()` reproduces `codyna::analyze_outcome()` using the same
#' pattern discovery, filters, ranking, and model so the coefficients agree.
#' Sequences with a missing value in the outcome, any `adjust` covariate, or
#' `group` are dropped before discovery and modeling, and a warning is issued.
#'
#' 1. Candidate patterns are extracted as in [sequence_patterns()] and filtered
#'    by `min_freq`, `min_support`, `start`, `end`, and `contain`. Patterns
#'    absent from every sequence of at least one outcome value are dropped, and
#'    at least one must remain.
#' 2. Each remaining pattern receives a chi-square statistic comparing its
#'    containing-sequence counts across outcome values against an equal split
#'    across those values. This follows `codyna` and does not weight by outcome
#'    group size; its upper-tail p-value uses one degree of freedom.
#' 3. Candidates are first ordered by descending `occurrences` and original
#'    appearance to preserve `codyna` tie order, then sorted by `priority` and
#'    `desc`. The top `n` patterns are reordered by pattern name and entered
#'    into one binomial model of the outcome on `adjust`, optional observed
#'    sequence length, the `n` pattern terms, and, when `group` is given,
#'    `(1 | group)`.
#'
#' Without `group`, the model is fitted with
#' `stats::glm(..., family = stats::binomial())`. With `group`, it is fitted
#' with `lme4::glmer(..., family = stats::binomial())`. Patterns collinear with
#' other terms receive `NA` estimates and trigger a warning; model-fitting
#' warnings such as separation are passed through unchanged.
#'
#' @param x Sequence data in any form accepted by [extract_sequences()]:
#'   prepared data, a long event log, a wide data frame, a network or group of
#'   networks from [build_network()], or a `tna` model.
#' @param outcome The outcome with exactly two distinct values, given as a
#'   column name stored with the sequences or as a vector with one value per
#'   sequence. Use a vector when the input stores no covariates, such as a `tna`
#'   model. The default `"last_obs"` uses each sequence's last observed state as
#'   the outcome and removes the states that end some sequence from all
#'   sequences, as in `codyna`; it fits data whose final state codes the outcome,
#'   such as `"pass"` or `"fail"`.
#' @param type The pattern family to extract, passed to [sequence_patterns()];
#'   defaults to `"ngram"`, with `"gapped"` and `"repeated"` also supported.
#' @param len Pattern lengths, in states, for `"ngram"` and `"repeated"`
#'   patterns, passed to [sequence_patterns()]; defaults to `1:2`.
#' @param gap Gap sizes, in positions, for `"gapped"` patterns, passed to
#'   [sequence_patterns()]; defaults to `1`.
#' @param min_freq Minimum total occurrence count across sequences, passed to
#'   [sequence_patterns()]; defaults to `5`.
#' @param min_support Minimum share of sequences containing a pattern, passed
#'   to [sequence_patterns()]; defaults to `0.01`.
#' @param start States of which a pattern must begin with one, passed to
#'   [sequence_patterns()]; defaults to `NULL`.
#' @param end States of which a pattern must end with one, passed to
#'   [sequence_patterns()]; defaults to `NULL`.
#' @param contain States of which a pattern must include at least one, passed
#'   to [sequence_patterns()]; defaults to `NULL`.
#' @param n Number of patterns entered into the model, as a single positive
#'   whole number; defaults to `10`. Changing `n` changes how many pattern terms
#'   appear in the regression.
#' @param priority Columns used to rank candidate patterns for selection,
#'   applied in order; defaults to `"chisq"`. Accepted values are `"chisq"`,
#'   `"p_value"`, `"support"`, `"n_sequences"`, `"occurrences"`, `"proportion"`,
#'   `"lift"`, and `"length"`. `"chisq"` and `"p_value"` refer to the selection
#'   statistic of step 2 and its one-degree-of-freedom p-value, not the Wald
#'   `p_value` column of the returned table; the other names match
#'   [sequence_patterns()].
#' @param desc Logical vector indicating whether each `priority` column ranks
#'   in descending order, recycled to the length of `priority`; defaults to
#'   `TRUE`. Set `desc = FALSE` with `priority = "p_value"` to select the
#'   smallest p-values.
#' @param occurrences Logical flag controlling whether each pattern enters the
#'   model as its occurrence count instead of a `0`/`1` presence indicator;
#'   defaults to `FALSE`.
#' @param adjust Character vector of covariate column names, stored with the
#'   sequences, added to the model; defaults to `NULL`. Supplying names adjusts
#'   every selected pattern for those covariates.
#' @param adjust_length Logical flag controlling whether the number of observed
#'   states per sequence is added as a covariate; defaults to `FALSE`, matching
#'   `codyna`.
#' @param group Single column name, stored with the sequences, identifying the
#'   actor or cluster for a random intercept in the model; defaults to `NULL`.
#'   Supplying `group` requires the `lme4` package.
#' @param reference Reference value of `outcome`, so odds ratios compare the
#'   other value against it; defaults to `NULL`, which uses the first value in
#'   sorted order.
#' @param ci_level Confidence level for the Wald intervals, as a single number
#'   strictly between `0` and `1`; defaults to `0.95`.
#' @param cols State columns of a wide data frame, as in [extract_sequences()];
#'   defaults to `NULL`.
#' @param actor Actor column name of a long event log; defaults to `NULL`.
#' @param action Action column name of a long event log; setting it marks `x`
#'   as a long event log, and it defaults to `NULL`.
#' @param time Timestamp column name of a long event log; defaults to `NULL`.
#' @param ... Further arguments passed to [prepare()] when `x` is a long event
#'   log, such as `time_threshold` or `order`.
#' @return
#' A data frame with one row per selected pattern, ordered by pattern name,
#' containing these columns:
#'
#' * `pattern`: Pattern label.
#' * `length`: Pattern length.
#' * `occurrences`: Total occurrence count across sequences.
#' * `n_sequences`: Number of sequences containing the pattern.
#' * `support`: Overall share of sequences containing the pattern.
#' * `lift`: Lift statistic from [sequence_patterns()].
#' * `support_<value>`: Share of sequences with each outcome value that contain
#'   the pattern.
#' * `chisq`: Selection chi-square statistic from step 2.
#' * `estimate`: Log odds ratio from the fitted model, adjusted for the other
#'   terms.
#' * `std_error`: Standard error of `estimate` from the model summary.
#' * `ci_lower`: Lower Wald confidence bound for `estimate` at `ci_level`.
#' * `ci_upper`: Upper Wald confidence bound for `estimate` at `ci_level`.
#' * `p_value`: Two-sided Wald z p-value computed from `estimate / std_error`.
#' * `odds_ratio`: Exponentiation of `estimate` (`exp(estimate)`).
#' * `or_lower`: Exponentiation of `ci_lower` (`exp(ci_lower)`).
#' * `or_upper`: Exponentiation of `ci_upper` (`exp(ci_upper)`).
#' @references
#' Saqr, M., Tikka, S., & L\enc{ó}{o}pez-Pernas, S. (2026). codyna: Complex
#' Dynamic Systems. R package version 1.0.0.
#' @seealso
#' `sequence_patterns`
#' @examples
#' pattern_outcome(group_regulation_long, outcome = "Achiever",
#'                 actor = "Actor", action = "Action", time = "Time")
#'
#' @export
pattern_outcome <- function(x, outcome = "last_obs",
                            type = c("ngram", "gapped", "repeated"),
                            len = 1:2, gap = 1, min_freq = 5,
                            min_support = 0.01, start = NULL, end = NULL,
                            contain = NULL, n = 10, priority = "chisq",
                            desc = TRUE, occurrences = FALSE, adjust = NULL,
                            adjust_length = FALSE, group = NULL,
                            reference = NULL, ci_level = 0.95, cols = NULL,
                            actor = NULL, action = NULL, time = NULL, ...) {
  type <- match.arg(type)
  priority <- match.arg(priority, c("chisq", "p_value", "support",
                                    "n_sequences", "occurrences",
                                    "proportion", "lift", "length"),
                        several.ok = TRUE)
  .assert(
    "`outcome` must be a column name or a vector of outcome values" =
      is.atomic(outcome) && length(outcome) >= 1L,
    "`n` must be a single positive whole number" = is.numeric(n) &&
      length(n) == 1L && n >= 1 && n == round(n),
    "`desc` must be logical" = is.logical(desc) && !anyNA(desc),
    "`occurrences` must be TRUE or FALSE" =
      isTRUE(occurrences) || isFALSE(occurrences),
    "`adjust` must be NULL or character" = is.null(adjust) ||
      is.character(adjust),
    "`adjust_length` must be TRUE or FALSE" =
      isTRUE(adjust_length) || isFALSE(adjust_length),
    "`group` must be NULL or a single column name" = is.null(group) ||
      (is.character(group) && length(group) == 1L),
    "`ci_level` must be a single number in (0, 1)" = is.numeric(ci_level) &&
      length(ci_level) == 1L && ci_level > 0 && ci_level < 1
  )
  .sp_check_args(len, gap, min_freq, min_support, start, end, contain)
  if (!is.null(group) && !requireNamespace("lme4", quietly = TRUE)) {
    stop(errorCondition("`group` needs the lme4 package; install it.",
                        class = "nestimate_no_lme4", call = NULL))
  }

  last_obs <- identical(outcome, "last_obs")
  outcome_is_column <- !last_obs && is.character(outcome) &&
    length(outcome) == 1L
  seqs <- .as_sequences(x, cols = cols, actor = actor, action = action,
                        time = time,
                        exclude = c(if (outcome_is_column) outcome, adjust,
                                    group), ...)
  units <- seqs$units
  if (last_obs) {
    split <- .sp_last_obs(seqs$states)
    seqs$states <- split$states
    outcome_values <- split$labels
  } else if (!outcome_is_column) {
    if (length(outcome) != nrow(seqs$states)) {
      stop(errorCondition(
        sprintf("`outcome` has %d values; the data has %d sequences.",
                length(outcome), nrow(seqs$states)),
        class = "nestimate_bad_input", call = NULL))
    }
    outcome_values <- outcome
  }
  needed <- c(if (outcome_is_column) outcome, adjust, group)
  .po_check_columns(x, setdiff(needed, names(units)), names(units))
  if (outcome_is_column) outcome_values <- units[[outcome]]
  # Keep a generated outcome separate from the user's covariates: even a
  # column named .outcome can be an adjustment or random-intercept group.
  complete <- stats::complete.cases(outcome_values)
  if (length(needed) > 0L) {
    complete <- complete & stats::complete.cases(units[needed])
  }
  if (!all(complete)) {
    warning(warningCondition(
      sprintf(paste("%d of %d sequences have a missing outcome, covariate",
                    "or group and are dropped."),
              sum(!complete), length(complete)),
      class = "nestimate_missing_outcome"))
  }
  states <- seqs$states[complete, , drop = FALSE]
  units <- units[complete, , drop = FALSE]
  y <- .po_outcome(outcome_values[complete], reference)

  # ---- Discover, filter, rank and select (codyna's order of operations) ----
  found <- .sp_find(states, type = type, len = len, gap = gap)
  tab <- .sp_filter(found$table, min_freq = min_freq,
                    min_support = min_support, start = start, end = end,
                    contain = contain, sort = FALSE)
  occ <- found$occurrences
  # Sequences containing each pattern, per outcome value (patterns x values)
  by_level <- .sp_group_counts(found, tab$pattern, y$label, y$levels)
  in_all <- rowSums(by_level > 0) == ncol(by_level)
  tab <- tab[in_all, , drop = FALSE]
  by_level <- by_level[in_all, , drop = FALSE]
  if (nrow(tab) == 0L) {
    stop(errorCondition(
      "no pattern passes the filters under both outcome values.",
      class = "nestimate_no_patterns", call = NULL))
  }
  expected <- tab$n_sequences / ncol(by_level)
  tab$chisq <- rowSums((by_level - expected)^2 / expected)
  tab$p_value <- stats::pchisq(tab$chisq, ncol(by_level) - 1L,
                               lower.tail = FALSE)

  # Ties keep codyna's order: occurrences (desc), then first appearance
  base_order <- order(-tab$occurrences, method = "radix")
  tab <- tab[base_order, , drop = FALSE]
  by_level <- by_level[base_order, , drop = FALSE]
  desc <- rep_len(desc, length(priority))
  keys <- Map(\(col, d) if (d) -xtfrm(tab[[col]]) else xtfrm(tab[[col]]),
              priority, desc)
  ranked <- do.call(order, c(unname(keys), list(method = "radix")))
  chosen <- utils::head(ranked, n)
  chosen <- chosen[order(tab$pattern[chosen], method = "radix")]
  tab <- tab[chosen, , drop = FALSE]
  by_level <- by_level[chosen, , drop = FALSE]

  # ---- One model with every selected pattern ----
  sel_ids <- match(tab$pattern, found$table$pattern)
  # Internal names for every model column: a data column can then neither
  # collide with a pattern term nor break the formula (spaces, symbols)
  terms <- sprintf(".p%d", seq_along(sel_ids))
  adjust_terms <- sprintf(".a%d", seq_along(adjust))
  model_data <- units[c(adjust, group)]
  names(model_data) <- c(adjust_terms, if (!is.null(group)) ".g")
  model_data$.y <- y$value
  if (adjust_length) model_data$.length <- rowSums(!is.na(states))
  model_data[terms] <- lapply(sel_ids, \(pid) {
    rows <- occ$id == pid
    value <- integer(nrow(states))
    value[occ$seq[rows]] <- if (occurrences) occ$times[rows] else 1L
    value
  })
  rhs <- c(adjust_terms, if (adjust_length) ".length", terms,
           if (!is.null(group)) "(1 | .g)")
  form <- stats::reformulate(rhs, response = ".y")
  fit <- if (is.null(group)) {
    stats::glm(form, data = model_data, family = stats::binomial())
  } else {
    lme4::glmer(form, data = model_data, family = stats::binomial())
  }
  # An aliased pattern (e.g. present in every sequence) has no estimate:
  # glm returns NA, glmer drops the column; both become NA here
  all_coef <- if (is.null(group)) stats::coef(fit) else lme4::fixef(fit)
  coef_tab <- stats::coef(summary(fit))
  estimate <- unname(all_coef[terms])
  std_error <- unname(coef_tab[match(terms, rownames(coef_tab)), "Std. Error"])
  if (anyNA(estimate)) {
    warning(warningCondition(
      sprintf(paste("pattern(s) collinear with the other terms have no",
                    "estimate: %s."),
              paste(tab$pattern[is.na(estimate)], collapse = ", ")),
      class = "nestimate_aliased_pattern"))
  }

  z <- stats::qnorm(1 - (1 - ci_level) / 2)
  support_by <- as.data.frame(
    by_level / matrix(table(factor(y$label, levels = y$levels)),
                      nrow(by_level), ncol(by_level), byrow = TRUE),
    check.names = FALSE)
  names(support_by) <- paste0("support_", y$levels)

  out <- data.frame(
    tab[c("pattern", "length", "occurrences", "n_sequences", "support",
          "lift")],
    support_by,
    chisq = tab$chisq,
    estimate = estimate,
    std_error = std_error,
    ci_lower = estimate - z * std_error,
    ci_upper = estimate + z * std_error,
    p_value = 2 * stats::pnorm(abs(estimate / std_error), lower.tail = FALSE),
    check.names = FALSE
  )
  out$odds_ratio <- exp(out$estimate)
  out$or_lower <- exp(out$ci_lower)
  out$or_upper <- exp(out$ci_upper)
  rownames(out) <- NULL
  out
}


#' Refuse missing covariate columns, saying why they are missing
#' @noRd
.po_check_columns <- function(x, absent, available) {
  if (length(absent) == 0L) return(invisible(TRUE))
  as_states <- inherits(x, "netobject") && is.data.frame(x$data) &&
    any(absent %in% names(x$data))
  hint <- if (as_states) {
    sprintf(paste("%s was read as a state column when the network was",
                  "built; rebuild it with `metadata_cols = %s`."),
            paste(intersect(absent, names(x$data)), collapse = ", "),
            deparse(intersect(absent, names(x$data))))
  } else if (length(available) == 0L) {
    paste("This input stores no covariates; pass `outcome` as a vector",
          "with one value per sequence.")
  } else {
    sprintf("Available: %s.", paste(available, collapse = ", "))
  }
  stop(errorCondition(
    sprintf("column(s) not found with the sequences: %s. %s",
            paste(absent, collapse = ", "), hint),
    class = "nestimate_bad_input", call = NULL))
}


#' Encode a two-valued outcome (1 = the non-reference value)
#' @noRd
.po_outcome <- function(v, reference = NULL) {
  values <- sort(unique(as.character(v)))
  if (length(values) != 2L) {
    stop(errorCondition(
      sprintf("`outcome` must have exactly two distinct values; it has %d.",
              length(values)),
      class = "nestimate_bad_input", call = NULL))
  }
  reference <- reference %||% values[1L]
  if (!reference %in% values) {
    stop(errorCondition(
      sprintf("`reference` must be one of: %s.",
              paste(values, collapse = ", ")),
      class = "nestimate_bad_input", call = NULL))
  }
  label <- as.character(v)
  list(value = as.integer(label != reference), label = label,
       levels = c(reference, setdiff(values, reference)))
}
