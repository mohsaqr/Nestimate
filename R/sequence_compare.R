# ---- Sequence Pattern Comparison ----

utils::globalVariables(c(
  "freq", "p_label", "pattern", "resid", "resid_label",
  "side", "x_center", "xmax", "xmin", "yidx", "ymax", "ymin"
))

#' Compare subsequence patterns between groups
#'
#' @description
#' `sequence_compare()` compares how often short subsequences occur in two or
#' more groups of sequences. For each pattern length in `sub`, the function
#' counts every k-gram in each group. A k-gram is a run of `k` consecutive
#' states, such as `"A->B->C"`. It keeps the patterns that reach `min_freq` in
#' every group and returns a comparison object with a pattern table.
#'
#' The pattern table has one row per kept pattern, with its count, share, and
#' standardised residual in each group. When requested, it also adds a
#' permutation or chi-square test of whether the pattern's frequency differs
#' between groups. The function accepts a grouped network, a single network, or
#' wide sequences with a grouping label.
#'
#' A standardised residual shows how far a group's count departs from the count
#' expected under independence, in roughly standard-normal units (Haberman,
#' 1973). A positive value means the pattern occurs more often in that group
#' than independence predicts. Adjusted p-values span all tested patterns. The
#' permutation test treats the sequence as the unit, whereas the chi-square
#' test treats every occurrence as independent, which overstates evidence when
#' occurrences within a sequence depend on each other. Patterns of different
#' lengths overlap because each 3-gram contains two 2-grams, so their tests are
#' not independent. For whether a pattern appears in more sequences of one
#' group, use [sequence_patterns()] with `group`.
#'
#' @details
#' ## Residuals and filtering
#'
#' Standardised residuals come from the 2 by G table of each pattern's count
#' against all other k-grams of the same length in each group, using
#' `(o - e) / sqrt(e * (1 - r/N) * (1 - c/N))`. Group totals use unfiltered
#' counts so the remainder includes rare patterns, and residuals are computed
#' even when `test = "none"`. A k-gram crossing a missing position is not
#' counted.
#'
#' ## Tests
#'
#' * `"permutation"`: Shuffles group labels across sequences `iter` times and
#'   computes, for each pattern, the Euclidean norm of its row of
#'   observed-minus-expected differences in the full patterns-by-groups table
#'   for that length (before `min_freq` filtering, so the filter does not
#'   change the null distribution). This respects the sequence as the unit of
#'   analysis, though power is low with few sequences. The p-value is
#'   `(b + 1) / (iter + 1)`, where `b` counts permutations at least as extreme
#'   as the observed statistic. Effect size is
#'   `(stat_obs - perm_mean) / perm_sd`, with `perm_sd` set to `1` when
#'   constant and `NA` when `iter = 1`. Call `base::set.seed()` first for
#'   reproducible p-values.
#' * `"chisq"`: Runs `stats::chisq.test()` on each pattern's 2 by G table (with
#'   Yates' continuity correction for two groups). It treats occurrences as
#'   independent, which is fast and powerful with small sample sizes but
#'   optimistic under autocorrelation.
#' * `"none"`: Skips testing and returns counts, proportions, and residuals
#'   only.
#'
#' P-values are adjusted once across all patterns and lengths with
#' `stats::p.adjust()`.
#'
#' ## Nested data and actor
#'
#' When multiple sequences share an actor (such as sessions of one student),
#' shuffling single sequences understates chance variation and inflates false
#' positives in between-actor groups. With `actor`, actors whose sequences stay
#' in one group move as whole blocks; within-actor sequences shuffle labels
#' inside each actor; mixed designs combine both. The shuffle is that of
#' [permutation()] (Good, 2005; Anderson & ter Braak, 2003). Use `actor`
#' whenever the groups are made of different actors; for groups within actors
#' it costs little. Observed counts, proportions, and residuals do not change;
#' only p-values and effect sizes change. Sequences with a missing group are
#' not shuffled. With few actors, a warning notes when no p-value can fall
#' below 0.05.
#'
#' With multiple `actor` columns outermost first, units are combinations up to
#' each level. Labels shuffle within parent units: pure units move whole, and
#' units spanning multiple groups open to the next level down, ending with
#' single sequences.
#'
#' ## Plot styles
#'
#' `plot()` draws residuals for the top `top_n` patterns, prints the plot, and
#' returns the `ggplot` invisibly (or `NULL` with a message if no patterns
#' exist).
#'
#' * `"pyramid"`: Back-to-back proportion bars for two groups, shaded by
#'   standardised residual (saturating at plus or minus 3), with adjusted
#'   p-values between bars when tested.
#' * `"heatmap"`: Tiles for patterns by groups, coloured and labelled by
#'   standardised residual (saturating at plus or minus 3), for any group
#'   count.
#'
#' The residuals are filled whatever `test` was chosen, so both styles work
#' after `test = "none"`.
#'
#' @param x Input sequences for `sequence_compare()`, or a comparison result
#'   for `print()` and `plot()`. Accepted sequence inputs are a grouped network
#'   from [build_network()] with `group` or clustering, a single network or `tna`
#'   model built from sequences, a wide data frame with numbered position columns
#'   or a character matrix with one row per sequence, or a `group_tna`, converted
#'   as in [as_netobject()]. Every input except a grouped network requires
#'   `group`. One-hot tables, association networks, and data frames with extra
#'   columns are rejected. With `actor`, a `tna` model must retain its metadata,
#'   as produced by `tna::prepare_data()`.
#' @param group Group label for each sequence, given as a column name of `x`
#'   (excluded from position columns) or a vector with one label per sequence. It
#'   is ignored for a grouped network and required otherwise. At least two groups
#'   are required, and sequences with missing group labels are omitted from
#'   counts with a warning. The default is `NULL`.
#' @param sub Pattern lengths to count, as one or more positive whole numbers.
#'   Lengths longer than the sequences are removed before counting, and at least
#'   one valid length must remain. The default is `3:5`.
#' @param min_freq Minimum count a pattern must reach in every group to stay in
#'   the table, as a positive whole number. At least one pattern must meet this
#'   threshold across all groups. The default is `5L`.
#' @param test Inference method: `"permutation"` (default), `"chisq"`, or
#'   `"none"`. See Details.
#' @param iter Number of permutations when `test = "permutation"`, as a
#'   positive whole number; ignored otherwise. Setting `iter = 1` leaves the
#'   effect size as `NA` and triggers a warning. The default is `1000L`.
#' @param adjust P-value adjustment method passed to `stats::p.adjust()`, such
#'   as `"holm"`, `"hochberg"`, `"hommel"`, `"bonferroni"`, `"BH"`, `"BY"`,
#'   `"fdr"`, or `"none"`. The default is `"fdr"` (Benjamini-Hochberg).
#' @param actor Column name identifying the actor for each sequence, or several
#'   column names outermost first (`c("Group", "Student")`) for nested levels.
#'   With multiple levels, labels are shuffled at the level where they are
#'   assigned, within the units above it, and `n_actors` counts the innermost
#'   level. For network or model inputs, columns are read from the network's
#'   metadata; for data frames or matrices, they are columns of `x` and excluded
#'   from positions. It applies only when `test = "permutation"` and is ignored
#'   with a warning otherwise. Names must be non-empty, unique, nested outermost
#'   first, present, complete, and aligned one-to-one with sequences. The default
#'   is `NULL`, which shuffles each sequence on its own.
#' @param n Number of patterns shown by `print()`, taken from the start of the
#'   pattern table. The default is `10L`.
#' @param digits Decimal places used by `print()` for proportions, residuals,
#'   and effect sizes. The default is `2L`; p-values print with 3 significant
#'   digits.
#' @param ... Unused extra arguments.
#' @param object A comparison result passed to `summary()`.
#' @param format Output layout for `summary()`: `"wide"` (default) gives the
#'   pattern table, one row per pattern, and `"long"` gives one row per pattern
#'   and group, with columns `pattern`, `length`, `group`, `count`, `proportion`,
#'   `residual`, `effect_size` (or `statistic`) and `p_value`.
#' @param top_n Number of patterns drawn by `plot()`, after ranking by `sort`.
#'   The default is `10L`.
#' @param style Plot layout for `plot()`: `"auto"` (default) chooses the
#'   pyramid for two groups and the heatmap otherwise; `"pyramid"` and
#'   `"heatmap"` force that style. The pyramid requires exactly two groups.
#' @param sort Ranking rule for `plot()`: `"statistic"` (default) orders by
#'   absolute effect size for permutation tests, chi-square statistic for
#'   chi-square tests, or largest absolute residual without a test; `"frequency"`
#'   orders by total count across groups.
#' @param alpha Significance cutoff for pyramid p-value labels; patterns with
#'   `p_value < alpha` are starred and bold dark, others plain grey. The default
#'   is `0.05`; heatmaps and untested results ignore it.
#' @param show_residuals Whether `plot()` prints each pyramid bar's
#'   standardised residual inside the bar, where the bar is wide enough to hold
#'   it. The default is `FALSE`; heatmaps always display residuals.
#' @return
#' A comparison object (`print()` displays counts, settings, and the first `n`
#' patterns in long form and returns the object invisibly; `summary()` returns
#' the pattern table in the layout set by `format`; `plot()` draws the top
#' patterns). Its components are:
#'
#' * `patterns`: Data frame with one row per kept k-gram, containing `pattern`,
#'   `length`, and per-group `freq_<group>`, `prop_<group>` (share of all
#'   k-grams of that length in the group), and `resid_<group>`. Tested results
#'   add `p_value` (adjusted, with unadjusted values discarded) plus
#'   `effect_size` for permutation tests or `statistic` for chi-square tests.
#'   Rows sort by ascending `p_value` (ties by larger `abs(effect_size)` or
#'   `statistic`) when tested, or descending largest `abs(resid_<group>)`
#'   otherwise.
#' * `groups`: Sorted group names.
#' * `n_patterns`: Number of rows in `patterns`.
#' * `params`: List of settings used: `sub` (after dropping lengths longer than
#'   the sequences), `min_freq`, `test`, `iter`, and `adjust`. With permutation
#'   tests and `actor`, it also includes `actor`, `n_actors` (innermost level
#'   for nested inputs), `design` (`"between"` when every actor lies in one
#'   group, `"within"` when every actor lies in several, `"mixed"` otherwise,
#'   or `"<level>: <design> (<n> actors)"` for every level), and `actor_levels`
#'   for multi-level inputs. That is a data frame with one row per level:
#'   `level`, `n_actors`, `n_pure` and `n_crossed` (the units the shuffle met
#'   at that level, inside crossed units above, in one group or in several) and
#'   `design` (`"not opened"` when no unit above was crossed).
#' @references
#' Anderson, M. J., & ter Braak, C. J. F. (2003). Permutation tests for
#' multi-factorial analysis of variance. _Journal of Statistical Computation
#' and Simulation_, 73(2), 85-113. (the `actor` shuffle)
#'
#' Good, P. (2005). _Permutation, Parametric, and Bootstrap Tests of
#' Hypotheses_ (3rd ed.). Springer. (the `actor` shuffle)
#'
#' Haberman, S. J. (1973). The analysis of residuals in cross-classified
#' tables. _Biometrics_, 29(1), 205-220. (standardised residuals)
#'
#' Benjamini, Y. & Hochberg, Y. (1995). Controlling the false discovery rate.
#' _Journal of the Royal Statistical Society B_, 57(1), 289-300. (the default
#' `adjust = "fdr"`)
#' @examples
#' set.seed(1)
#' seqs <- data.frame(
#'   V1 = sample(LETTERS[1:4], 60, TRUE),
#'   V2 = sample(LETTERS[1:4], 60, TRUE),
#'   V3 = sample(LETTERS[1:4], 60, TRUE),
#'   V4 = sample(LETTERS[1:4], 60, TRUE)
#' )
#' grp <- rep(c("X", "Y"), 30)
#' net <- build_network(seqs, method = "relative")
#' res <- sequence_compare(net, group = grp, sub = 2:3, test = "chisq")
#' \donttest{
#' # Students are nested in teams, and Achiever is a team-level label:
#' # shuffle whole teams, not single students
#' net <- build_network(group_regulation_long, method = "relative",
#'                      actor = "Actor", action = "Action", time = "Time",
#'                      group = "Achiever")
#' set.seed(1)
#' sequence_compare(net, sub = 2, iter = 20, actor = "Group")
#' }
#'
#' @importFrom data.table data.table rbindlist setDT setorderv
#' @importFrom stats p.adjust sd chisq.test
#' @export
sequence_compare <- function(x, group = NULL, sub = 3:5,
                             min_freq = 5L,
                             test = c("permutation", "chisq", "none"),
                             iter = 1000L, adjust = "fdr", actor = NULL) {

  test <- match.arg(test)
  .check_permutation_block(actor, paired = FALSE)
  use_actor <- !is.null(actor) && identical(test, "permutation")
  if (use_actor && (.is_tna(x) || inherits(x, "group_tna"))) {
    # rebuilt with the metadata the model keeps, where `actor` is read
    x <- .tna_input(x, "sequence_compare()", need_data = TRUE, actor = actor)
  }
  if (!is.null(actor) && !use_actor) {
    warning(warningCondition(
      sprintf(paste0("`actor` is used only by test = \"permutation\" and is ",
                     "ignored with test = \"%s\"."), test),
      class = "nestimate_ignored_argument", call = NULL))
  }
  positive_whole <- function(z, scalar = TRUE) {
    is.numeric(z) && length(z) >= 1L && (!scalar || length(z) == 1L) &&
      all(is.finite(z)) && all(z >= 1 & z <= .Machine$integer.max) &&
      all(z == floor(z))
  }
  .assert(
    "`sub` must be one or more pattern lengths of 1 or more" =
      positive_whole(sub, scalar = FALSE),
    "`min_freq` must be a whole number of 1 or more" = positive_whole(min_freq),
    "`iter` must be a whole number of 1 or more" = positive_whole(iter)
  )
  min_freq <- as.integer(min_freq)
  iter <- as.integer(iter)
  sub <- as.integer(sub)
  if (identical(test, "permutation") && isTRUE(all(iter < 2L))) {
    warning(warningCondition(
      "`iter = 1` gives no effect size (NA): it needs at least two permutations.",
      class = "nestimate_undefined_effect_size", call = NULL))
  }
  adjust <- match.arg(adjust, stats::p.adjust.methods)

  # ---- Extract sequences and group labels ----
  parsed <- .cs_parse_input(x, group, actor = actor, actor_ids = use_actor)
  seq_mat <- parsed$seq_mat
  group_vec <- parsed$group
  n_no_group <- sum(is.na(group_vec))
  if (n_no_group > 0L) {
    warning(warningCondition(
      sprintf(paste0("%d of %d sequences have a missing group and are left ",
                     "out of the counts."), n_no_group, length(group_vec)),
      class = "nestimate_missing_group", call = NULL))
  }
  groups <- sort(unique(group_vec))
  n_groups <- length(groups)
  .assert("Need at least 2 groups" = n_groups >= 2L)

  n <- nrow(seq_mat)
  labelled <- which(!is.na(group_vec))
  p <- ncol(seq_mat)
  sub <- sub[sub <= p]
  .assert("No valid pattern lengths (sub > sequence length)" = length(sub) >= 1L)

  pat_list <- .cs_extract_patterns(seq_mat, sub)

  # Blocked scheme (see the Nested data section): built once, only with actor
  # Several actor columns are nested levels (.nested_design() in
  # R/permutation_test.R); one column keeps the one-level scheme and its draws.
  nested <- use_actor && length(actor) > 1L
  design <- if (nested) {
    .nested_design(parsed$actor, group_vec, actor, alpha = 0.05)
  } else if (use_actor) {
    .cs_actor_design(parsed$actor, group_vec, actor, alpha = 0.05)
  }

  group_idx <- lapply(groups, function(g) which(group_vec == g))
  names(group_idx) <- groups

  row_list <- lapply(seq_along(sub), function(si) {
    k <- sub[si]
    pat_mat <- pat_list[[si]]
    unique_pats <- sort(unique(pat_mat[nzchar(pat_mat)]))
    if (!length(unique_pats)) return(NULL)

    counts_all <- vapply(groups, function(g) {
      vals <- pat_mat[, group_idx[[g]], drop = FALSE]
      idx <- match(vals, unique_pats, nomatch = 0L)
      tabulate(idx, nbins = length(unique_pats))
    }, integer(length(unique_pats)))
    if (!is.matrix(counts_all)) counts_all <- matrix(counts_all, ncol = n_groups)
    rownames(counts_all) <- unique_pats
    colnames(counts_all) <- groups

    total_by_group <- colSums(counts_all)
    N_grand <- sum(total_by_group)
    if (N_grand == 0) return(NULL)

    # min_freq filter: every group must meet threshold
    keep <- apply(counts_all, 1, min) >= min_freq
    if (!any(keep)) return(NULL)
    counts <- counts_all[keep, , drop = FALSE]
    kept_pats <- rownames(counts)
    n_pat <- nrow(counts)

    props <- sweep(counts, 2, total_by_group, `/`)
    props[!is.finite(props)] <- NA_real_

    # Standardized residuals: (o - e) / sqrt(e * (1 - r/N) * (1 - c/N))
    # 2xG table is (pattern, total - pattern). Group totals come from the
    # unfiltered count matrix so "rest" includes rare patterns.
    resids <- matrix(0, nrow = n_pat, ncol = n_groups,
                     dimnames = list(kept_pats, groups))
    col_props <- total_by_group / N_grand
    row_sums <- rowSums(counts)
    row_props <- row_sums / N_grand
    expected <- outer(row_sums, col_props)
    denom <- sqrt(expected * (1 - row_props) *
                    rep(1 - col_props, each = n_pat))
    resids[] <- (counts - expected) / denom
    resids[!is.finite(resids)] <- 0

    freq_df  <- as.data.frame(counts, stringsAsFactors = FALSE)
    names(freq_df)  <- paste0("freq_",  groups)
    prop_df  <- as.data.frame(props,  stringsAsFactors = FALSE)
    names(prop_df)  <- paste0("prop_",  groups)
    resid_df <- as.data.frame(resids, stringsAsFactors = FALSE)
    names(resid_df) <- paste0("resid_", groups)

    rows <- data.table(pattern = kept_pats, length = k)
    rows <- cbind(rows, freq_df, prop_df, resid_df)

    # ---- Inference ----
    if (test == "chisq") {
      chi <- vapply(seq_len(n_pat), function(i) {
        row1 <- counts[i, ]
        row2 <- total_by_group - row1
        tab <- rbind(row1, row2)
        ch <- suppressWarnings(stats::chisq.test(tab))
        c(unname(ch$statistic), ch$p.value)
      }, numeric(2L))
      rows$statistic <- chi[1L, ]
      rows$p_value <- chi[2L, ]
    } else if (test == "permutation") {
      # The statistic of a pattern is computed on the table of every pattern
      # of this length, kept or not, so its group margins do not depend on
      # which patterns the observed labels let through the min_freq filter;
      # only the reported rows are subset.
      stat_obs <- .cs_pattern_statistic(counts_all)[keep]
      stat_perm <- matrix(0, nrow = n_pat, ncol = iter)
      stat_ge <- integer(n_pat)

      # A loop on purpose: one permutation at a time keeps a single
      # patterns-by-groups table in memory, not iter of them.
      for (it in seq_len(iter)) {
        perm_group <- if (is.null(design)) {
          shuffled <- group_vec
          shuffled[labelled] <- group_vec[labelled[sample.int(length(labelled))]]
          shuffled
        } else if (nested) {
          .nested_permute(design)
        } else {
          .cs_actor_permute(design)
        }
        perm_idx <- lapply(groups, function(g) which(perm_group == g))
        perm_counts_all <- vapply(seq_along(groups), function(gi) {
          vals <- pat_mat[, perm_idx[[gi]], drop = FALSE]
          idx <- match(vals, unique_pats, nomatch = 0L)
          tabulate(idx, nbins = length(unique_pats))
        }, integer(length(unique_pats)))
        if (!is.matrix(perm_counts_all)) {
          perm_counts_all <- matrix(perm_counts_all, ncol = n_groups)
        }
        stat_perm[, it] <- .cs_pattern_statistic(perm_counts_all)[keep]
        stat_ge <- stat_ge + (stat_perm[, it] >= stat_obs)
      }

      perm_mean <- rowMeans(stat_perm)
      perm_sd <- apply(stat_perm, 1, sd)
      perm_sd[perm_sd == 0] <- 1
      rows$effect_size <- (stat_obs - perm_mean) / perm_sd
      rows$p_value <- (stat_ge + 1) / (iter + 1)
    }
    # test == "none" adds nothing

    rows
  })
  row_list <- Filter(Negate(is.null), row_list)

  if (!length(row_list)) {
    stop(errorCondition(
      sprintf("No patterns with min_freq >= %d in all groups.", min_freq),
      class = "nestimate_bad_input", call = NULL))
  }

  results <- rbindlist(row_list)

  # Adjust p-values ONCE across the full pattern set
  if ("p_value" %in% names(results) && adjust != "none") {
    results$p_value <- stats::p.adjust(results$p_value, method = adjust)
  }

  # Sort: by p_value if tested, else by max |residual|
  if ("p_value" %in% names(results)) {
    if ("effect_size" %in% names(results)) {
      results <- results[order(results$p_value, -abs(results$effect_size)), ]
    } else {
      results <- results[order(results$p_value, -results$statistic), ]
    }
  } else {
    resid_cols <- paste0("resid_", groups)
    max_r <- do.call(pmax, lapply(resid_cols, function(cn) abs(results[[cn]])))
    results <- results[order(-max_r), ]
  }
  rownames(results) <- NULL

  params <- list(sub = sub, min_freq = min_freq,
                 test = test, iter = iter, adjust = adjust)
  if (nested) {
    params <- c(params, list(actor = actor, n_actors = design$n_blocks,
                             design = design$design_label,
                             actor_levels = design$levels))
  } else if (!is.null(design)) {
    params <- c(params, list(actor = actor, n_actors = design$n_actors,
                             design = design$design))
  }

  # the shape htna (CRAN) reads: a list with `$patterns` one row per pattern
  structure(list(
    patterns   = as.data.frame(results, stringsAsFactors = FALSE),
    groups     = groups,
    n_patterns = nrow(results),
    params     = params
  ), class = "net_sequence_comparison")
}


# ---- Input parsing ----

# `actor` names the actor column, set aside from the positions of a data
# frame or matrix whenever it is given; the ids themselves (one per row of
# `seq_mat`, returned as `actor`) are resolved only when `actor_ids` is TRUE.
#' @noRd
.cs_parse_input <- function(x, group, actor = NULL, actor_ids = FALSE) {
  # a group_tna is read as the group of networks it converts to; a single
  # tna model has its own branch below
  if (inherits(x, "group_tna")) {
    x <- .tna_input(x, "sequence_compare()", need_data = TRUE)
  }
  # netobject_group: each element has $data
  if (inherits(x, "netobject_group")) {
    .refuse_onehot_network(x, "sequence_compare()")
    group_names <- names(x)
    mats <- lapply(seq_along(x), function(i) {
      d <- .coerce_sequence_input(x[[i]])
      if (is.null(d)) stop(errorCondition(
        "netobject_group element has no $data.",
        class = "nestimate_bad_input", call = NULL))
      .cs_as_char_matrix(d)
    })
    # Align column count
    max_cols <- max(vapply(mats, ncol, integer(1)))
    mats <- lapply(mats, function(m) {
      if (ncol(m) < max_cols) {
        pad <- matrix(NA_character_, nrow(m), max_cols - ncol(m))
        cbind(m, pad)
      } else m
    })
    seq_mat <- do.call(rbind, mats)
    group_vec <- rep(group_names, vapply(mats, nrow, integer(1)))
    group_ids <- function(col) {
      unlist(lapply(seq_along(x), function(i) {
        .permutation_block_ids(x[[i]], col, nrow(mats[[i]]),
                               sprintf("group '%s'", group_names[i]))
      }), use.names = FALSE)
    }
    # several actor columns (nested levels): one id vector per level
    ids <- if (actor_ids) {
      if (length(actor) == 1L) group_ids(actor) else lapply(actor, group_ids)
    }
    return(list(seq_mat = seq_mat, group = group_vec, actor = ids))
  }

  # netobject or tna: extract $data
  drop_actor <- FALSE
  if (inherits(x, "tna") || inherits(x, "netobject") ||
      inherits(x, "cograph_network")) {
    .refuse_onehot_network(x, "sequence_compare()")
    d <- .coerce_sequence_input(x)
    if (is.null(d)) {
      stop(errorCondition("Object has no $data.",
                          class = "nestimate_bad_input", call = NULL))
    }
    seq_mat <- .cs_as_char_matrix(d)
    ids <- if (actor_ids) {
      if (length(actor) == 1L) {
        .permutation_block_ids(x, actor, nrow(seq_mat), "x")
      } else {
        lapply(actor, function(col) {
          .permutation_block_ids(x, col, nrow(seq_mat), "x")
        })
      }
    }
  } else if (is.data.frame(x) || is.matrix(x)) {
    # read first, so an absent actor column is named as such
    ids <- if (actor_ids) {
      if (length(actor) == 1L) .cs_frame_actor_ids(x, actor) else
        lapply(actor, function(col) .cs_frame_actor_ids(x, col))
    }
    if (is.data.frame(x)) {
      taken <- if (is.character(group) && length(group) == 1L) group
      .refuse_undeclared_roles(x, "sequence_compare()",
                               taken = c(taken, actor),
                               via_network = TRUE, whole_frame = TRUE)
    }
    .refuse_binary_matrix(x, "sequence_compare()")
    seq_mat <- .cs_as_char_matrix(x)
    # the actor column is set aside after the group is read, which may be it
    drop_actor <- !is.null(actor) && any(actor %in% colnames(seq_mat))
  } else {
    stop(errorCondition(
      "x must be a netobject_group, netobject, tna, data.frame, or matrix.",
      class = "nestimate_bad_input", call = NULL))
  }

  # Resolve group
  if (is.null(group)) {
    stop(errorCondition("'group' is required when x is not a netobject_group.",
                        class = "nestimate_bad_input", call = NULL))
  }
  if (length(group) == 1L && is.character(group) && group %in% colnames(seq_mat)) {
    group_vec <- seq_mat[, group]
    seq_mat <- seq_mat[, colnames(seq_mat) != group, drop = FALSE]
  } else {
    .assert("'group' length must match nrow(x)" = length(group) == nrow(seq_mat))
    group_vec <- as.character(group)
  }
  if (drop_actor && any(actor %in% colnames(seq_mat))) {
    seq_mat <- seq_mat[, !colnames(seq_mat) %in% actor, drop = FALSE]
  }

  list(seq_mat = seq_mat, group = group_vec, actor = ids)
}

# A data frame or matrix of sequences as a character matrix, converting each
# column on its own: as.matrix() on a data frame formats a numeric column to
# a common width (1 and 10 become " 1" and "10"), so the same state would be
# spelled differently in two groups.
#' @noRd
.cs_as_char_matrix <- function(d) {
  d <- as.data.frame(d, stringsAsFactors = FALSE)
  matrix(unlist(lapply(d, as.character), use.names = FALSE),
         nrow = nrow(d), ncol = ncol(d),
         dimnames = list(NULL, names(d)))
}

# The actor id of every row of a data frame or matrix `x`, from its column
# `actor`, as character.
#' @noRd
.cs_frame_actor_ids <- function(x, actor) {
  if (!actor %in% colnames(x)) {
    stop(errorCondition(
      sprintf("`actor = \"%s\"` is not a column of x.", actor),
      class = "nestimate_actor_missing", call = NULL))
  }
  ids <- if (is.data.frame(x)) x[[actor]] else x[, actor]
  if (anyNA(ids)) {
    stop(errorCondition(
      sprintf("`actor = \"%s\"` has %d missing values in x.",
              actor, sum(is.na(ids))),
      class = "nestimate_actor_missing", call = NULL))
  }
  as.character(ids)
}


# ---- Blocked (actor-level) permutation for two or more groups ----

# The multi-group analogue of .block_design() in R/permutation_test.R. Rows
# with a missing group take no part and keep NA. An actor whose sequences
# all lie in one group is "pure": the pure actors' labels are shuffled among
# them, each actor keeping its sequences together. An actor with sequences in
# several groups is "crossed": its labels are shuffled among its own rows, so
# it keeps its number of sequences per group. Warns when the scheme has too
# few distinct arrangements for any p-value to fall below `alpha`.
#' @noRd
.cs_actor_design <- function(actor_ids, group_vec, actor, alpha = 0.05,
                             warn = TRUE) {
  used <- which(!is.na(group_vec))
  ids <- actor_ids[used]
  grp <- group_vec[used]
  n_labels <- tapply(grp, ids, function(g) length(unique(g)))
  is_pure <- n_labels == 1L
  pure <- names(n_labels)[is_pure]
  crossed <- names(n_labels)[!is_pure]

  pure_rows <- used[ids %in% pure]
  first_label <- tapply(grp, ids, function(g) g[[1L]])
  pure_label <- unname(first_label[pure])
  crossed_rows <- used[ids %in% crossed]
  crossed_block <- actor_ids[crossed_rows]

  # log number of distinct label arrangements: a multinomial coefficient over
  # the pure actors' labels, and one over each crossed actor's rows
  log_multinomial <- function(labels) {
    lfactorial(length(labels)) - sum(lfactorial(table(labels)))
  }
  log_arrangements <- log_multinomial(pure_label) +
    sum(vapply(split(group_vec[crossed_rows], crossed_block),
               log_multinomial, numeric(1L)))
  if (warn && log_arrangements < log(1 / alpha)) {
    warning(warningCondition(
      sprintf(paste0("`actor = \"%s\"` allows only %d distinct permutations, ",
                     "so the exact test cannot give a p-value below %.3g ",
                     "(alpha = %g); a Monte Carlo p-value falls below it only ",
                     "by chance. More actors are needed for this test to ",
                     "detect anything."),
              actor, as.integer(round(exp(log_arrangements))),
              exp(-log_arrangements), alpha),
      class = "nestimate_few_actors", call = NULL))
  }

  list(
    group = group_vec,
    pure_rows = pure_rows,
    pure_index = match(actor_ids[pure_rows], pure),
    pure_label = pure_label,
    crossed_rows = crossed_rows,
    crossed_block = crossed_block,
    crossed_sorted = crossed_rows[order(crossed_block)],
    n_actors = length(n_labels),
    n_pure = length(pure),
    n_crossed = length(crossed),
    design = if (length(crossed) == 0L) "between"
             else if (length(pure) == 0L) "within" else "mixed",
    log_arrangements = log_arrangements
  )
}

# One blocked permutation of the group labels, as a vector aligned with the
# rows (NA where the group is missing).
#' @noRd
.cs_actor_permute <- function(design) {
  perm_group <- design$group
  if (length(design$pure_label) > 1L) {
    shuffled <- design$pure_label[sample.int(length(design$pure_label))]
    perm_group[design$pure_rows] <- shuffled[design$pure_index]
  }
  if (length(design$crossed_rows) > 0L) {
    # rows grouped by actor in random within-actor order receive the
    # actor-grouped original labels: a uniform shuffle inside each actor
    target <- design$crossed_rows[order(design$crossed_block,
                                        stats::runif(length(design$crossed_rows)))]
    perm_group[target] <- design$group[design$crossed_sorted]
  }
  perm_group
}


# ---- Pattern extraction (vectorized) ----

#' @noRd
.cs_extract_patterns <- function(m, sub) {
  n <- nrow(m)
  p <- ncol(m)
  mis <- is.na(m)

  lapply(sub, function(k) {
    n_pos <- p - k + 1L
    if (n_pos < 1L) {
      return(matrix("", nrow = 0, ncol = n))
    }
    # Build pattern strings for each position x sequence
    pats <- lapply(seq_len(n_pos), function(i) {
      idx <- i:(i + k - 1L)
      has_na <- rowSums(mis[, idx, drop = FALSE]) > 0L
      cols <- m[, idx, drop = FALSE]
      pat <- do.call(paste, c(as.data.frame(cols, stringsAsFactors = FALSE),
                              list(sep = "->")))
      pat[has_na] <- ""
      pat
    })
    matrix(unlist(pats, use.names = FALSE), nrow = n_pos, ncol = n,
           byrow = TRUE)
  })
}


# ---- Test statistic ----

#' @noRd
.cs_pattern_statistic <- function(x) {
  n <- sum(x)
  nr <- nrow(x)
  nc <- ncol(x)
  rs <- rowSums(x)
  cs <- colSums(x)
  expected <- outer(rs, cs) / n
  sqrt(rowSums((x - expected)^2))
}


# ---- S3 Methods ----

#' @rdname sequence_compare
#' @export
print.net_sequence_comparison <- function(x, n = 10L, digits = 2L, ...) {
  .check_print_args(n, digits)
  params <- x$params
  groups <- x$groups
  n_patterns <- x$n_patterns
  cat(sprintf("Sequence Comparison  [%d patterns | %d groups: %s]\n",
              n_patterns, length(groups), paste(groups, collapse = ", ")))
  cat(sprintf("  Lengths: %s  |  min_freq: %d",
              paste(params$sub, collapse = ", "), params$min_freq))
  test <- params$test
  if (identical(test, "permutation")) {
    cat(sprintf("  |  permutation: %d iter (%s)", params$iter, params$adjust))
    if (length(params$actor) == 1L) {
      cat(sprintf(", actor: %s (%d actors, %s)", params$actor,
                  params$n_actors, params$design))
    } else if (length(params$actor) > 1L) {
      cat(sprintf(", actor: %s", params$design))
    }
  } else if (identical(test, "chisq")) {
    cat(sprintf("  |  chi-square  (%s)", params$adjust))
  }
  cat("\n")
  if (n_patterns == 0L) return(invisible(x))

  table <- summary(x, format = "long")
  shown_patterns <- utils::head(unique(table$pattern), n)
  top <- table[table$pattern %in% shown_patterns, , drop = FALSE]
  # display only: the length is read off the pattern, short headers fit
  # the console; summary() keeps the full names
  top$length <- NULL
  short <- c(proportion = "prop", residual = "resid",
             effect_size = "effect", statistic = "stat", p_value = "p")
  hit <- names(top) %in% names(short)
  names(top)[hit] <- short[names(top)[hit]]
  cat("\n")
  .print_result_rows(top, digits, p_cols = c("p_value", "p"))
  if (n_patterns > n) {
    cat(sprintf("  ... and %d more patterns (%d rows); summary() returns them all\n",
                n_patterns - n, nrow(table) - nrow(top)))
  }
  invisible(x)
}


#' @rdname sequence_compare
#' @export
summary.net_sequence_comparison <- function(object,
                                            format = c("wide", "long"), ...) {
  format <- match.arg(format)
  if (identical(format, "long")) {
    return(.sc_long(object$patterns, object$groups))
  }
  object$patterns
}







#' One row per pattern and group
#'
#' @param patterns The wide pattern table: `pattern`, `length`, per group
#'   `freq_<group>`, `prop_<group>`, `resid_<group>`, then the test columns.
#' @param groups The group names, in the order of its columns.
#' @return A data frame with columns `pattern`, `length`, `group`, `count`,
#'   `proportion`, `residual`, then the per-pattern test columns
#'   (`effect_size`, `statistic`, `p_value`) that the table holds. Rows keep
#'   the pattern order of `patterns`, groups in `groups` order within each.
#' @noRd
.sc_long <- function(patterns, groups) {
  n_pat <- nrow(patterns)
  n_grp <- length(groups)
  row_id <- rep(seq_len(n_pat), each = n_grp)
  group_id <- rep(seq_len(n_grp), times = n_pat)
  pick <- function(prefix) {
    block <- as.matrix(patterns[paste0(prefix, groups)])
    block[cbind(row_id, group_id)]
  }
  long <- data.frame(
    pattern    = patterns$pattern[row_id],
    length     = patterns$length[row_id],
    group      = groups[group_id],
    count      = pick("freq_"),
    proportion = pick("prop_"),
    residual   = pick("resid_"),
    stringsAsFactors = FALSE
  )
  test_cols <- intersect(c("effect_size", "statistic", "p_value"),
                         names(patterns))
  long[test_cols] <- lapply(patterns[test_cols], `[`, row_id)
  stopifnot(nrow(long) == n_pat * n_grp)
  long
}




#' @rdname sequence_compare
#' @import ggplot2
#' @export
plot.net_sequence_comparison <- function(x, top_n = 10L,
                                          style = c("auto", "pyramid", "heatmap"),
                                          sort = c("statistic", "frequency"),
                                          alpha = 0.05,
                                          show_residuals = FALSE, ...) {
  style <- match.arg(style)
  sort  <- match.arg(sort)
  pat <- x$patterns
  groups <- x$groups
  if (nrow(pat) == 0) {
    message("No patterns to plot.")
    return(invisible(NULL))
  }

  # Smart default: the back-to-back pyramid only makes sense for 2 groups,
  # so anything else falls back to the heatmap automatically. An explicit
  # style = "pyramid" on != 2 groups still errors in .sc_plot_pyramid().
  if (style == "auto") style <- if (length(groups) == 2L) "pyramid" else "heatmap"

  resid_cols <- paste0("resid_", groups)
  freq_cols  <- paste0("freq_",  groups)

  if (sort == "frequency") {
    total_freq <- Reduce("+", lapply(freq_cols, function(cn) pat[[cn]]))
    pat <- pat[order(-total_freq), ]
  } else {
    if ("effect_size" %in% names(pat)) {
      pat <- pat[order(-abs(pat$effect_size)), ]
    } else if ("statistic" %in% names(pat)) {
      pat <- pat[order(-pat$statistic), ]
    } else {
      max_r <- do.call(pmax, lapply(resid_cols, function(cn) abs(pat[[cn]])))
      pat <- pat[order(-max_r), ]
    }
  }
  pat <- utils::head(pat, top_n)

  if (style == "heatmap") {
    return(.sc_plot_heatmap(pat, groups, resid_cols))
  }
  .sc_plot_pyramid(pat, groups, alpha, show_residuals)
}

#' @noRd
.sc_plot_pyramid <- function(pat, groups, alpha, show_residuals = FALSE) {
  if (length(groups) != 2L) {
    stop(errorCondition(
      paste0(
        "style = 'pyramid' requires exactly 2 groups; got ",
        length(groups),
        ". Use style = 'heatmap' instead."),
      class = "nestimate_bad_input", call = NULL))
  }
  g1 <- groups[1]; g2 <- groups[2]
  prop1 <- paste0("prop_", g1); prop2 <- paste0("prop_", g2)
  freq1 <- paste0("freq_", g1); freq2 <- paste0("freq_", g2)
  rcol1 <- paste0("resid_", g1); rcol2 <- paste0("resid_", g2)

  # Preserve the rank order passed in (top-ranked first) so the pyramid
  # agrees with the heatmap. Reverse factor levels so row 1 appears at
  # the top of the y-axis rather than the bottom.
  resid1 <- pat[[rcol1]]
  resid2 <- pat[[rcol2]]

  pyramid <- data.frame(
    pattern = factor(pat$pattern, levels = rev(pat$pattern)),
    left    = -pat[[prop1]],
    right   =  pat[[prop2]],
    freq_left   = pat[[freq1]],
    freq_right  = pat[[freq2]],
    resid_left  = resid1,
    resid_right = resid2,
    stringsAsFactors = FALSE
  )

  r_max <- max(abs(c(resid1, resid2)), na.rm = TRUE)
  x_max <- max(abs(c(pyramid$left, pyramid$right)), na.rm = TRUE)
  has_pval <- "p_value" %in% names(pat)
  # the centre gap holds the p-values, so it is wider when they are shown
  gutter <- x_max * if (has_pval) 0.12 else 0.06
  bar_hw <- 0.42
  y_num <- as.numeric(pyramid$pattern)
  # The bars start at the edges of the gap, so the axis counts from there:
  # each side's ticks are moved outwards by the gap, up to its longest bar.
  ticks <- pretty(c(0, x_max), n = 5L)
  side_ticks <- lapply(list(-pyramid$left, pyramid$right), function(prop) {
    ticks[ticks <= max(prop, na.rm = TRUE) + 1e-12]
  })
  tick_at <- c(-rev(side_ticks[[1L]]) - gutter, side_ticks[[2L]] + gutter)
  tick_value <- c(rev(side_ticks[[1L]]), side_ticks[[2L]])

  rect_df <- rbind(
    data.frame(yidx = y_num, ymin = y_num - bar_hw, ymax = y_num + bar_hw,
               xmin = pyramid$left - gutter, xmax = -gutter,
               freq = pyramid$freq_left, resid = pyramid$resid_left,
               side = "left", stringsAsFactors = FALSE),
    data.frame(yidx = y_num, ymin = y_num - bar_hw, ymax = y_num + bar_hw,
               xmin = gutter, xmax = pyramid$right + gutter,
               freq = pyramid$freq_right, resid = pyramid$resid_right,
               side = "right", stringsAsFactors = FALSE)
  )

  if (has_pval) {
    p_num <- ifelse(pat$p_value < 0.001, "<.001",
              ifelse(pat$p_value < 0.01,
                     sprintf("%.3f", pat$p_value),
                     sprintf("%.2f", pat$p_value)))
    # `alpha` is the significance threshold for the pyramid's p-value
    # display: patterns with p < alpha are starred and drawn bold/dark,
    # the rest stay plain grey so the reader sees which patterns clear
    # the chosen level.
    p_sig <- !is.na(pat$p_value) & pat$p_value < alpha
    p_df <- data.frame(
      yidx       = y_num,
      p_label    = ifelse(p_sig, paste0(p_num, "*"), p_num),
      sig        = p_sig,
      p_face     = ifelse(p_sig, "bold.italic", "italic"),
      p_color    = ifelse(p_sig, "grey15", "grey55"),
      stringsAsFactors = FALSE
    )
  }

  # Residual labels inside each bar (optional)
  if (show_residuals) {
    rect_df$x_center <- (rect_df$xmin + rect_df$xmax) / 2
    # a residual is written only inside a bar wide enough to hold it; the
    # count beside the bar is always shown
    wide_enough <- (rect_df$xmax - rect_df$xmin) >= x_max * 0.2
    rect_df$resid_label <- ifelse(wide_enough,
                                  sprintf("%.2f", rect_df$resid), "")
    rect_df$text_color <- ifelse(abs(rect_df$resid) > r_max * 0.35,
                                  "white", "grey30")
  }

  p <- ggplot() +
    geom_rect(data = rect_df,
              aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
                  fill = resid)) +
    geom_text(data = rect_df,
              aes(x = ifelse(side == "left", xmin, xmax),
                  y = yidx, label = freq),
              hjust = ifelse(rect_df$side == "left", 1.15, -0.15),
              size = 3, fontface = "bold",
              color = ifelse(abs(rect_df$resid) > r_max * 0.5, "grey25", "grey45")) +
    {if (show_residuals)
      geom_text(data = rect_df,
                aes(x = x_center, y = yidx, label = resid_label),
                size = 2.8, fontface = "bold",
                color = rect_df$text_color)
    } +
    {if (has_pval)
      geom_text(data = p_df,
                aes(x = 0, y = yidx, label = p_label),
                size = 2.5, color = p_df$p_color, fontface = p_df$p_face)
    } +
    scale_fill_gradient2(low = "#D33F6A", mid = "white", high = "#4A6FE3",
                         midpoint = 0, limits = c(-3, 3),
                         oob = scales::squish,
                         name = "Standardized\nresidual") +
    scale_y_continuous(breaks = y_num,
                       labels = as.character(pat$pattern)) +
    scale_x_continuous(
      breaks = tick_at,
      labels = format(tick_value, scientific = FALSE, trim = TRUE),
      # room for the counts printed beyond the longest bars
      expand = ggplot2::expansion(mult = 0.15)
    ) +
    coord_cartesian(clip = "off") +
    labs(x = "Proportion", y = NULL,
         title = "Sequence Pattern Comparison",
         subtitle = paste0(g1, "  <<--    -->>  ", g2)) +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.y          = element_text(family = "mono", size = 8),
      axis.ticks.y         = element_blank(),
      panel.grid.major.y   = element_blank(),
      panel.grid.minor     = element_blank(),
      plot.title           = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle        = element_text(hjust = 0.5, color = "grey40",
                                           size = 11),
      legend.position      = "right",
      plot.margin          = margin(5, 10, 5, 5)
    )

  print(p)
  invisible(p)
}

#' @noRd
.sc_plot_heatmap <- function(pat, groups, resid_cols) {
  long <- as.data.frame(data.table::rbindlist(lapply(seq_along(groups), function(gi) {
    data.frame(
      pattern = pat$pattern,
      group   = groups[gi],
      resid   = pat[[resid_cols[gi]]],
      stringsAsFactors = FALSE
    )
  })))
  long$pattern <- factor(long$pattern, levels = rev(pat$pattern))
  long$group   <- factor(long$group, levels = groups)

  r_max <- max(abs(long$resid), na.rm = TRUE)
  # Saturate at +/-3 (|z|>3 is the conventional "very strong" threshold).
  # Anything beyond clips to full color via scales::squish so mid-range
  # residuals (+/-1 to +/-2) pick up visible color instead of fading to white.
  r_lim <- 3

  p <- ggplot(long, aes(x = group, y = pattern, fill = resid)) +
    geom_tile(color = "white") +
    geom_text(aes(label = sprintf("%.2f", resid)),
              color = "white", size = 5, fontface = "bold") +
    scale_fill_gradient2(low = "#D33F6A", mid = "white", high = "#4A6FE3",
                         midpoint = 0, limits = c(-r_lim, r_lim),
                         oob = scales::squish,
                         name = "Standardized\nresidual") +
    labs(x = "Groups", y = NULL, title = "Sequence Pattern Comparison") +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.y        = element_text(family = "mono", size = 10),
      axis.text.x        = element_text(angle = 0, size = 11,
                                         face = "bold"),
      axis.title.x       = element_text(size = 14),
      panel.grid         = element_blank(),
      plot.title         = element_text(hjust = 0.5, face = "bold", size = 15),
      legend.position    = "right",
      legend.title       = element_text(size = 12),
      legend.text        = element_text(size = 11),
      legend.key.height  = unit(1.2, "cm"),
      plot.margin        = margin(10, 15, 10, 10)
    )

  print(p)
  invisible(p)
}
