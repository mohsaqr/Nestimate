# sequence_metrics(): per-sequence indices (length, spells, entropy, transitions, first, last and dominant states,
# integrative potential, the composite complexity index). Reference: TraMineR 2.2 (seqdef with left = NA, gaps = NA,
# right = "DEL"; seqindic, seqistatd, seqdss, seqdur, seqintegr), and for complexity_index the composite its
# documentation states (0.4 entropy + 0.4 transition rate + 0.2 min(CV of spell durations, 1); not TraMineR's
# seqici) written on TraMineR's spells. Re-expressed from local_testing_and_equivalence/
# test-equiv-sequence-metrics-traminer.R (ten datasets compared by agreement shares); here three datasets.
# Where a sequence has an internal gap TraMineR joins the states on both sides of the gap into one run and
# Nestimate does not: those sequences are compared separately as a known difference.

# TraMineR's indices in sequence_metrics()' columns, one row per sequence (`sequence` = row number).
sq_traminer <- function(wide, favorable, omega) {
  alphabet <- sort(unique(stats::na.omit(unlist(wide, use.names = FALSE))))
  sequences <- suppressMessages(TraMineR::seqdef(wide, left = NA, gaps = NA, right = "DEL", alphabet = alphabet,
                                                 cpal = rep("#999999", length(alphabet))))
  indices <- TraMineR::seqindic(sequences, indic = c("lgth", "nonm", "visited", "transp", "meand", "entr"))
  shares <- TraMineR::seqistatd(sequences, prop = TRUE)
  spells <- as.matrix(TraMineR::seqdss(sequences))
  spells[spells %in% c("%", "*")] <- NA
  durations <- as.matrix(TraMineR::seqdur(sequences))
  rows <- seq_len(nrow(spells))
  dominant <- alphabet[max.col(shares, ties.method = "first")]
  variation <- apply(durations, 1L, \(d) {
    d <- d[!is.na(d)]
    if (length(d) == 1L) NA_real_ else min(stats::sd(d) / mean(d), 1)
  })
  data.frame(
    sequence = rows, valid_n = indices$NonM, valid_proportion = indices$NonM / indices$Lgth,
    unique_states = indices$Visited, mean_spell_duration = indices$MeanD,
    max_spell_duration = apply(durations, 1L, max, na.rm = TRUE), longitudinal_entropy = indices$Entr,
    simpson_diversity = 1 - rowSums(shares^2), self_loop_tendency = 1 - indices$Transp, transition_rate = indices$Transp,
    initial_state_persistence = durations[, 1L] / indices$Lgth,
    initial_state_proportion = shares[cbind(rows, match(spells[, 1L], alphabet))],
    first_state = spells[, 1L], last_state = spells[cbind(rows, rowSums(!is.na(spells)))],
    dominant_state = dominant, dominant_proportion = apply(shares, 1L, max),
    dominant_max_spell = vapply(rows, \(i) max(durations[i, which(spells[i, ] == dominant[i])]), numeric(1)),
    integrative_potential = as.vector(TraMineR::seqintegr(sequences, state = favorable, pow = omega)),
    complexity_index = ifelse(is.na(variation), 0, 0.4 * indices$Entr + 0.4 * indices$Transp + 0.2 * variation),
    stringsAsFactors = FALSE)
}

# Sequences with an internal gap: a missing position between two observed ones.
sq_has_gap <- function(wide) {
  observed <- !is.na(as.matrix(wide))
  rowSums(observed) < max.col(observed, "last") - max.col(observed, "first") + 1L
}

sq_numbered <- function(metrics) cbind(sequence = seq_len(nrow(metrics)), metrics)

env <- new.env()
utils::data(list = c("biofam", "ex1"), package = "TraMineR", envir = env)
data_sets <- list(
  biofam = as.data.frame(lapply(env$biofam[seq_len(300L), 10:25], as.character), stringsAsFactors = FALSE),
  # tna stores the void positions at the end of a sequence as "%"
  engagement = as.data.frame(lapply(tna::engagement, \(column) {
    column <- as.character(column)
    ifelse(column == "%", NA_character_, column)
  }), stringsAsFactors = FALSE)
)

test_that("sequence indices equal TraMineR on complete sequences", {
  skip_without_reference("TraMineR")
  invisible(lapply(names(data_sets), \(name) {
    wide <- data_sets[[name]]
    favorable <- names(which.max(table(unlist(wide))))
    invisible(lapply(c(1, 2), \(omega) {
      expect_reference(sq_numbered(sequence_metrics(wide, favorable = favorable, omega = omega)),
                       sq_traminer(wide, favorable, omega), reference = "TraMineR", covers = "sequence_metrics()",
                       quantity = sprintf("%s, omega %g", name, omega), tolerance = 1e-12, key = "sequence")
    }))
  }))
})

test_that("on sequences with leading missing positions and internal gaps, TraMineR joins the runs across a gap", {
  skip_without_reference("TraMineR")
  wide <- as.data.frame(lapply(env$ex1[seq_len(6L), 1:13], as.character), stringsAsFactors = FALSE)
  gap <- sq_has_gap(wide)
  found <- sq_numbered(sequence_metrics(wide, favorable = "A"))
  expected <- sq_traminer(wide, "A", 1)
  expect_reference(subset(found, !gap), subset(expected, !gap), reference = "TraMineR", covers = "sequence_metrics()",
                   quantity = "ex1, no internal gap", tolerance = 1e-12, key = "sequence")
  sensitive <- c("sequence", "mean_spell_duration", "max_spell_duration", "self_loop_tendency", "transition_rate",
                 "initial_state_persistence", "dominant_max_spell", "complexity_index")
  expect_known_difference(subset(found, gap, select = sensitive), subset(expected, gap, select = sensitive),
                          reference = "TraMineR", covers = "sequence_metrics()", quantity = "ex1, internal gap",
                          tolerance = 1e-12, key = "sequence",
                          reason = paste("TraMineR (gaps = NA) joins the states before and after a missing position into",
                                         "one spell and one transition; sequence_metrics() ends a spell at a gap, so",
                                         "spell lengths and transition shares differ on those sequences."))
})

# Moved from tests/testthat/test-sequence_metrics.R (1.2.0): with two groups the F of sequence_metrics(group =) is
# the square of the pooled-variance two-sample t statistic.
test_that("two-group F equals the squared pooled-variance t of stats::t.test()", {
  d <- data.frame(T1 = c("A", "A", "B", "A", "A", "B", "B", "A"),
                  T2 = c("B", "A", "B", "B", "A", "A", "B", "A"),
                  T3 = c("A", "B", "A", "A", "B", "A", "A", "B"),
                  T4 = c("B", "A", "A", "B", "A", "A", "A", "B"),
                  cond = rep(c("x", "y"), each = 4), stringsAsFactors = FALSE)
  per_seq <- sequence_metrics(d, meta = TRUE)
  set.seed(1)
  cmp <- sequence_metrics(d, group = "cond", iter = 50, format = "wide")
  x <- per_seq$transition_rate[per_seq$cond == "x"]
  y <- per_seq$transition_rate[per_seq$cond == "y"]
  expect_reference(cmp$statistic[cmp$index == "transition_rate"],
                   unname(stats::t.test(y, x, var.equal = TRUE)$statistic)^2, reference = "stats",
                   covers = "sequence_metrics()", quantity = "F of transition_rate, two groups (t squared)",
                   tolerance = 1e-12, measure = "relative")
})

# ---- The indices without a TraMineR counterpart, and the burn-in ------------
# Two references. codyna::sequence_indices() (the definitions come from it) on sequences without a burn-in and
# without gaps. And sq_text(): the definitions of ?sequence_metrics applied to each sequence written as one string
# ("AAB.BC", "." a missing position), with regular expressions in place of run lengths and counts, so that it
# shares no step with the package. It is the only reference at internal gaps and for the burn-in.

sq_count <- function(text, state) lengths(regmatches(text, gregexpr(state, text, fixed = TRUE)))
sq_share <- function(text, state) sq_count(text, state) / nchar(text)
sq_mode <- function(text, states) {
  counts <- vapply(states, \(s) sq_count(text, s), integer(1))
  names(counts)[counts == max(counts)]
}

# The emergent state: `opening` is the length of the initial state's opening spell, `later` the spells after it.
sq_emergent <- function(text, spells, later, opening, initial, states) {
  lengths_of <- nchar(spells)
  dominant <- sort(sq_mode(text, states))[1L]
  longest_dominant <- max(lengths_of[startsWith(spells, dominant)])
  settled <- spells[lengths_of >= 3L & lengths_of > longest_dominant]
  back <- later[startsWith(later, initial) & nchar(later) >= 3L]
  back <- back[2 * nchar(back) > opening]
  candidates <- c(settled[order(-nchar(settled), seq_along(settled))][1L],
                  if (dominant != initial && longest_dominant >= 3L) strrep(dominant, longest_dominant),
                  back[order(-nchar(back))][1L])
  candidates <- candidates[!is.na(candidates)]
  if (!length(candidates)) return(list(state = NA_character_, spell = NA_real_, share = NA_real_))
  best <- candidates[which.max(nchar(candidates))]
  state <- substr(best, 1L, 1L)
  list(state = state, spell = nchar(best), share = sq_count(text, state) / sum(nchar(spells)))
}

# All indices of one sequence; `states` is the alphabet of the data.
sq_text <- function(text, states, favorable, omega) {
  a <- length(states)
  p <- nchar(text)
  spells <- regmatches(text, gregexpr("([A-Z])\\1*", text, perl = TRUE))[[1L]]
  letters_in <- strsplit(text, "")[[1L]]
  n <- nchar(gsub(".", "", text, fixed = TRUE))
  shares <- vapply(states, \(s) sq_count(text, s), integer(1)) / n
  pairs <- if (p > 1L) substring(text, seq_len(p - 1L), seq(2L, p)) else character()
  pairs <- grep(".", pairs, fixed = TRUE, value = TRUE, invert = TRUE)
  change <- pairs[!grepl("^(.)\\1$", pairs, perl = TRUE)]
  first <- substr(spells[1L], 1L, 1L)
  dominant <- sort(sq_mode(text, states))[1L]
  emergent <- sq_emergent(text, spells, spells[-1L], nchar(spells[1L]), first, states)
  entropy <- sum(-shares[shares > 0] * log(shares[shares > 0], base = a))
  rate <- if (length(pairs)) length(change) / length(pairs) else NA_real_
  # recurrence at a lag: the string laid over itself
  recurs <- vapply(seq_len(max(p - 2L, 0L)) + 1L, \(lag) {
    here <- letters_in[seq_len(p - lag)]
    sum(here == letters_in[-seq_len(lag)] & here != ".") / (p - lag)
  }, numeric(1))
  seen <- which(letters_in != ".")
  data.frame(
    valid_n = n, valid_proportion = n / p, unique_states = sum(shares > 0), mean_spell_duration = mean(nchar(spells)),
    max_spell_duration = max(nchar(spells)), longitudinal_entropy = entropy, simpson_diversity = 1 - sum(shares^2),
    self_loop_tendency = 1 - rate, transition_rate = rate,
    transition_complexity = length(unique(change)) / choose(a, 2L) / 2,
    initial_state_persistence = nchar(spells[1L]) / p, initial_state_proportion = shares[[first]],
    initial_state_influence_decay = sq_share(substr(text, 1L, ceiling(p / 3)), first) -
      sq_share(substr(text, ceiling(2 * p / 3), p), first),
    cyclic_feedback_strength = max(0, recurs), first_state = first, last_state = substr(text, p, p),
    dominant_state = dominant, dominant_proportion = max(shares),
    dominant_max_spell = max(nchar(spells[startsWith(spells, dominant)])),
    emergent_state = emergent$state, emergent_state_persistence = emergent$spell,
    emergent_state_proportion = emergent$share,
    integrative_potential = stats::weighted.mean(letters_in[seen] %in% favorable, seen^omega),
    complexity_index = if (length(spells) == 1L) 0 else
      0.4 * entropy + 0.4 * rate + 0.2 * min(1, stats::sd(nchar(spells)) / mean(nchar(spells))))
}

# The indices compared with the initial state, when the first `b` positions define it.
sq_text_burn_in <- function(text, b, states) {
  none <- data.frame(initial_state = NA_character_, initial_state_persistence = NA_real_,
                     initial_state_proportion = NA_real_, initial_state_influence_decay = NA_real_,
                     emergent_state = NA_character_, emergent_state_persistence = NA_real_,
                     emergent_state_proportion = NA_real_)
  opening <- substr(text, 1L, b)
  after <- substr(text, b + 1L, nchar(text))
  if (!grepl("[A-Z]", opening)) return(none)
  tied <- sq_mode(opening, states)
  # of tied states the one that appears first
  initial <- tied[which.min(vapply(tied, \(s) regexpr(s, opening, fixed = TRUE)[1L], integer(1)))]
  none$initial_state <- initial
  if (!grepl("[A-Z]", after)) return(none)
  q <- nchar(after)
  # still there when the burn-in ends, whatever is missing in between
  holds <- endsWith(sub("\\.+$", "", opening), initial)
  stayed <- if (holds) nchar(sub(sprintf("^\\.*(%s*).*$", initial), "\\1", after)) else 0L
  spells <- regmatches(after, gregexpr("([A-Z])\\1*", after, perl = TRUE))[[1L]]
  opens <- holds && startsWith(spells[1L], initial)
  emergent <- sq_emergent(after, spells, if (opens) spells[-1L] else spells, if (opens) nchar(spells[1L]) else 0L,
                          initial, states)
  data.frame(initial_state = initial, initial_state_persistence = stayed / q,
             initial_state_proportion = sq_count(after, initial) / nchar(gsub(".", "", after, fixed = TRUE)),
             initial_state_influence_decay = sq_count(opening, initial) / b -
               sq_share(substr(after, ceiling(2 * q / 3), q), initial),
             emergent_state = emergent$state, emergent_state_persistence = emergent$spell,
             emergent_state_proportion = emergent$share)
}

sq_strings <- function(wide) {
  cells <- as.matrix(wide)
  cells[is.na(cells)] <- "."
  sub("\\.+$", "", apply(cells, 1L, paste, collapse = ""))
}

# Random sequences of unequal length made of runs; with `gaps`, a tenth of the positions are missing.
sq_random <- function(seed, gaps) {
  set.seed(seed)
  n <- 40L
  k <- sample(6:16, 1L)
  states <- LETTERS[seq_len(sample(2:5, 1L))]
  cells <- t(vapply(seq_len(n), \(i) {
    rep(sample(states, k, replace = TRUE), sample(1:5, k, replace = TRUE))[seq_len(k)]
  }, character(k)))
  cells[col(cells) > c(k, sample(2:k, n - 1L, replace = TRUE))] <- NA
  if (gaps) cells[sample(length(cells), length(cells) %/% 10L)] <- NA
  # an empty sequence has no index to compare
  stats::setNames(as.data.frame(cells[rowSums(!is.na(cells)) > 0L, ], stringsAsFactors = FALSE), paste0("T", seq_len(k)))
}
sq_documented <- "independent: the definitions of ?sequence_metrics on each sequence written as a string"
sq_stack <- function(tables) do.call(rbind, lapply(seq_along(tables), \(i) {
  cbind(sequence = paste(i, seq_len(nrow(tables[[i]]))), tables[[i]])
}))
sq_states <- function(wide) sort(unique(stats::na.omit(unlist(wide, use.names = FALSE))))

test_that("sequence indices equal codyna on random sequences and on the regulation log", {
  skip_without_reference("codyna")
  # four indices differ and are compared in the next block
  same <- c("valid_n", "valid_proportion", "mean_spell_duration", "max_spell_duration",
            "simpson_diversity", "self_loop_tendency", "transition_rate", "transition_complexity",
            "initial_state_persistence", "initial_state_proportion", "initial_state_influence_decay",
            "cyclic_feedback_strength", "first_state", "last_state", "dominant_state", "dominant_proportion",
            "emergent_state", "emergent_state_persistence", "emergent_state_proportion", "integrative_potential")
  regulation <- extract_sequences(group_regulation_long[group_regulation_long$Actor <= 300L, ], actor = "Actor",
                                  action = "Action", time = "Time")
  regulation <- as.data.frame(regulation)[grep("^T[0-9]+$", names(regulation))]
  tables <- c(lapply(1:25, sq_random, gaps = FALSE), list(regulation))
  favorable <- c(rep("A", 25L), "consensus")
  found <- Map(\(wide, f) sequence_metrics(wide, favorable = f, omega = 2)[same], tables, favorable)
  expected <- Map(\(wide, f) as.data.frame(codyna::sequence_indices(wide, favorable = f, omega = 2))[same],
                  tables, favorable)
  expect_reference(sq_stack(found), sq_stack(expected), reference = "codyna", covers = "sequence_metrics()",
                   quantity = "20 indices, 25 random data sets and group_regulation_long", tolerance = 1e-12,
                   key = "sequence")
})

test_that("four indices differ from codyna, and TraMineR confirms them", {
  skip_without_reference(c("codyna", "TraMineR"))
  wide <- sq_random(3, gaps = FALSE)
  corrected <- c("unique_states", "longitudinal_entropy", "dominant_max_spell", "complexity_index")
  expect_reference(sq_numbered(sequence_metrics(wide)[corrected]),
                   sq_traminer(wide, "A", 1)[c("sequence", corrected)], reference = "TraMineR",
                   covers = "sequence_metrics()", quantity = "the four indices that differ from codyna",
                   tolerance = 1e-12, key = "sequence")
  expect_known_difference(
    sq_numbered(sequence_metrics(wide)[corrected]), sq_numbered(as.data.frame(codyna::sequence_indices(wide))[corrected]),
    reference = "codyna", covers = "sequence_metrics()", quantity = "unique states, entropy, dominant spell, complexity",
    tolerance = 1e-12, key = "sequence", agrees_with = "TraMineR",
    reason = paste("codyna 0.1.0 counts the states of a sequence up to the one that sorts last, present or not,",
                   "normalises the entropy by a number of states that counts NA, divides it by the log of the",
                   "number of states a second time in the complexity index, and repeats the dominant spell of the last",
                   "sequence on every row."))
})

test_that("all indices follow their documented definitions, internal gaps included", {
  found <- expected <- list()
  invisible(lapply(1:30, \(seed) {
    wide <- sq_random(seed, gaps = TRUE)
    omega <- c(0, 1, 2)[seed %% 3L + 1L]
    found[[seed]] <<- sequence_metrics(wide, favorable = "A", omega = omega)
    expected[[seed]] <<- do.call(rbind, lapply(sq_strings(wide), sq_text, states = sq_states(wide), favorable = "A",
                                               omega = omega))
  }))
  expect_identical(names(found[[1L]]), names(expected[[1L]]))
  expect_reference(sq_stack(found), sq_stack(expected), reference = sq_documented, covers = "sequence_metrics()",
                   quantity = "24 indices, 30 random data sets with gaps", tolerance = 1e-12, key = "sequence")
})

test_that("with a burn-in the indices of the initial state follow their documented definitions", {
  compared <- c("initial_state", "initial_state_persistence", "initial_state_proportion",
                "initial_state_influence_decay", "emergent_state", "emergent_state_persistence",
                "emergent_state_proportion")
  # a number of steps, or a share of the length rounded half up (0.3 x 5 = 1.5 is 2 steps), at least one step
  steps_of <- \(burn_in, p) if (burn_in >= 1) burn_in else pmax(1, trunc(round(burn_in * p + 0.5, 9)))
  invisible(lapply(list(1, 2, 3, 5, 0.1, 0.25, 0.3, 0.5), \(burn_in) {
    tables <- lapply(1:20, \(seed) sq_random(100 + seed, gaps = seed %% 2L == 0L))
    found <- lapply(tables, \(wide) sequence_metrics(wide, burn_in = burn_in)[compared])
    expected <- lapply(tables, \(wide) {
      text <- sq_strings(wide)
      do.call(rbind, Map(sq_text_burn_in, text, steps_of(burn_in, nchar(text)), MoreArgs = list(states = sq_states(wide))))
    })
    expect_reference(sq_stack(found), sq_stack(expected), reference = sq_documented, covers = "sequence_metrics()",
                     quantity = sprintf("initial and emergent state, burn_in = %g", burn_in), tolerance = 1e-12,
                     key = "sequence")
  }))
})

test_that("burn_in_for = \"all\" gives TraMineR's indices of the steps after the burn-in", {
  skip_without_reference("TraMineR")
  # the indices of the initial state are those of the block above
  wide <- data_sets$biofam
  after <- wide[-(1:4)]
  shared <- c("valid_n", "unique_states", "mean_spell_duration", "max_spell_duration", "longitudinal_entropy",
              "simpson_diversity", "transition_rate", "last_state", "dominant_state", "dominant_proportion",
              "dominant_max_spell", "integrative_potential", "complexity_index")
  stopifnot("the cut keeps every state" = identical(sq_states(wide), sq_states(after)))
  expect_reference(
    sq_numbered(sequence_metrics(wide, favorable = "0", burn_in = 4, burn_in_for = "all")[shared]),
    sq_traminer(after, "0", 1)[c("sequence", shared)], reference = "TraMineR", covers = "sequence_metrics()",
    quantity = "biofam after a burn-in of 4", tolerance = 1e-12, key = "sequence")
})

test_that("the group comparison gives the F, eta squared and Hedges' g of other packages", {
  skip_without_reference(c("effectsize", "effsize"))
  numeric_indices <- c("transition_rate", "complexity_index", "longitudinal_entropy", "cyclic_feedback_strength")
  net <- build_network(group_regulation_long, actor = "Actor", action = "Action", time = "Time", group = "Course",
                       method = "relative")
  per_sequence <- sequence_metrics(net, meta = TRUE)
  set.seed(1)
  found <- sequence_metrics(net, indices = numeric_indices, iter = 5, format = "wide")
  expected <- do.call(rbind, lapply(numeric_indices, \(m) {
    fit <- stats::aov(per_sequence[[m]] ~ factor(per_sequence$Course))
    data.frame(index = m, statistic = summary(fit)[[1L]][1L, "F value"],
               eta_squared = effectsize::eta_squared(fit, partial = FALSE, verbose = FALSE)$Eta2)
  }))
  expect_reference(as.data.frame(found)[c("index", "statistic", "eta_squared")], expected, reference = "effectsize",
                   covers = "sequence_metrics()", quantity = "F and eta squared between three courses",
                   tolerance = 1e-10, key = "index")
  two <- build_network(group_regulation_long, actor = "Actor", action = "Action", time = "Time", group = "Achiever",
                       method = "relative")
  per_sequence <- sequence_metrics(two, meta = TRUE)
  set.seed(1)
  found <- sequence_metrics(two, indices = numeric_indices, iter = 5, format = "wide")
  expected <- do.call(rbind, lapply(numeric_indices, \(m) {
    y <- split(per_sequence[[m]], per_sequence$Achiever)
    y <- lapply(y, \(v) v[!is.na(v)])
    data.frame(index = m, hedges_g = unname(effsize::cohen.d(y$Low, y$High, hedges.correction = TRUE)$estimate))
  }))
  expect_reference(as.data.frame(found)[c("index", "hedges_g")], expected, reference = "effsize",
                   covers = "sequence_metrics()", quantity = "Hedges' g, low against high achievers",
                   tolerance = 1e-10, key = "index")
})

test_that("the permutation p-value is that of lm() refitted on the same shuffles", {
  skip_without_reference("stats")
  wide <- sq_random(8, gaps = FALSE)
  wide$cond <- rep(c("x", "y", "z", "x"), length.out = nrow(wide))
  measured <- c("transition_rate", "simpson_diversity", "mean_spell_duration")
  values <- sequence_metrics(wide, meta = TRUE, cols = setdiff(names(wide), "cond"))[measured]
  set.seed(4)
  found <- sequence_metrics(wide, group = "cond", indices = measured, iter = 99, format = "wide")
  f_of <- \(labels) vapply(measured, \(m) stats::anova(stats::lm(values[[m]] ~ labels))[1L, "F value"], numeric(1))
  observed <- f_of(wide$cond)
  set.seed(4)
  shuffled <- replicate(99L, f_of(sample(wide$cond)))
  p <- (rowSums(shuffled >= observed * (1 - 1e-9)) + 1) / 100
  expect_reference(as.data.frame(found)[c("index", "p_value", "p_adj")],
                   data.frame(index = measured, p_value = unname(p), p_adj = unname(stats::p.adjust(p, "BH"))),
                   reference = "stats", covers = "sequence_metrics()",
                   quantity = "permutation p and BH correction, three groups", tolerance = 1e-12, key = "index")
})
