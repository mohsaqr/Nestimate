test_that("mark_phases splits each actor's events into consecutive phases", {
  log <- data.frame(who = c("a", "a", "a", "a", "a", "b", "b", "b"),
                    t = c(5, 1, 3, 2, 4, 2, 1, 3),
                    act = c("e", "a", "c", "b", "d", "y", "x", "z"),
                    stringsAsFactors = FALSE)
  out <- mark_phases(log, actor = "who", time = "t", n = 2,
                     labels = c("early", "late"))
  # rows and columns unchanged, one column added
  expect_identical(out[, names(log)], log)
  expect_identical(names(out), c(names(log), "phase"))
  # by hand: actor a has 5 events (times 1..5): ceiling(k * 2 / 5) gives
  # 1, 1, 2, 2, 2; actor b has 3 (times 1..3): 1, 2, 2
  expect_identical(out$phase[order(out$who, out$t)],
                   c("early", "early", "late", "late", "late",
                     "early", "late", "late"))
})

test_that("mark_phases gives each actor phases that differ by at most one event", {
  log <- data.frame(who = rep(c("a", "b", "c"), times = c(7, 10, 4)),
                    t = c(7:1, 1:10, c(2, 4, 1, 3)),
                    stringsAsFactors = FALSE)
  out <- mark_phases(log, actor = "who", time = "t", n = 3)
  sizes <- table(out$who, out$phase)
  expect_true(all(apply(sizes, 1, \(r) max(r) - min(r)) <= 1))
  # invariant: within an actor, phases never go back in time order
  ordered <- out[order(out$who, out$t), ]
  steps <- tapply(as.integer(ordered$phase), ordered$who, \(p) all(diff(p) >= 0))
  expect_true(all(steps))
})

test_that("mark_phases without time keeps the row order and labels by number", {
  log <- data.frame(act = letters[1:4], stringsAsFactors = FALSE)
  out <- mark_phases(log)
  expect_identical(out$phase, c("1", "1", "2", "2"))
})

test_that("mark_phases refuses bad input with classed errors", {
  log <- data.frame(who = c("a", "a"), t = c(1, 2), phase = c("x", "y"),
                    stringsAsFactors = FALSE)
  expect_error(mark_phases(log, actor = "who"), class = "nestimate_bad_input")
  expect_error(mark_phases(log, actor = "nope", name = "p"),
               class = "nestimate_bad_input")
  expect_error(mark_phases(log, n = 1, name = "p"), class = "nestimate_bad_input")
  expect_error(mark_phases(log, n = 2, labels = c("x", "x"), name = "p"),
               class = "nestimate_bad_input")
  bad_time <- data.frame(t = c("1", "2"), stringsAsFactors = FALSE)
  expect_error(mark_phases(bad_time, time = "t"), class = "nestimate_bad_input")
  na_actor <- data.frame(who = c("a", NA), stringsAsFactors = FALSE)
  expect_error(mark_phases(na_actor, actor = "who"), class = "nestimate_bad_input")
})

test_that("mark_phases reproduces the first-half / second-half split", {
  # the split the sequence-comparison vignette used to build by hand
  dat <- human_long[order(human_long$session_id, human_long$order_in_session), ]
  n_per <- ave(dat$order_in_session, dat$session_id, FUN = length)
  pos <- ave(dat$order_in_session, dat$session_id, FUN = seq_along)
  by_hand <- ifelse(pos <= n_per %/% 2, "early", "late")
  out <- mark_phases(dat, actor = "session_id", time = "order_in_session",
                     labels = c("early", "late"))
  expect_identical(out$phase, by_hand)
})

test_that("burn_in sets the opening events apart and divides the rest", {
  log <- data.frame(who = rep(c("a", "b", "c"), times = c(10, 4, 1)),
                    t = c(1:10, 1:4, 1), stringsAsFactors = FALSE)
  # by hand: 0.3 of 10 = 3 events, the other 7 in halves (3 and 4);
  # 0.3 of 4 = 1.2 -> 1, the other 3 in halves (1 and 2); one event -> burn-in
  out <- mark_phases(log, actor = "who", time = "t", burn_in = 0.3)
  expect_identical(out$phase,
                   c(rep(c("burn-in", "1", "2"), times = c(3, 3, 4)),
                     rep(c("burn-in", "1", "2"), times = c(1, 1, 2)),
                     "burn-in"))
  rest <- mark_phases(log, actor = "who", time = "t", burn_in = 3, n = 1,
                      labels = "rest")
  expect_identical(rest$phase,
                   c(rep("burn-in", 3), rep("rest", 7), rep("burn-in", 3),
                     "rest", "burn-in"))
  expect_error(mark_phases(log, burn_in = 3, labels = c("burn-in", "x")),
               class = "nestimate_bad_input")
  expect_error(mark_phases(log, burn_in = 1.5), class = "nestimate_bad_input")
})

test_that("period labels events with their calendar day, week or month", {
  # 2026-03-02 is a Monday
  days <- c("2026-03-01", "2026-03-02", "2026-03-08", "2026-03-09")
  log <- data.frame(d = days, stringsAsFactors = FALSE)
  week <- c("2026-02-23", "2026-03-02", "2026-03-02", "2026-03-09")
  expect_identical(mark_phases(log, time = "d", period = "week")$phase, week)
  expect_identical(mark_phases(log, time = "d", period = "day")$phase, days)
  expect_identical(mark_phases(log, time = "d", period = "month")$phase,
                   rep("2026-03-01", 4))
  dated <- data.frame(d = as.Date(days))
  expect_identical(
    mark_phases(dated, time = "d", period = "week", burn_in = 1)$phase,
    c("burn-in", week[-1L]))
  expect_error(mark_phases(log, period = "week"), class = "nestimate_bad_input")
  expect_error(mark_phases(log, time = "d", period = "week", n = 3),
               class = "nestimate_bad_input")
  expect_error(mark_phases(data.frame(d = 1:3), time = "d", period = "week"),
               class = "nestimate_bad_input")
})

test_that("mark_phases refuses a wide table instead of splitting the people", {
  wide <- data.frame(id = 1:4, T1 = c("A", "B", "A", "B"),
                     T2 = c("B", "B", "A", "A"), stringsAsFactors = FALSE)
  expect_error(mark_phases(wide), "wide_to_long", class = "nestimate_bad_input")
  expect_error(mark_phases(wide, actor = "id"), "wide_to_long",
               class = "nestimate_bad_input")
  # an event log with numbered columns is not one
  log <- cbind(wide, who = c(1, 1, 2, 2))
  expect_identical(mark_phases(log, actor = "who")$phase, c("1", "2", "1", "2"))
})

test_that("a calendar period follows the clock of the timestamps", {
  # 22:30 on Sunday in UTC, already Monday in Helsinki
  d <- data.frame(t = as.POSIXct("2026-03-02 00:30:00",
                                 tz = "Europe/Helsinki"))
  expect_identical(as.character(mark_phases(d, time = "t",
                                            period = "week")$phase),
                   "2026-03-02")
})
