# mark_phases(): the phase of every event of a log. Reference: base::cut() of an event's position in its actor's
# sequence into intervals of equal width, and lubridate::floor_date() for days, weeks (from Monday) and months. The
# positions and lengths come from rank() and table() on the raw log, not from the package.

mp_log <- group_regulation_long[group_regulation_long$Actor %in% unique(group_regulation_long$Actor)[1:400], ]
set.seed(5)
mp_log <- mp_log[sample(nrow(mp_log)), ]
mp_position <- stats::ave(as.numeric(mp_log$Time), mp_log$Actor, FUN = \(t) rank(t, ties.method = "first"))
mp_length <- as.vector(table(mp_log$Actor)[as.character(mp_log$Actor)])
mp_cut <- "independent: base R's cut() of each event's position"

test_that("equal parts are the intervals of cut()", {
  invisible(lapply(2:5, \(n) {
    expected <- mapply(\(at, p) as.character(cut(at, seq(0, n) * p / n, labels = FALSE)), mp_position, mp_length)
    expect_reference(mark_phases(mp_log, actor = "Actor", time = "Time", n = n)$phase, unname(expected),
                     reference = mp_cut, covers = "mark_phases()", quantity = sprintf("%d phases", n), tolerance = 0)
  }))
})

test_that("a burn-in takes the first steps or the share of the sequence, and cut() the rest", {
  invisible(lapply(list(1, 3, 0.1, 0.25, 0.3, 0.5), \(burn_in) {
    opening <- if (burn_in >= 1) rep(burn_in, length(mp_length)) else
      pmax(1, trunc(round(burn_in * mp_length + 0.5, 9)))
    expected <- mapply(\(at, p, b) {
      if (at <= b) "burn-in" else as.character(cut(at - b, seq(0, 2) * (p - b) / 2, labels = FALSE))
    }, mp_position, mp_length, opening)
    expect_reference(mark_phases(mp_log, actor = "Actor", time = "Time", n = 2, burn_in = burn_in)$phase,
                     unname(expected), reference = mp_cut, covers = "mark_phases()",
                     quantity = sprintf("burn_in = %g, then two phases", burn_in), tolerance = 0)
  }))
})

test_that("calendar periods are lubridate::floor_date()", {
  skip_without_reference("lubridate")
  # every day of three years, the turns of the years included, at hours near midnight
  days <- seq(as.Date("2023-12-20"), as.Date("2026-12-31"), by = "day")
  stamps <- as.POSIXct(paste(days, rep(c("00:10:00", "12:00:00", "23:50:00"), length.out = length(days))),
                       tz = "Europe/Helsinki")
  logs <- list(Date = days, POSIXct = stamps, text = format(days))
  invisible(lapply(names(logs), \(kind) {
    log <- data.frame(when = logs[[kind]], action = "A")
    invisible(lapply(c("day", "week", "month"), \(period) {
      expected <- format(lubridate::floor_date(if (kind == "text") days else logs[[kind]], period, week_start = 1),
                         "%Y-%m-%d")
      expect_reference(mark_phases(log, time = "when", period = period)$phase, expected, reference = "lubridate",
                       covers = "mark_phases()", quantity = sprintf("%s of a %s column", period, kind), tolerance = 0)
    }))
  }))
})
