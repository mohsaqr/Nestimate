# Skipped on CRAN to keep the check under its time limit; runs locally and in CI.
testthat::skip_on_cran()

# Tests for plot_state_frequencies() and mosaic_plot() of a data frame
# Validates: ggplot return shape, layer count, palette correctness across
# all four supported classes (netobject, netobject_group, mcml, htna)
# and both styles (marimekko grouped/faceted, bars).

library(testthat)
suppressMessages(library(ggplot2))


# ---------------------------------------------------------------------------
# mosaic_plot() of a tidy data frame
# ---------------------------------------------------------------------------

test_that("mosaic_plot of a data frame returns coherent rectangle geometry", {
  df <- data.frame(
    group = rep(c("A", "B", "C"), each = 3),
    state = rep(c("s1", "s2", "s3"), 3),
    count = c(10, 5, 2,  7, 8, 3,  4, 6, 12)
  )
  p <- mosaic_plot(df, x_var = "group", y_var = "state", weight = "count")
  expect_s3_class(p, "ggplot")
  expect_gte(length(p$layers), 1L)

  rd <- p$data
  # Widths span [0, 1]
  expect_equal(min(rd$xmin), 0, tolerance = 1e-12)
  expect_equal(max(rd$xmax), 1, tolerance = 1e-12)
  # Heights per column reach 1
  agg <- aggregate(rd$ymax, by = list(rd$x_level), FUN = max)
  expect_true(all(abs(agg$x - 1) < 1e-12))
})

test_that("mosaic_plot of a data frame errors on missing columns", {
  df <- data.frame(a = 1:3, b = letters[1:3])
  expect_error(mosaic_plot(df, x_var = "a", y_var = "missing", weight = "b"),
               "missing columns")
})

test_that("mosaic_plot of a data frame errors when total weight is zero", {
  df <- data.frame(g = c("A", "B"), s = c("x", "y"), w = c(0, 0))
  expect_error(mosaic_plot(df, x_var = "g", y_var = "s", weight = "w"),
               "total weight is zero")
})


# ---------------------------------------------------------------------------
# plot_state_frequencies on netobject
# ---------------------------------------------------------------------------

test_that("plot_state_frequencies works on netobject (wide trajectories)", {
  data(trajectories, package = "Nestimate")
  nw <- build_network(as.data.frame(trajectories),
                      method = "relative", format = "wide")
  expect_s3_class(nw, "netobject")

  p_marimekko <- plot_state_frequencies(nw, style = "marimekko")
  expect_s3_class(p_marimekko, "state_freq")
  expect_s3_class(p_marimekko$plot, "ggplot")

  p_bars <- plot_state_frequencies(nw, style = "bars")
  expect_s3_class(p_bars, "state_freq")
  expect_s3_class(p_bars$plot, "ggplot")
})


# ---------------------------------------------------------------------------
# plot_state_frequencies on netobject_group
# ---------------------------------------------------------------------------

test_that("plot_state_frequencies works on netobject_group", {
  data(group_regulation_long, package = "Nestimate")
  nw_g <- build_network(group_regulation_long,
                        method = "relative", format = "long",
                        actor = "Actor", action = "Action",
                        order = "Time", group = "Course")
  expect_s3_class(nw_g, "netobject_group")
  expect_equal(length(nw_g), 3L)  # 3 courses

  p_marimekko <- plot_state_frequencies(nw_g, style = "marimekko")
  expect_s3_class(p_marimekko, "state_freq")
  expect_s3_class(p_marimekko$plot, "ggplot")

  p_bars <- plot_state_frequencies(nw_g, style = "bars")
  expect_s3_class(p_bars, "state_freq")
  expect_s3_class(p_bars$plot, "ggplot")
})

test_that("plot_state_frequencies uses MMM network member data", {
  data <- data.frame(
    V1 = c(rep("A", 20), rep("C", 20)),
    V2 = c(rep("A", 20), rep("C", 20)),
    V3 = c(rep("B", 20), rep("D", 20)),
    V4 = c(rep("B", 20), rep("D", 20)),
    stringsAsFactors = FALSE
  )
  grp <- cluster_network(data, k = 2, cluster_by = "mmm",
                         n_starts = 5, max_iter = 50, seed = 1)
  cl <- attr(grp, "clustering")
  sizes <- tabulate(cl$assignments, nbins = cl$k)

  expect_equal(unname(vapply(grp, function(x) nrow(x$data), integer(1L))),
               sizes)
  expect_false(identical(grp[[1L]]$data, grp[[2L]]$data))

  res <- plot_state_frequencies(grp, style = "bars")
  totals <- aggregate(count ~ group, as.data.frame(res), sum)
  expect_equal(sort(totals$count), sort(as.integer(sizes) * ncol(data)))
  expect_equal(sum(totals$count), length(cl$assignments) * ncol(data))
})


# ---------------------------------------------------------------------------
# plot_state_frequencies on mcml
# ---------------------------------------------------------------------------

test_that("plot_state_frequencies works on mcml", {
  data(trajectories, package = "Nestimate")
  trj <- as.data.frame(trajectories)
  states <- unique(unlist(trj))
  states <- states[!is.na(states)]
  clusters <- setNames(c("A", "A", "B"), states)

  mc <- build_mcml(trj, clusters = clusters)
  expect_s3_class(mc, "mcml")

  # Default for mcml is legend = "per_facet" -> gtable output.
  skip_if_not_installed("gridExtra")
  p_default <- plot_state_frequencies(mc)
  expect_s3_class(p_default, "state_freq")
  expect_true(inherits(p_default$plot, "gtable") ||
              inherits(p_default$plot, "ggplot"))

  # Explicit single-legend bottom -> ggplot.
  p_single <- plot_state_frequencies(mc, legend = "bottom")
  expect_s3_class(p_single$plot, "ggplot")

  p_macro <- plot_state_frequencies(mc, include_macro = TRUE,
                                    legend = "bottom")
  expect_s3_class(p_macro$plot, "ggplot")
  expect_true("macro" %in% as.character(p_macro$table$group))

  p_bars <- plot_state_frequencies(mc, style = "bars")
  expect_s3_class(p_bars$plot, "ggplot")
})

test_that("state_distribution.mcml matches direct within-cluster data counts", {
  seq_df <- data.frame(
    t1 = c("a1", "a2", "b1", "b2"),
    t2 = c("a2", "a1", "b2", "b1"),
    t3 = c("a1", "a1", "b1", "b2"),
    stringsAsFactors = FALSE
  )
  clusters <- list(A = c("a1", "a2"), B = c("b1", "b2"))
  mc <- build_mcml(seq_df, clusters, type = "raw")

  sd <- state_distribution(mc)
  direct <- do.call(rbind, lapply(names(mc$clusters), function(cn) {
    vals <- unlist(mc$clusters[[cn]]$data, use.names = FALSE)
    vals <- vals[!is.na(vals)]
    tab <- table(vals)
    data.frame(group = cn, state = names(tab),
               count = as.integer(tab), stringsAsFactors = FALSE)
  }))
  merged <- merge(sd[, c("group", "state", "count")], direct,
                  by = c("group", "state"), all = TRUE)

  expect_identical(merged$count.x, merged$count.y)
  expect_equal(sum(sd$count), sum(direct$count))
})

test_that("mcml frequency methods reject unsupported dots", {
  seq_df <- data.frame(
    t1 = c("a1", "a2", "b1", "b2"),
    t2 = c("a2", "a1", "b2", "b1"),
    t3 = c("a1", "a1", "b1", "b2"),
    stringsAsFactors = FALSE
  )
  clusters <- list(A = c("a1", "a2"), B = c("b1", "b2"))
  mc <- build_mcml(seq_df, clusters, type = "raw")

  expect_error(state_distribution(mc, typo_arg = TRUE),
               "unsupported argument: typo_arg")
  expect_error(plot_state_frequencies(mc, typo_arg = TRUE, legend = "bottom"),
               "unsupported argument: typo_arg")
})


# ---------------------------------------------------------------------------
# plot_state_frequencies on htna
# ---------------------------------------------------------------------------
# The end-to-end check against a real object from the htna package lives in
# local_testing_and_equivalence/test-equiv-htna-plot.R: htna Imports Nestimate,
# so Suggesting it here would create a dependency cycle and an "Unstated
# dependencies in 'tests'" WARN. The htna-shaped S3 contract is covered without
# that dependency in test-contract-htna.R.


# ---------------------------------------------------------------------------
# Defaults and error paths
# ---------------------------------------------------------------------------

test_that("plot_state_frequencies.default errors with informative message", {
  expect_error(plot_state_frequencies(list(foo = 1)),
               "no method for class")
})

test_that("plot_state_frequencies respects custom colors", {
  data(trajectories, package = "Nestimate")
  nw <- build_network(as.data.frame(trajectories),
                      method = "relative", format = "wide")
  custom <- c("#000000", "#FFFFFF", "#FF0000", "#00FF00", "#0000FF")
  p <- plot_state_frequencies(nw, state_colors = custom)
  expect_s3_class(p$plot, "ggplot")
})

test_that("sort_states ordering changes state factor levels", {
  data(trajectories, package = "Nestimate")
  nw <- build_network(as.data.frame(trajectories),
                      method = "relative", format = "wide")
  p_freq  <- plot_state_frequencies(nw, sort_states = "frequency")
  p_alpha <- plot_state_frequencies(nw, sort_states = "alpha")
  expect_s3_class(p_freq$plot, "ggplot")
  expect_s3_class(p_alpha$plot, "ggplot")
})


# ---------------------------------------------------------------------------
# state_freq class: $table shape, print, plot, as.data.frame round-trip
# ---------------------------------------------------------------------------

test_that("state_distribution returns the documented column shape", {
  data(trajectories, package = "Nestimate")
  nw <- build_network(as.data.frame(trajectories),
                      method = "relative", format = "wide")
  d <- state_distribution(nw)
  expect_s3_class(d, "data.frame")
  expect_named(d, c("group", "state", "count", "proportion"))
  expect_type(d$count, "integer")
  expect_type(d$proportion, "double")
})

test_that("plot_state_frequencies returns a state_freq with table + plot", {
  data(trajectories, package = "Nestimate")
  nw <- build_network(as.data.frame(trajectories),
                      method = "relative", format = "wide")
  res <- plot_state_frequencies(nw, style = "bars")
  expect_named(res, c("plot", "table", "style", "metric", "source_class"))
  expect_s3_class(res, "state_freq")
  expect_s3_class(res$plot, "ggplot")
  expect_s3_class(res$table, "data.frame")
  expect_identical(res$style, "bars")
  expect_identical(res$source_class, "netobject")
})

test_that("as.data.frame.state_freq round-trips to the table", {
  data(trajectories, package = "Nestimate")
  nw <- build_network(as.data.frame(trajectories),
                      method = "relative", format = "wide")
  res <- plot_state_frequencies(nw)
  expect_identical(as.data.frame(res), res$table)
})

test_that("print.state_freq writes the canonical header", {
  data(trajectories, package = "Nestimate")
  nw <- build_network(as.data.frame(trajectories),
                      method = "relative", format = "wide")
  res <- plot_state_frequencies(nw)
  out <- capture.output(print(res))
  expect_true(any(grepl("State frequencies", out, fixed = TRUE)))
  expect_true(any(grepl("Per-group totals", out, fixed = TRUE)))
  expect_true(any(grepl("Per-state proportions", out, fixed = TRUE)))
})

test_that("knit_print.state_freq does not explode a gtable/facet_list into text", {
  skip_if_not_installed("knitr")
  skip_if_not_installed("gridExtra")
  fit <- build_mcml(
    group_regulation_long,
    clusters = list(Cognitive  = c("discuss", "synthesis", "consensus", "cohesion"),
                    Regulation = c("plan", "monitor", "adapt", "coregulate"),
                    Affective  = "emotion"),
    actor = "Actor", action = "Action", time = "Time", type = "tna")

  pdf(NULL); on.exit(dev.off(), add = TRUE)

  # per_facet -> gtable; the old code unlisted the grob tree into thousands
  # of lines. The textual asis payload must stay small (the plot is drawn,
  # not dumped).
  pf <- plot_state_frequencies(fit, legend = "per_facet")
  expect_true(inherits(pf$plot, "gtable"))
  out_pf <- as.character(Nestimate:::knit_print.state_freq(pf))
  expect_lt(sum(nchar(out_pf)), 5000L)

  # include_macro -> nestimate_facet_list; must also render, not error.
  fl <- plot_state_frequencies(fit, include_macro = TRUE, legend = "per_facet")
  expect_true(inherits(fl$plot, "nestimate_facet_list"))
  expect_no_error(Nestimate:::knit_print.state_freq(fl))
})

test_that("a grouped network is one thin stacked bar per group by default", {
  wide <- data.frame(T1 = c("a", "b", "a", "b"), T2 = c("a", "a", "b", "b"),
                     T3 = c("a", "b", "b", "b"), T4 = c("b", "b", "b", "b"),
                     g = c("y", "y", "x", "x"))
  net <- build_network(wide, method = "relative", group = "g")
  res <- plot_state_frequencies(net)
  expect_identical(res$style, "stacked")
  bars <- ggplot2::ggplot_build(res$plot)$data[[1L]]
  # by hand: y has aaab + babb = 4 of 8 "a"; x has abbb + bbbb = 1 of 8
  shares <- res$table$proportion[res$table$state == "a"]
  expect_equal(shares[match(c("y", "x"), res$table$group[res$table$state == "a"])],
               c(4 / 8, 1 / 8))
  # every bar runs from 0 to 1, and the panel keeps its proportions
  expect_equal(as.numeric(tapply(bars$xmax - bars$xmin, bars$y, sum)), c(1, 1))
  expect_equal(res$plot$theme$aspect.ratio, 0.13)
  # the states are in one order: the same state opens every bar
  expect_length(unique(bars$fill[bars$xmin == 0]), 1L)
})

test_that("every label of the stacked bars sits on its own segment", {
  # nine states, whose labels need both inks
  net <- build_network(group_regulation_long, method = "relative",
                       actor = "Actor", action = "Action", time = "Time",
                       group = "Course")
  res <- plot_state_frequencies(net)
  built <- ggplot2::ggplot_build(res$plot)$data
  bars <- built[[1L]][order(built[[1L]]$y, built[[1L]]$xmin), ]
  text <- built[[2L]][order(built[[2L]]$y, built[[2L]]$x), ]
  expect_gt(length(unique(text$colour)), 1L)
  expect_equal(text$x, (bars$xmin + bars$xmax) / 2)
  shown <- text$label != ""
  expect_identical(text$label[shown],
                   sprintf("%.1f%%", 100 * (bars$xmax - bars$xmin))[shown])
})
