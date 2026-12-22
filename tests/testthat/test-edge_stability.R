abab <- function(n = 30L) {
  as.data.frame(matrix(rep(c("A", "B", "A", "B"), n), n, 4L, byrow = TRUE,
                       dimnames = list(NULL, paste0("T", 1:4))))
}

regulation <- function(method = "relative") {
  build_network(group_regulation_long, method = method, actor = "Actor",
                action = "Action", time = "Time")
}

# the lower multiplier is 0.51 + 0.44 * N / (N + 4400)
adaptive_range <- function(net) {
  n <- sum(net$frequency_matrix)
  lower <- 0.51 + 0.44 * n / (n + 4400)
  c(lower, 2 - lower)
}

test_that("the adaptive range follows the curve of the transitions", {
  net <- regulation()
  boot <- bootstrap_network(net, iter = 20, seed = 1,
                            consistency_range = "adaptive")
  expect_equal(as.vector(boot$consistency_range), adaptive_range(net))
  expect_true(isTRUE(attr(boot$consistency_range, "adaptive")))
  cert <- bayes_certainty(net, consistency_range = "adaptive")
  expect_equal(as.vector(cert$consistency_range), adaptive_range(net))

  # by hand: 90 transitions, 0.51 + 0.44 * 90 / 4490 = 0.5188196
  small <- bayes_certainty(build_network(abab(), method = "relative"),
                           consistency_range = "adaptive")
  expect_equal(as.vector(small$consistency_range), c(0.5188196, 1.4811804),
               tolerance = 1e-7)
})

test_that("the adaptive range gives the decisions of the same numeric range", {
  net <- regulation()
  adaptive <- bootstrap_network(net, iter = 50, seed = 3,
                                consistency_range = "adaptive")
  numeric <- suppressMessages(bootstrap_network(
    net, iter = 50, seed = 3, consistency_range = adaptive_range(net)))
  expect_identical(summary(adaptive)$sig, summary(numeric)$sig)
  expect_equal(summary(bayes_certainty(net, consistency_range = "adaptive"))$sig,
               summary(bayes_certainty(net, consistency_range = adaptive_range(net)))$sig)
})

test_that("a numeric range wider than the adaptive one is said to be so", {
  net <- regulation()
  expect_message(bootstrap_network(net, iter = 20, seed = 1),
                 class = "nestimate_adaptive_recommended")
  expect_no_message(bootstrap_network(net, iter = 20, seed = 1,
                                      consistency_range = "adaptive"),
                    class = "nestimate_adaptive_recommended")
  expect_no_message(bootstrap_network(net, iter = 20, seed = 1,
                                      consistency_range = c(0.99, 1.01)),
                    class = "nestimate_adaptive_recommended")
  # a small dataset: the adaptive range, 0.52-1.48, is the wider one
  expect_no_message(bootstrap_network(build_network(abab(), method = "relative"),
                                      iter = 20, seed = 1),
                    class = "nestimate_adaptive_recommended")
})

test_that("permutation_edges() warns that it is not a test on its own", {
  net <- build_network(abab(), method = "relative")
  expect_warning(permutation_edges(net, iter = 20, seed = 1),
                 class = "nestimate_permutation_alone")
})

test_that("permutation_edges() reproduces a count worked by hand", {
  # A B A B has two A and two B. Its six orders hold A->B 1, 2, 1, 1, 1, 0
  # times, so the expected count is 1 per sequence and the lift of the
  # observed 2 is 2. B->A is seen once and expected once.
  net <- build_network(abab(), method = "frequency")
  res <- suppressWarnings(permutation_edges(net, iter = 2000, seed = 1))
  s <- summary(res)
  ab <- s[s$from == "A" & s$to == "B", ]
  ba <- s[s$from == "B" & s$to == "A", ]
  expect_equal(ab$count, 60)
  expect_equal(ab$expected, 30, tolerance = 0.02)
  expect_equal(ab$lift, 2, tolerance = 0.02)
  expect_true(ab$sig)
  expect_equal(ba$count, 30)
  expect_equal(ba$expected, 30, tolerance = 0.02)
  expect_false(ba$sig)
  expect_equal(res$n_transitions, 90)
  expect_equal(res$n_sequences, 30)
})

test_that("permutation_edges() is reproducible and leaves the random stream", {
  net <- regulation()
  set.seed(9); before <- runif(1)
  set.seed(9)
  a <- suppressWarnings(permutation_edges(net, iter = 20, seed = 4))
  after <- runif(1)
  b <- suppressWarnings(permutation_edges(net, iter = 20, seed = 4))
  expect_identical(summary(a), summary(b))
  expect_identical(before, after)
  expect_equal(a$counts, net$frequency_matrix[rownames(a$counts), colnames(a$counts)],
               ignore_attr = TRUE)
  expect_equal(summary(a)$p_value >= 1 / 21, rep(TRUE, nrow(summary(a))))
})

test_that("permutation_edges() refuses what it cannot test", {
  two <- as.data.frame(matrix(c("A", "B", "B", "A", "A", "A"), 3L, 2L,
                              byrow = TRUE, dimnames = list(NULL, c("T1", "T2"))))
  expect_error(suppressWarnings(permutation_edges(
    build_network(two, method = "relative"))), class = "nestimate_bad_input")
  expect_error(suppressWarnings(permutation_edges(regulation("attention"))),
               class = "nestimate_bad_input")
  expect_error(suppressWarnings(permutation_edges(
    build_network(abab(), method = "relative", start = TRUE))),
    class = "nestimate_bad_input")
})

test_that("check_model() counts each test's vote separately", {
  net <- regulation()
  res <- suppressMessages(check_model(net, iter = 30, seed = 2))
  s <- summary(res)
  expect_named(s, c("from", "to", "weight", "bootstrap", "certainty",
                    "permutation", "votes", "tests", "stable"))
  expect_identical(s$votes, as.integer(s$bootstrap + s$certainty + s$permutation))
  expect_true(all(s$tests == 3L))
  expect_identical(s$stable, s$votes >= 2L)
  expect_equal(unname(res$kept),
               c(sum(s$bootstrap), sum(s$certainty), sum(s$permutation)))
  expect_named(res$kept, c("bootstrap", "certainty", "permutation"))
  expect_equal(sum(res$votes), nrow(s))
  expect_equal(as.integer(res$votes[["3"]]), sum(s$votes == 3L))

  boot <- suppressMessages(bootstrap_network(net, iter = 30, seed = 2))
  bs <- summary(boot)
  expect_identical(s$bootstrap,
                   bs$sig[match(paste(s$from, s$to), paste(bs$from, bs$to))])
  cs <- summary(bayes_certainty(net))
  expect_identical(s$certainty,
                   cs$sig[match(paste(s$from, s$to), paste(cs$from, cs$to))])
  expect_output(print(res), "Edges supported by each method")
  expect_s3_class(plot(res, type = "heatmap"), "ggplot")
  expect_error(plot(res, tests = "lift"), class = "nestimate_bad_input")
})

test_that("plot() draws the edges kept by the named tests", {
  skip_on_cran()
  skip_if_not_installed("cograph")
  res <- suppressMessages(check_model(regulation(), iter = 30, seed = 2))
  s <- summary(res)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  one <- plot(res, tests = "bootstrap")
  expect_equal(sum(one$weights != 0), sum(s$bootstrap))
  expect_equal(plot(res, tests = 1)$weights, one$weights)
  two <- plot(res, tests = 2)
  expect_equal(sum(two$weights != 0), sum(s$bootstrap & s$certainty))
  expect_equal(plot(res, tests = c("bootstrap", "certainty"))$weights, two$weights)
  expect_equal(sum(plot(res, tests = 3)$weights != 0), sum(s$votes == 3L))
  expect_equal(sum(plot(res)$weights != 0), sum(s$votes > 0L))
  expect_error(plot(res, tests = 4), class = "nestimate_bad_input")
  # the renderer hides the weakest edges, so the count is compared, not pinned
  expect_gt(sum(plot(res, tests = 3, nonsig = TRUE)$weights != 0), sum(s$votes == 3L))
  expect_equal(plot(res, nonsig = TRUE)$weights,
               plot(res, tests = 3, nonsig = TRUE)$weights)
})

test_that("the legend names only the groups that are drawn", {
  skip_on_cran()
  skip_if_not_installed("cograph")
  res <- suppressMessages(check_model(regulation(), iter = 30, seed = 2))
  s <- summary(res)
  shown <- NULL
  local_mocked_bindings(
    legend = function(..., legend) shown <<- legend, .package = "graphics")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  all_three <- sprintf("All three methods (%d)", sum(s$votes == 3L))
  plot(res, tests = 3)
  expect_identical(shown, all_three)
  plot(res, tests = 1)
  expect_identical(shown, sprintf("Bootstrap (%d)", sum(s$bootstrap)))
  plot(res, tests = 2)
  expect_identical(shown, sprintf("Bootstrap + certainty (%d)",
                                  sum(s$bootstrap & s$certainty)))
  plot(res, tests = c("certainty", "permutation"))
  expect_identical(shown, sprintf("Certainty + permutation (%d)",
                                  sum(s$certainty & s$permutation)))
  plot(res)
  # in the comparison every edge is counted once
  expect_equal(sum(as.integer(sub(".*\\((\\d+)\\)$", "\\1", shown))),
               sum(s$votes > 0L))
  expect_true(sprintf("Two methods (%d)", sum(s$votes == 2L)) %in% shown)
  # orange is for the edges only the permutation keeps
  narrow <- check_model(regulation(), iter = 100, seed = 2,
                        consistency_range = "adaptive")
  s <- summary(narrow)
  grid <- plot(narrow, type = "heatmap")
  alone <- s$permutation & s$votes == 1L
  expect_true(any(alone))
  expect_identical(grid$data$group == "Permutation only", alone)
  expect_identical(grid$data$group == "Certainty only", s$certainty & s$votes == 1L)
  expect_identical(grid$data$group == "Bootstrap only", s$bootstrap & s$votes == 1L)
  expect_identical(grid$data$group == "Two methods", s$votes == 2L)
})

test_that("the view of chosen tests has one solid colour", {
  skip_on_cran()
  skip_if_not_installed("cograph")
  res <- suppressMessages(check_model(regulation(), iter = 30, seed = 2))
  colours <- NULL
  local_mocked_bindings(
    legend = function(..., col) colours <<- col, .package = "graphics")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  drawn <- function(tests) {
    plot(res, tests = tests)
    colours
  }
  expect_identical(drawn("bootstrap"), "#1F3A93")
  expect_identical(drawn("certainty"), "#1F3A93")
  expect_identical(drawn(c("bootstrap", "certainty")), "#1F3A93")
  expect_identical(drawn("permutation"), "#E69F00")
  expect_identical(drawn(3), "#1F3A93")
})

test_that("check_model() has two tests for a frequency network", {
  res <- suppressMessages(check_model(regulation("frequency"), iter = 30,
                                         seed = 2))
  s <- summary(res)
  expect_true(all(is.na(s$certainty)))
  expect_true(all(s$tests == 2L))
  expect_identical(s$votes, as.integer(s$bootstrap + s$permutation))
  expect_identical(s$stable, s$votes == 2L)
  expect_null(res$certainty)
  expect_named(res$kept, c("bootstrap", "permutation"))
})

test_that("check_model() passes the adaptive range to both tests", {
  net <- regulation()
  res <- check_model(net, iter = 30, seed = 2, consistency_range = "adaptive")
  expect_equal(as.vector(res$consistency_range), adaptive_range(net))
  expect_equal(as.vector(res$certainty$consistency_range), adaptive_range(net))
  expect_output(print(res), "adaptive")
})
