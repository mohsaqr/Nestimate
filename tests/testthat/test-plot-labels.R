testthat::skip_on_cran()

test_that("the pyramid's axis counts from the edge of the centre gap", {
  early <- data.frame(T1 = rep(c("a", "b"), 10), T2 = rep(c("b", "a"), 10),
                      T3 = rep(c("a", "a"), 10), T4 = rep(c("b", "c"), 10))
  late <- data.frame(T1 = rep(c("a", "c"), 10), T2 = rep(c("c", "b"), 10),
                     T3 = rep(c("a", "b"), 10), T4 = rep(c("c", "c"), 10))
  d <- rbind(early, late)
  d$phase <- rep(c("early", "late"), each = 20)
  net <- build_network(d, method = "relative", group = "phase")
  for (test in c("none", "permutation")) {
    res <- sequence_compare(net, sub = 2L, min_freq = 1L, test = test,
                            iter = 20L)
    grDevices::pdf(NULL)
    p <- plot(res, style = "pyramid")
    grDevices::dev.off()
    bars <- p$layers[[1L]]$data
    scale <- p$scales$get_scales("x")
    value <- as.numeric(scale$labels)
    gap <- min(bars$xmin[bars$side == "right"])
    # a tick stands where a bar of its value ends
    right <- scale$breaks > 0
    expect_equal(scale$breaks[right], value[right] + gap)
    expect_equal(scale$breaks[!right], -value[!right] - gap)
    expect_gt(sum(right), 1L)
    expect_gt(sum(!right), 1L)
  }
})

test_that("a p-value under 0.001 is never written as 0.000", {
  expect_identical(.mc_p_text(c(0.0001, 0.001, 0.0494, NA)),
                   c("p < 0.001", "p = 0.001", "p = 0.049", "p = -"))
  expect_identical(.mc_p_text(0, "p_bayes"), "p_bayes < 0.001")
})

test_that("the entropy trend takes yellow only when nothing else is left", {
  log <- data.frame(id = rep(1:20, each = 20), t = rep(1:20, 20),
                    s = rep(c("a", "b", "c", "a", "c"), 80))
  net <- build_network(log, method = "relative", actor = "id", action = "s",
                       time = "t")
  p <- plot(entropy_trajectory(net, window = 40, step = 10), iter = 0)
  drawn <- unlist(lapply(ggplot2::ggplot_build(p)$data, `[[`, "colour"))
  expect_false("#F0E442" %in% drawn)
  expect_true("#0072B2" %in% drawn)
})

test_that("a missing ICC names one sequence per actor in each network", {
  # every actor has one sequence in each phase, so two in all
  set.seed(1)
  d <- data.frame(id = rep(1:15, 2), phase = rep(c("early", "late"), each = 15),
                  matrix(sample(c("a", "b", "c"), 180, replace = TRUE), 30,
                         dimnames = list(NULL, paste0("T", 1:6))))
  nets <- build_network(d, method = "relative", group = "phase",
                        metadata_cols = "id")
  res <- permutation(nets, actor = "id", iter = 19L, seed = 1)[[1L]]
  out <- paste(capture.output(print(res)), collapse = " ")
  expect_match(out, "two or more sequences in one network")
})

test_that("a bayes_compare() plot keeps the three decimals its labels print", {
  skip_if_not_installed("cograph")
  set.seed(1)
  d <- data.frame(g = rep(c("x", "y"), each = 60),
                  matrix(sample(c("a", "b"), 720, replace = TRUE), 120,
                         dimnames = list(NULL, paste0("T", 1:6))))
  nets <- build_network(d, method = "relative", group = "g")
  fit <- bayes_compare(nets, seed = 1)[[1L]]
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  drawn <- plot(fit, significant_only = FALSE)
  shown <- drawn$edges$weight
  expect_equal(sort(shown), sort(round(as.vector(fit$diff), 3)))
})
