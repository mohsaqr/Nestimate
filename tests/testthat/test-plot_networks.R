# plot() of network results: drawn by cograph, a classed error without it.
testthat::skip_on_cran()

.pn_sequences <- function() {
  data.frame(T1 = c("A", "B", "A", "C", "B", "A"), T2 = c("B", "A", "C", "A", "C", "B"),
             T3 = c("C", "C", "B", "B", "A", "A"), T4 = c("A", "B", "A", "C", "B", "C"),
             grp = c("x", "x", "x", "y", "y", "y"))
}

test_that("without cograph every network plot raises nestimate_missing_package", {
  local_mocked_bindings(.has_cograph = function() FALSE)
  net <- build_tna(.pn_sequences(), state_cols = c("T1", "T2", "T3", "T4"))
  grouped <- build_tna(.pn_sequences(), state_cols = c("T1", "T2", "T3", "T4"), group = "grp")
  expect_error(plot(net), class = "nestimate_missing_package")
  expect_error(plot(grouped), class = "nestimate_missing_package")
  expect_error(plot.netobject_ml(list()), class = "nestimate_missing_package")
  expect_error(plot.net_bootstrap(list()), class = "nestimate_missing_package")
  expect_error(plot.net_bootstrap_group(list()), class = "nestimate_missing_package")
  expect_error(plot.net_permutation(list()), class = "nestimate_missing_package")
  expect_error(plot.net_permutation_group(list()), class = "nestimate_missing_package")
})

test_that("network plots draw with cograph and return their input", {
  skip_if_not_installed("cograph")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  set.seed(1)
  net <- build_tna(.pn_sequences(), state_cols = c("T1", "T2", "T3", "T4"))
  grouped <- build_tna(.pn_sequences(), state_cols = c("T1", "T2", "T3", "T4"), group = "grp")
  boot <- bootstrap_network(net, iter = 5)
  boot_grouped <- bootstrap_network(grouped, iter = 5)
  perm <- permutation(grouped, iter = 5)
  expect_identical(plot(net), net)
  expect_identical(plot(grouped), grouped)
  expect_identical(plot(boot), boot)
  expect_identical(plot(boot_grouped), boot_grouped)
  # cograph says "No edges to display" when no difference is significant in 5 permutations
  expect_identical(suppressMessages(plot(perm)), perm)
  panel <- transform(srl_strategies, id = rep(seq_len(nrow(srl_strategies) / 5), each = 5))
  multilevel <- build_network(panel, method = "cor", level = "both", actor = "id")
  expect_identical(plot(multilevel), multilevel)
})

test_that("a permutation group restores par() after its panels", {
  skip_if_not_installed("cograph")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  set.seed(2)
  grouped <- build_tna(.pn_sequences(), state_cols = c("T1", "T2", "T3", "T4"), group = "grp")
  before <- graphics::par("mfrow")
  # cograph's "No edges to display" note, as above
  suppressMessages(plot(permutation(grouped, iter = 5)))
  expect_identical(graphics::par("mfrow"), before)
})
