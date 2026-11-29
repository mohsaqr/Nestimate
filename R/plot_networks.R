# plot() of the network results: drawn by cograph, which Nestimate only
# suggests. Without these methods plot() fell through to plot.default() and
# failed with "'x' is a list, but does not have components 'x' and 'y'",
# naming neither the cause nor cograph; with cograph loaded it worked only for
# the classes cograph registers. Each method draws with cograph's own plotter,
# so the drawing is the one cograph gives, and stops with a classed error that
# names cograph when it is not installed.

# A function of its own, so tests can stand in for a session without cograph.
.has_cograph <- function() requireNamespace("cograph", quietly = TRUE)

.need_cograph <- function(what) {
  if (!.has_cograph()) {
    stop(errorCondition(sprintf(
      "plot() of %s draws with the cograph package, which is not installed: install.packages(\"cograph\").",
      what), class = "nestimate_missing_package", call = NULL))
  }
}

#' @rdname build_network
#' @export
plot.netobject <- function(x, ...) {
  .need_cograph("a network")
  cograph::splot(x, ...)
  invisible(x)
}

#' @rdname build_network
#' @export
plot.netobject_group <- function(x, ...) {
  .need_cograph("a group of networks")
  cograph::plot_netobject_group(x, ...)
  invisible(x)
}

#' @rdname build_network
#' @export
plot.netobject_ml <- function(x, ...) {
  .need_cograph("a multilevel network")
  cograph::plot_netobject_ml(x, ...)
  invisible(x)
}

#' @rdname bootstrap_network
#' @export
plot.net_bootstrap <- function(x, ...) {
  .need_cograph("a bootstrapped network")
  cograph::splot(x, ...)
  invisible(x)
}

#' @rdname bootstrap_network
#' @export
plot.net_bootstrap_group <- function(x, ...) {
  .need_cograph("a group of bootstrapped networks")
  cograph::plot_net_bootstrap_group(x, ...)
  invisible(x)
}

#' @rdname permutation
#' @export
plot.net_permutation <- function(x, ...) {
  .need_cograph("a permutation test")
  cograph::splot(x, ...)
  invisible(x)
}

# One panel per comparison, titled by its pair; cograph has no plotter for the
# group, so the panels are laid out here and par() is restored afterwards.
#' @rdname permutation
#' @export
plot.net_permutation_group <- function(x, ...) {
  .need_cograph("a group of permutation tests")
  n <- length(x)
  n_col <- ceiling(sqrt(n))
  old <- graphics::par(mfrow = c(ceiling(n / n_col), n_col))
  on.exit(graphics::par(old), add = TRUE)
  args <- list(...)
  Map(function(p, pair) do.call(cograph::splot, c(list(p), utils::modifyList(list(title = pair), args))),
      x, names(x))
  invisible(x)
}
