# Assess the Stability of Network Edges

`check_model()` evaluates every edge in a transition network with three
checks: bootstrapping, Bayesian certainty, and permutation. It reports
which checks support each edge and marks edges as stable when more than
half of the applied checks support them.

## Usage

``` r
check_model(
  x,
  iter = 1000L,
  ci_level = 0.05,
  consistency_range = c(0.75, 1.25),
  seed = NULL
)

# S3 method for class 'net_model_check'
print(x, ...)

# S3 method for class 'net_model_check'
summary(object, ...)

# S3 method for class 'net_model_check'
plot(
  x,
  tests = NULL,
  type = c("network", "heatmap"),
  nonsig = FALSE,
  title = NULL,
  ...
)
```

## Arguments

- x:

  A network object estimated by
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
  using the `"relative"` or `"frequency"` method. For
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), pass the
  result returned by `check_model()`.

- iter:

  The number of bootstrap resamples and permutation runs to execute. The
  default is `1000L`. Larger values slow the check down and give more
  precise proportions.

- ci_level:

  The threshold used by each check when deciding whether an edge is
  supported. The default is `0.05`. Lower values require stronger
  evidence before a check supports an edge.

- consistency_range:

  Two multipliers of the estimated weight that set the interval in which
  an edge weight is treated as consistent. The default is
  `c(0.75, 1.25)`, meaning within 25 percent of the estimate. Passing
  `"adaptive"` computes the range from the number of transitions, so
  that it narrows as the data grow, as described in
  [`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md).

- seed:

  An optional random seed passed to the resampling and permutation
  steps. The default is `NULL`, which draws from the current random
  state of the session. Supplying a seed makes the check reproducible.

- ...:

  Extra arguments forwarded by
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) to
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html).
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) ignore these
  arguments.

- object:

  The result object returned by `check_model()` that you want to
  inspect.

- tests:

  Selects which checks to highlight in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). By default,
  all run checks appear together in one comparison. Pass `"bootstrap"`,
  `"certainty"`, or `"permutation"` for one check, or a vector such as
  `c("bootstrap", "certainty")` for edges supported by all named checks.
  Numbers from `1` up to the number of run checks select the first
  `tests` checks in the order bootstrap, certainty, permutation. For a
  frequency network, `2` means the bootstrap and the permutation.

- type:

  Chooses `"network"` (the default) or `"heatmap"` for the comparison
  view. In the heatmap, rows show the starting state and columns show
  the destination state. This argument has no effect when `tests` is
  supplied.

- nonsig:

  Controls whether
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) also draws
  edges that are not supported by the selected comparison. The default
  is `FALSE`. Setting it to `TRUE` adds those edges to the network plot.

- title:

  An optional title for the plot. When omitted, the network view builds
  a title from the selected check label and the count of kept edges, and
  the heatmap has none.

## Value

A list containing:

- `summary`: A data frame with one row per observed edge, also returned
  by [`summary()`](https://rdrr.io/r/base/summary.html). Its columns are
  `from`, `to`, `weight`, `bootstrap`, `certainty` (`NA` for frequency
  networks), `permutation`, `votes` (count of supporting checks),
  `tests` (count of checks run), and `stable` (`TRUE` when
  `votes > tests / 2`). The three check columns are `TRUE` when the
  check supports the edge.

- `kept`: The count of edges supported by each check.

- `votes`: A table of edge counts grouped by the number of supporting
  checks, ordered from highest to lowest.

- `bootstrap`: The full object returned by
  [`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md).

- `certainty`: The full object returned by
  [`bayes_certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md),
  or `NULL` for frequency networks.

- `permutation`: The full object returned by
  [`permutation_edges()`](https://pak.dynasite.org/Nestimate/reference/permutation_edges.md).

- `original`: The input network object `x`.

- `consistency_range`: The two multipliers that were used.

- `iter`: The iteration count stored as an integer.

- `ci_level`: The significance threshold passed to the checks.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns the
plotted network object invisibly for network plots, or a `ggplot` object
when `type = "heatmap"`.

## Details

### When to use the checks

Bootstrapping and Bayesian certainty test whether an edge weight stays
inside `consistency_range`. Permutation tests whether transitions occur
more often than expected when state order is shuffled inside each
sequence. It is therefore not evidence of stability by itself.

Relative networks receive all three checks, so an edge is stable when at
least two support it. Bayesian certainty is defined for relative
networks only, so frequency networks use only bootstrapping and
permutation. For a frequency network, an edge is stable only when both
checks support it.

### How each check works

- **Bootstrap**: The function resamples sequences with replacement and
  re-estimates the network in each draw. An edge is supported when its
  weight falls outside `consistency_range` in fewer than `ci_level` of
  the resamples. See
  [`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md).

- **Certainty**: The function computes the posterior distribution of
  each transition probability analytically from the transition counts.
  An edge is supported when the posterior probability outside
  `consistency_range` is below `ci_level`. See
  [`bayes_certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md).

- **Permutation**: The function shuffles states within each sequence,
  keeping state frequencies intact while removing order. An edge is
  supported when it appears more often than expected under random order
  at level `ci_level`. See
  [`permutation_edges()`](https://pak.dynasite.org/Nestimate/reference/permutation_edges.md).

### Reading the plots

`plot(x)` draws every edge supported by at least one check, using colour
to show agreement. Dark blue marks edges supported by all run checks
(labelled `"Both methods"` for a frequency network). Medium blue marks
two checks, sky blue marks bootstrap only or certainty only, and orange
marks permutation only.

When `tests` is set, `plot(x, tests = ...)` draws edges supported by all
named checks. Permutation-only selections use orange, and other
selections use dark blue. With `nonsig = TRUE`, unsupported edges are
drawn in a reddish pink. A ring around each state shows the share of
that state's outgoing weight on edges supported by all run checks.

## See also

[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md),
[`bayes_certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md),
[`permutation_edges()`](https://pak.dynasite.org/Nestimate/reference/permutation_edges.md)

## Examples

``` r
net <- build_network(group_regulation_long, method = "relative",
                     actor = "Actor", action = "Action", time = "Time")
check <- check_model(net, iter = 20, consistency_range = "adaptive",
                     seed = 1)
check
#> Edge stability: 25 of 78 edges are stable
#> 
#>   Edges supported by each method
#>     Bootstrap      26
#>     Certainty      30
#>     Permutation    24
#> 
#>   Edges by number of supporting methods
#>     3              17
#>     2              8
#>     1              13
#>     0              40
#> 
#>   Consistency range 0.89 to 1.11 (adaptive); level 0.05; 20 iterations
head(summary(check))
#>    from         to     weight bootstrap certainty permutation votes tests
#> 1 adapt   cohesion 0.27308448     FALSE     FALSE        TRUE     1     3
#> 2 adapt  consensus 0.47740668      TRUE      TRUE        TRUE     3     3
#> 3 adapt coregulate 0.02161100     FALSE     FALSE       FALSE     0     3
#> 4 adapt    discuss 0.05893910     FALSE     FALSE       FALSE     0     3
#> 5 adapt    emotion 0.11984283     FALSE     FALSE        TRUE     1     3
#> 6 adapt    monitor 0.03339882     FALSE     FALSE       FALSE     0     3
#>   stable
#> 1  FALSE
#> 2   TRUE
#> 3  FALSE
#> 4  FALSE
#> 5  FALSE
#> 6  FALSE
plot(check, type = "heatmap")

# \donttest{
if (requireNamespace("cograph", quietly = TRUE)) {
  plot(check)
  plot(check, tests = "bootstrap")
  plot(check, tests = c("bootstrap", "certainty", "permutation"))
}



# }
```
