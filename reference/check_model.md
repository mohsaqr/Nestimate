# Assess the Stability of Network Edges

Assesses every edge of a transition network with bootstrapping, Bayesian
certainty and permutation, and reports which of the three support it. An
edge supported by at least two of the three is classified as stable.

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

  A network estimated by
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
  with method `"relative"` or `"frequency"`. For
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), the result
  of `check_model()`.

- iter:

  Number of bootstrap resamples and of permutations. Default `1000`.

- ci_level:

  Significance level. Default `0.05`.

- consistency_range:

  The interval in which an edge weight is considered stable, as two
  multipliers of the estimated weight. Default `c(0.75, 1.25)`, that is,
  within 25 percent of the estimate. `"adaptive"` derives the interval
  from the number of transitions, so that it narrows as the data grow;
  see
  [`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md).

- seed:

  Seed for the random number generator. Default `NULL`.

- ...:

  Further arguments passed by
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) to
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html);
  ignored by [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html).

- object:

  The result of `check_model()` to summarise.

- tests:

  The methods shown by
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). By default,
  all methods are compared in one plot. `"bootstrap"`, `"certainty"` or
  `"permutation"` shows the edges supported by that method. Several
  methods, such as `c("bootstrap", "certainty")`, show the edges
  supported by all of them. The numbers `1`, `2` and `3` are short for
  the bootstrap, the bootstrap and certainty, and all three methods.

- type:

  The comparison plot: `"network"` (default) or `"heatmap"`, with the
  origin of each edge in the rows and its destination in the columns.
  Ignored when `tests` is given.

- nonsig:

  If `TRUE`, [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  also draws the edges that are not supported, in red. Default `FALSE`.

- title:

  The plot title. By default, the title states the methods and the
  number of edges.

## Value

An object of class `net_model_check`, a list with the elements:

- summary:

  A data frame with one row per observed edge, returned by
  [`summary()`](https://rdrr.io/r/base/summary.html): `from`, `to` and
  `weight`; `bootstrap`, `certainty` and `permutation`, `TRUE` when the
  method supports the edge (`certainty` is `NA` for a frequency
  network); `votes`, the number of methods that support it; `tests`, the
  number of methods applied; and `stable`.

- kept:

  The number of edges supported by each method.

- votes:

  The number of edges by number of supporting methods.

- bootstrap, certainty, permutation:

  The complete result of each method.

- original, consistency_range, iter, ci_level:

  The network and the settings.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns the
plotted network invisibly, or a `ggplot` for `type = "heatmap"`.

## Details

- Bootstrap:

  The sequences are resampled with replacement and the network is
  re-estimated in each resample. An edge is supported when its weight
  falls outside `consistency_range` in fewer than `ci_level` of the
  resamples. See
  [`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md).

- Certainty:

  The posterior distribution of each transition probability is obtained
  analytically from the transition counts. An edge is supported when the
  posterior probability of a weight outside `consistency_range` is below
  `ci_level`. See
  [`bayes_certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md).

- Permutation:

  The states are shuffled within each sequence, which preserves their
  frequencies and removes their order. An edge is supported when it
  occurs more often than expected under random order, at level
  `ci_level`. See
  [`permutation_edges()`](https://pak.dynasite.org/Nestimate/reference/permutation_edges.md).

The bootstrap and certainty assess whether the weight of an edge is
stable. The permutation assesses whether the transition depends on the
order of the states, and is not evidence of stability by itself.

Certainty is defined for relative networks only. A frequency network is
assessed with the bootstrap and the permutation, and an edge is stable
when both support it.

## Plots

`plot(x)` draws the edges supported by at least one method, coloured by
the methods that support them: dark blue for all methods, blue for two,
sky blue for the bootstrap only or certainty only, and orange for the
permutation only. `plot(x, tests = )` draws the edges supported by the
selected methods in dark blue, or in orange for the permutation. The
ring around each state is the proportion of its outgoing weight on edges
supported by all methods.

## See also

[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md),
[`bayes_certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md),
[`permutation_edges()`](https://pak.dynasite.org/Nestimate/reference/permutation_edges.md).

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
