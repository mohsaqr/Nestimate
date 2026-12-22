# Permutation Test of Edges Against the Order of States

Tests each edge of a transition network against the order of states. The
states of every sequence are shuffled within the sequence, which keeps
how often each sequence visits each state and removes their order, and
the transitions are counted again. An edge is kept when its observed
count is reached by fewer than `ci_level` of the shuffles.

The test has low specificity, and low sensitivity for short sequences:
it keeps many edges that are not stable, and it cannot separate an edge
from its reverse in a sequence of two states. It is not a stability test
on its own and is meant to be read together with
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
and
[`bayes_certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md),
as
[`check_model()`](https://pak.dynasite.org/Nestimate/reference/check_model.md)
does. Every call says so in a warning of class
`nestimate_permutation_alone`.

## Usage

``` r
permutation_edges(x, iter = 1000L, ci_level = 0.05, seed = NULL)

# S3 method for class 'net_edge_permutation'
print(x, ...)

# S3 method for class 'net_edge_permutation'
summary(object, ...)

# S3 method for class 'net_edge_permutation'
plot(x, ...)
```

## Arguments

- x:

  A `netobject` from
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
  with method `"relative"` or `"frequency"`, built without scaling,
  windows or boundary states, so that its counts are the counts of
  consecutive states. For the print(), summary() and plot() methods: an
  object of class `net_edge_permutation`.

- iter:

  Number of shuffles. Default `1000`.

- ci_level:

  Significance level. An edge is kept when its p-value is below it.
  Default `0.05`.

- seed:

  Optional seed, which makes the result reproducible and leaves the
  session's random stream as it was.

- ...:

  Ignored.

- object:

  An object of class `net_edge_permutation`.

## Value

An object of class `net_edge_permutation`:

- summary:

  One row per observed edge: `from`, `to`, `weight`, `count` (observed
  transitions), `expected` (mean count over the shuffles), `lift`
  (`count / expected`), `p_value`
  (`(shuffles with a count at least as large + 1) / (iter + 1)`) and
  `sig`.

- counts, expected, p_values:

  State-by-state matrices of the same quantities.

- significant:

  The network's weights, zero for edges not kept.

- original, iter, ci_level, n_sequences, n_transitions:

  The network and the settings.

[`summary()`](https://rdrr.io/r/base/summary.html) returns the `summary`
table. [`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns
a `ggplot` of the lift of the kept edges.

## See also

[`check_model()`](https://pak.dynasite.org/Nestimate/reference/check_model.md),
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md),
[`bayes_certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md),
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
for comparing two networks.

## Examples

``` r
net <- build_network(group_regulation_long, method = "relative",
                     actor = "Actor", action = "Action", time = "Time")
shuffled <- suppressWarnings(permutation_edges(net, iter = 20, seed = 1))
head(summary(shuffled))
#>    from         to     weight count expected      lift    p_value   sig
#> 1 adapt   cohesion 0.27308448   139    33.90 4.1002950 0.04761905  TRUE
#> 2 adapt  consensus 0.47740668   243   121.30 2.0032976 0.04761905  TRUE
#> 3 adapt coregulate 0.02161100    11    42.80 0.2570093 1.00000000 FALSE
#> 4 adapt    discuss 0.05893910    30   102.15 0.2936858 1.00000000 FALSE
#> 5 adapt    emotion 0.11984283    61    49.55 1.2310797 0.04761905  TRUE
#> 6 adapt    monitor 0.03339882    17    27.85 0.6104129 1.00000000 FALSE
```
