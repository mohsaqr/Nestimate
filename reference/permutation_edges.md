# Permutation Test of Edges Against the Order of States

`permutation_edges()` tests each edge of a transition network against
the ordering of states within sequences. The function shuffles the
states inside every sequence, which preserves state frequencies while
removing their order, and then recounts transitions. An edge is kept
when its observed count is reached in fewer than `ci_level` of the
shuffles.

The procedure has low specificity, and low sensitivity for short
sequences. It keeps many edges that are not stable, and it cannot
separate an edge from its reverse in a two-state sequence. Read it
together with
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
and
[`bayes_certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md),
as
[`check_model()`](https://pak.dynasite.org/Nestimate/reference/check_model.md)
does, rather than as a standalone stability test. Every call gives a
warning that says so.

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

  A network object from
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
  using method `"relative"` or `"frequency"`, without scaling, windows,
  or boundary states, so its counts reflect consecutive states. At least
  one sequence must have three states, and no sequence may have a
  missing state between two observed ones. For
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), this
  argument is the result returned by `permutation_edges()`.

- iter:

  The number of within-sequence shuffles used to build the reference
  counts, with a default of `1000`. Larger values make the tail
  proportions finer at the cost of longer runtimes.

- ci_level:

  The significance threshold below which an edge's p-value must fall to
  be kept, with a default of `0.05`. Raising it keeps more edges;
  lowering it makes the filter stricter.

- seed:

  An optional random seed that makes the shuffles reproducible without
  altering the session's existing random stream. Leaving it as `NULL`
  uses the current stream.

- ...:

  Additional arguments that are ignored by
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html), and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- object:

  The result object returned by `permutation_edges()`, passed to
  [`summary()`](https://rdrr.io/r/base/summary.html).

## Value

The function returns a permutation result object containing the tables,
matrices, and settings below.

- `summary`: A table with one row per observed edge containing `from`,
  `to`, `weight`, `count` (observed transitions), `expected` (mean
  shuffle count), `lift` (`count / expected`), `p_value`
  (`(shuffles with a count at least as large + 1) / (iter + 1)`), and
  `sig`.

- `counts`, `expected`, `p_values`: State-by-state matrices holding
  those same quantities.

- `significant`: The network weights with edges that were not kept set
  to zero.

- `original`, `iter`, `ci_level`, `n_sequences`, `n_transitions`: The
  input network and the run settings.

[`summary()`](https://rdrr.io/r/base/summary.html) returns the `summary`
table. [`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns
a `ggplot` showing the `lift` values of the kept edges.

## Details

Shuffling within each sequence keeps the multiset of states in that
sequence fixed and breaks sequential dependencies. Comparing observed
transition counts against that null distribution shows whether pairs
occur more often than order-free counts alone would suggest.

## See also

[`check_model()`](https://pak.dynasite.org/Nestimate/reference/check_model.md),
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md),
[`bayes_certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md),
and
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
