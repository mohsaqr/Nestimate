# How much do the results depend on the settings?

`bayes_sensitivity()` reruns a comparison from
[`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md)
or
[`bayes_cooccurrence()`](https://pak.dynasite.org/Nestimate/reference/bayes_cooccurrence.md)
with one setting changed at a time. You can vary choices such as the
prior or the size of difference worth reporting, and see which edges are
flagged under each setting. Edges flagged under every setting are
robust. Edges that come and go depend on the choice and deserve a more
careful reading.

## Usage

``` r
bayes_sensitivity(x, ..., seed = 1L)

# S3 method for class 'net_bayes_sensitivity'
print(x, ...)

# S3 method for class 'net_bayes_sensitivity'
summary(object, what = c("runs", "edges"), run = NULL, ...)

# S3 method for class 'net_bayes_sensitivity'
plot(x, type = c("summary", "edges"), title = NULL, run = NULL, ...)
```

## Arguments

- x:

  A result of
  [`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md)
  that holds one comparison (two networks, or a grouped network with two
  groups) or of
  [`bayes_cooccurrence()`](https://pak.dynasite.org/Nestimate/reference/bayes_cooccurrence.md).
  Edge-betweenness comparisons are not supported.

- ...:

  The settings to vary, each a vector of values, such as
  `prior = c(0.1, 1, 2)`. At least one named setting is required.

- seed:

  An integer set before every run, including the original refit, so all
  runs use the same random draws. The default is `1`.

- object:

  A sensitivity result object returned by `bayes_sensitivity()`.

- what:

  For [`summary()`](https://rdrr.io/r/base/summary.html), either
  `"runs"` (the default) or `"edges"`.

- run:

  For [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), one run
  selected by its name in `x$runs$run` (such as `"ci = 0.9"`) or by its
  number. It returns that run's own comparison:
  [`summary()`](https://rdrr.io/r/base/summary.html) returns its edge or
  pair table with `sig_original`, the decision under the original
  settings, beside `sig`, and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws its
  difference network. The default is `NULL`, which gives the overview of
  all runs.

- type:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), either
  `"summary"` (the default) or `"edges"`. The summary plot draws one bar
  per run showing how many edges are flagged under the original settings
  only (on the left) and how many under the changed setting only (on the
  right). The edges plot draws a grid of every edge flagged in any run
  against every run.

- title:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), the plot
  title.

## Value

A list containing the sensitivity results for all runs.

### Tables and objects

- `runs`: One row per run, including the refitted original run.

- `edges`: One row per edge flagged in any run, ordered by
  `runs_flagged` descending and then `edge`.

- `decisions`: A matrix of the edges flagged in any run by runs, with
  `1` for flagged higher in the first group, `-1` for flagged lower, and
  `0` for not flagged.

- `fits`: A named list of every run's full comparison, matching
  `runs$run` (such as `"original"` and `"ci = 0.9"`). Each entry is the
  object that
  [`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md)
  or
  [`bayes_cooccurrence()`](https://pak.dynasite.org/Nestimate/reference/bayes_cooccurrence.md)
  would return for that setting, so it prints, summarises, and plots in
  the same way.

### Columns of `runs`

- `run`: The run label.

- `setting`: The name of the setting that changed, or `"original"` for
  the first run.

- `value`: The value used in the run, or `"original"` for the first run.

- `flagged`: The number of edges flagged in the run.

- `retained`: The number of edges flagged under the original settings
  and flagged again in the same direction.

- `removed`: The number of edges flagged under the original settings
  that are no longer flagged, or that are flagged in the other
  direction.

- `added`: The number of edges flagged in the run that were not flagged
  under the original settings.

- `original`: `TRUE` for the first run and `FALSE` otherwise.

- `original_value`: The value the setting had in the original comparison
  (`""` for the first run).

### Columns of `edges`

- `edge`: The edge or pair label.

- `flagged_original`: Whether the edge was flagged under the original
  settings.

- `runs_flagged`: The number of runs in which the edge was flagged.

- `runs`: The total number of runs.

- `robust`: Whether the edge was flagged in every run.

### Methods

[`print()`](https://rdrr.io/r/base/print.html) summarises the
sensitivity analysis, [`summary()`](https://rdrr.io/r/base/summary.html)
returns `runs` (or `edges` when `what = "edges"`), and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows how many
flagged edges each change removes or adds (or which edges as a grid when
`type = "edges"`).

## Details

Each setting named in `...` changes on its own, while every other
setting stays as in the original comparison. The function refits the
original comparison with `seed`, and it uses `seed` for every changed
run as well. Because all runs share the same random draws, they differ
only in the setting that changed.

That refit is the `"original"` run. It can differ from `x` in its Monte
Carlo parts when `x` used another seed or no seed. Later comparisons in
the sensitivity check are made against this refit, not against `x`.

### Settings you can vary

- Shared settings: `prior`, `ci`, `draws`, and `actor` (pass `NA` for a
  comparison that treats every sequence or unit as independent).

- [`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md)
  settings: `mean_threshold` and `bound_threshold` for relative
  networks; `ratio_threshold`, `ratio_bound`, `min_count`, and
  `exposure` for frequency networks; `min_actors`, `prior_icc`, and
  `prior_spread` when the original comparison used `actor`.

- [`bayes_cooccurrence()`](https://pak.dynasite.org/Nestimate/reference/bayes_cooccurrence.md)
  settings: `ratio_threshold`, `min_pair`, `min_size`, `min_units`, and
  `size`.

No other name is accepted. The message for a wrong name lists the
settings that the comparison accepts.

## References

Johnston, L. & Jendoubi, T. (2026). How Delivery Mode Reshapes Resource
Engagement: A Bayesian Differential Network Analysis. TNA Workshop 2026.

## See also

[`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md),
[`bayes_cooccurrence()`](https://pak.dynasite.org/Nestimate/reference/bayes_cooccurrence.md)

## Examples

``` r
# \donttest{
nets <- build_network(group_regulation_long, method = "relative",
                      actor = "Actor", action = "Action", time = "Time",
                      group = "Achiever")
fit <- bayes_compare(nets, seed = 1)
sens <- bayes_sensitivity(fit, prior = c(0.1, 1, 2),
                          mean_threshold = c(0.005, 0.02))
sens
#> Sensitivity Analysis, Bayesian relative comparison: 6 runs, one setting changed per run
#>   Flagged edges, original settings: 38  |  In every run: 30  |  In some runs only: 11
#> 
#>                     run original flagged retained removed added
#>             prior = 0.1      0.5      38       38       0     0
#>               prior = 1      0.5      38       38       0     0
#>               prior = 2      0.5      38       37       1     1
#>  mean_threshold = 0.005     0.01      40       38       0     2
#>   mean_threshold = 0.02     0.01      31       31       7     0
#> 
#>   Edges not flagged in every run:
#>     adapt -> coregulate (5 of 6 runs)
#>     consensus -> cohesion (5 of 6 runs)
#>     consensus -> emotion (5 of 6 runs)
#>     coregulate -> coregulate (5 of 6 runs)
#>     discuss -> monitor (5 of 6 runs)
#>     plan -> cohesion (5 of 6 runs)
#>     plan -> coregulate (5 of 6 runs)
#>     plan -> discuss (5 of 6 runs)
#>     cohesion -> synthesis (1 of 6 runs)
#>     emotion -> consensus (1 of 6 runs)
#>     emotion -> synthesis (1 of 6 runs) 
#> 
#>   Each run's comparison: summary(x, run = ) and plot(x, run = ).
plot(sens)

# }
```
