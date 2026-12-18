# How much do the results depend on the settings?

`bayes_sensitivity()` reruns a comparison from
[`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md)
or
[`bayes_cooccurrence()`](https://pak.dynasite.org/Nestimate/reference/bayes_cooccurrence.md)
with one setting changed at a time, for example the prior or the size of
difference worth reporting, and shows which edges are flagged under
each. Edges flagged under every setting are robust; edges that come and
go depend on the choice and deserve a more careful reading.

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

- ...:

  The settings to vary, each a vector of values, for example
  `prior = c(0.1, 1, 2)`.

- seed:

  An integer set before every run, the original refit included, so all
  runs use the same random draws. Default `1`.

- object:

  A `net_bayes_sensitivity` object.

- what:

  For [`summary()`](https://rdrr.io/r/base/summary.html): `"runs"`
  (default) or `"edges"`.

- run:

  For [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html): one run, by
  its name in `x$runs$run` (for example `"ci = 0.9"`) or its number, to
  see that run's own comparison:
  [`summary()`](https://rdrr.io/r/base/summary.html) returns its edge
  (or pair) table, with `sig_original` giving the decision under the
  original settings beside `sig`, and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws its
  difference network. Default `NULL`: the overview of all runs.

- type:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html):
  `"summary"` (default), one bar per run showing how many edges are
  flagged under the original settings only (left) and how many under the
  changed setting only (right); or `"edges"`, a grid of every edge
  flagged in any run against every run.

- title:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html): the
  title.

## Value

A `net_bayes_sensitivity` object, a list with

- runs:

  One row per run: `run` (its name), `setting` and `value` (the setting
  changed and its value; `"original"` for the first run), `flagged`
  (edges flagged in the run), `retained` (edges flagged under the
  original settings and flagged again in the same direction), `removed`
  (edges flagged under the original settings that are no longer flagged,
  or flagged in the other direction), `added` (edges flagged in the run
  but not under the original settings), `original` (`TRUE` for the first
  run) and `original_value` (the value the setting had in the original
  comparison).

- edges:

  One row per edge flagged in any run: `edge`, `flagged_original`
  (flagged under the original settings), `runs_flagged` (in how many
  runs it is flagged), `runs` (the number of runs) and `robust` (flagged
  in every run).

- decisions:

  Edges x runs: `1` flagged higher in the first group, `-1` flagged
  lower, `0` not flagged.

- fits:

  Every run's full comparison, named as in `runs$run` (`"original"`,
  `"ci = 0.9"`, ...): each is the result
  [`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md)
  or
  [`bayes_cooccurrence()`](https://pak.dynasite.org/Nestimate/reference/bayes_cooccurrence.md)
  would give with that setting, so it prints, summarises and plots the
  same way.

[`print()`](https://rdrr.io/r/base/print.html) summarises it,
[`summary()`](https://rdrr.io/r/base/summary.html) returns `runs` (or
`edges` with `what = "edges"`), and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows how many
flagged edges each change removes or adds (`type = "edges"`: which
edges, as a grid).

## Details

Each setting named in `...` is changed on its own, with every other
setting kept as in the original comparison. The original comparison is
refitted with `seed`, as is every run, so all runs share the same random
draws and differ only in the setting. That refit (the `"original"` run)
can differ from `x` in its Monte Carlo parts when `x` was fitted with
another seed or none; the comparisons are made against the refit.

Settings that can be varied, as named in the comparison function:

- Both:

  `prior`, `ci`, `draws`, and `actor` (give `NA` for a comparison that
  treats every sequence or unit as independent).

- [`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md):

  `mean_threshold`, `bound_threshold` (relative networks);
  `ratio_threshold`, `ratio_bound`, `min_count`, `exposure` (frequency
  networks); `min_actors`, `prior_icc`, `prior_spread` (when the
  original comparison was fitted with `actor`).

- [`bayes_cooccurrence()`](https://pak.dynasite.org/Nestimate/reference/bayes_cooccurrence.md):

  `ratio_threshold`, `min_pair`, `min_size`, `min_units`, `size`.

Any other name raises an error of class `nestimate_bad_input` that lists
the settings the comparison accepts.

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
#>   Credibly different edges, original settings: 38  |  In every run: 30  |  In some runs only: 11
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
