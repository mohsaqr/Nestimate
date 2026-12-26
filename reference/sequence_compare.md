# Compare subsequence patterns between groups

`sequence_compare()` compares how often short subsequences occur in two
or more groups of sequences. For each pattern length in `sub`, the
function counts every k-gram in each group. A k-gram is a run of `k`
consecutive states, such as `"A->B->C"`. It keeps the patterns that
reach `min_freq` in every group and returns a comparison object with a
pattern table.

The pattern table has one row per kept pattern, with its count, share,
and standardised residual in each group. When requested, it also adds a
permutation or chi-square test of whether the pattern's frequency
differs between groups. The function accepts a grouped network, a single
network, or wide sequences with a grouping label.

A standardised residual shows how far a group's count departs from the
count expected under independence, in roughly standard-normal units
(Haberman, 1973). A positive value means the pattern occurs more often
in that group than independence predicts. Adjusted p-values span all
tested patterns. The permutation test treats the sequence as the unit,
whereas the chi-square test treats every occurrence as independent,
which overstates evidence when occurrences within a sequence depend on
each other. Patterns of different lengths overlap because each 3-gram
contains two 2-grams, so their tests are not independent. For whether a
pattern appears in more sequences of one group, use
[`sequence_patterns()`](https://pak.dynasite.org/Nestimate/reference/sequence_patterns.md)
with `group`.

## Usage

``` r
sequence_compare(
  x,
  group = NULL,
  sub = 3:5,
  min_freq = 5L,
  test = c("permutation", "chisq", "none"),
  iter = 1000L,
  adjust = "fdr",
  actor = NULL
)

# S3 method for class 'net_sequence_comparison'
print(x, n = 10L, digits = 2L, ...)

# S3 method for class 'net_sequence_comparison'
summary(object, format = c("wide", "long"), ...)

# S3 method for class 'net_sequence_comparison'
plot(
  x,
  top_n = 10L,
  style = c("auto", "pyramid", "heatmap"),
  sort = c("statistic", "frequency"),
  alpha = 0.05,
  show_residuals = FALSE,
  ...
)
```

## Arguments

- x:

  Input sequences for `sequence_compare()`, or a comparison result for
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). Accepted
  sequence inputs are a grouped network from
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
  with `group` or clustering, a single network or `tna` model built from
  sequences, a wide data frame with numbered position columns or a
  character matrix with one row per sequence, or a `group_tna`,
  converted as in
  [`as_netobject()`](https://pak.dynasite.org/Nestimate/reference/as_netobject.md).
  Every input except a grouped network requires `group`. One-hot tables,
  association networks, and data frames with extra columns are rejected.
  With `actor`, a `tna` model must retain its metadata, as produced by
  [`tna::prepare_data()`](https://sonsoles.me/tna/reference/prepare_data.html).

- group:

  Group label for each sequence, given as a column name of `x` (excluded
  from position columns) or a vector with one label per sequence. It is
  ignored for a grouped network and required otherwise. At least two
  groups are required, and sequences with missing group labels are
  omitted from counts with a warning. The default is `NULL`.

- sub:

  Pattern lengths to count, as one or more positive whole numbers.
  Lengths longer than the sequences are removed before counting, and at
  least one valid length must remain. The default is `3:5`.

- min_freq:

  Minimum count a pattern must reach in every group to stay in the
  table, as a positive whole number. At least one pattern must meet this
  threshold across all groups. The default is `5L`.

- test:

  Inference method: `"permutation"` (default), `"chisq"`, or `"none"`.
  See Details.

- iter:

  Number of permutations when `test = "permutation"`, as a positive
  whole number; ignored otherwise. Setting `iter = 1` leaves the effect
  size as `NA` and triggers a warning. The default is `1000L`.

- adjust:

  P-value adjustment method passed to
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html), such as
  `"holm"`, `"hochberg"`, `"hommel"`, `"bonferroni"`, `"BH"`, `"BY"`,
  `"fdr"`, or `"none"`. The default is `"fdr"` (Benjamini-Hochberg).

- actor:

  Column name identifying the actor for each sequence, or several column
  names outermost first (`c("Group", "Student")`) for nested levels.
  With multiple levels, labels are shuffled at the level where they are
  assigned, within the units above it, and `n_actors` counts the
  innermost level. For network or model inputs, columns are read from
  the network's metadata; for data frames or matrices, they are columns
  of `x` and excluded from positions. It applies only when
  `test = "permutation"` and is ignored with a warning otherwise. Names
  must be non-empty, unique, nested outermost first, present, complete,
  and aligned one-to-one with sequences. The default is `NULL`, which
  shuffles each sequence on its own.

- n:

  Number of patterns shown by
  [`print()`](https://rdrr.io/r/base/print.html), taken from the start
  of the pattern table. The default is `10L`.

- digits:

  Decimal places used by [`print()`](https://rdrr.io/r/base/print.html)
  for proportions, residuals, and effect sizes. The default is `2L`;
  p-values print with 3 significant digits.

- ...:

  Unused extra arguments.

- object:

  A comparison result passed to
  [`summary()`](https://rdrr.io/r/base/summary.html).

- format:

  Output layout for [`summary()`](https://rdrr.io/r/base/summary.html):
  `"wide"` (default) gives the pattern table, one row per pattern, and
  `"long"` gives one row per pattern and group, with columns `pattern`,
  `length`, `group`, `count`, `proportion`, `residual`, `effect_size`
  (or `statistic`) and `p_value`.

- top_n:

  Number of patterns drawn by
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), after
  ranking by `sort`. The default is `10L`.

- style:

  Plot layout for
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html): `"auto"`
  (default) chooses the pyramid for two groups and the heatmap
  otherwise; `"pyramid"` and `"heatmap"` force that style. The pyramid
  requires exactly two groups.

- sort:

  Ranking rule for
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html):
  `"statistic"` (default) orders by absolute effect size for permutation
  tests, chi-square statistic for chi-square tests, or largest absolute
  residual without a test; `"frequency"` orders by total count across
  groups.

- alpha:

  Significance cutoff for pyramid p-value labels; patterns with
  `p_value < alpha` are starred and bold dark, others plain grey. The
  default is `0.05`; heatmaps and untested results ignore it.

- show_residuals:

  Whether [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  prints each pyramid bar's standardised residual inside the bar, where
  the bar is wide enough to hold it. The default is `FALSE`; heatmaps
  always display residuals.

## Value

A comparison object ([`print()`](https://rdrr.io/r/base/print.html)
displays counts, settings, and the first `n` patterns in long form and
returns the object invisibly;
[`summary()`](https://rdrr.io/r/base/summary.html) returns the pattern
table in the layout set by `format`;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the top
patterns). Its components are:

- `patterns`: Data frame with one row per kept k-gram, containing
  `pattern`, `length`, and per-group `freq_<group>`, `prop_<group>`
  (share of all k-grams of that length in the group), and
  `resid_<group>`. Tested results add `p_value` (adjusted, with
  unadjusted values discarded) plus `effect_size` for permutation tests
  or `statistic` for chi-square tests. Rows sort by ascending `p_value`
  (ties by larger `abs(effect_size)` or `statistic`) when tested, or
  descending largest `abs(resid_<group>)` otherwise.

- `groups`: Sorted group names.

- `n_patterns`: Number of rows in `patterns`.

- `params`: List of settings used: `sub` (after dropping lengths longer
  than the sequences), `min_freq`, `test`, `iter`, and `adjust`. With
  permutation tests and `actor`, it also includes `actor`, `n_actors`
  (innermost level for nested inputs), `design` (`"between"` when every
  actor lies in one group, `"within"` when every actor lies in several,
  `"mixed"` otherwise, or `"<level>: <design> (<n> actors)"` for every
  level), and `actor_levels` for multi-level inputs. That is a data
  frame with one row per level: `level`, `n_actors`, `n_pure` and
  `n_crossed` (the units the shuffle met at that level, inside crossed
  units above, in one group or in several) and `design` (`"not opened"`
  when no unit above was crossed).

## Details

### Residuals and filtering

Standardised residuals come from the 2 by G table of each pattern's
count against all other k-grams of the same length in each group, using
`(o - e) / sqrt(e * (1 - r/N) * (1 - c/N))`. Group totals use unfiltered
counts so the remainder includes rare patterns, and residuals are
computed even when `test = "none"`. A k-gram crossing a missing position
is not counted.

### Tests

- `"permutation"`: Shuffles group labels across sequences `iter` times
  and computes, for each pattern, the Euclidean norm of its row of
  observed-minus-expected differences in the full patterns-by-groups
  table for that length (before `min_freq` filtering, so the filter does
  not change the null distribution). This respects the sequence as the
  unit of analysis, though power is low with few sequences. The p-value
  is `(b + 1) / (iter + 1)`, where `b` counts permutations at least as
  extreme as the observed statistic. Effect size is
  `(stat_obs - perm_mean) / perm_sd`, with `perm_sd` set to `1` when
  constant and `NA` when `iter = 1`. Call
  [`base::set.seed()`](https://rdrr.io/r/base/Random.html) first for
  reproducible p-values.

- `"chisq"`: Runs
  [`stats::chisq.test()`](https://rdrr.io/r/stats/chisq.test.html) on
  each pattern's 2 by G table (with Yates' continuity correction for two
  groups). It treats occurrences as independent, which is fast and
  powerful with small sample sizes but optimistic under autocorrelation.

- `"none"`: Skips testing and returns counts, proportions, and residuals
  only.

P-values are adjusted once across all patterns and lengths with
[`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html).

### Nested data and actor

When multiple sequences share an actor (such as sessions of one
student), shuffling single sequences understates chance variation and
inflates false positives in between-actor groups. With `actor`, actors
whose sequences stay in one group move as whole blocks; within-actor
sequences shuffle labels inside each actor; mixed designs combine both.
The shuffle is that of
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
(Good, 2005; Anderson & ter Braak, 2003). Use `actor` whenever the
groups are made of different actors; for groups within actors it costs
little. Observed counts, proportions, and residuals do not change; only
p-values and effect sizes change. Sequences with a missing group are not
shuffled. With few actors, a warning notes when no p-value can fall
below 0.05.

With multiple `actor` columns outermost first, units are combinations up
to each level. Labels shuffle within parent units: pure units move
whole, and units spanning multiple groups open to the next level down,
ending with single sequences.

### Plot styles

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws residuals
for the top `top_n` patterns, prints the plot, and returns the `ggplot`
invisibly (or `NULL` with a message if no patterns exist).

- `"pyramid"`: Back-to-back proportion bars for two groups, shaded by
  standardised residual (saturating at plus or minus 3), with adjusted
  p-values between bars when tested.

- `"heatmap"`: Tiles for patterns by groups, coloured and labelled by
  standardised residual (saturating at plus or minus 3), for any group
  count.

The residuals are filled whatever `test` was chosen, so both styles work
after `test = "none"`.

## References

Anderson, M. J., & ter Braak, C. J. F. (2003). Permutation tests for
multi-factorial analysis of variance. *Journal of Statistical
Computation and Simulation*, 73(2), 85-113. (the `actor` shuffle)

Good, P. (2005). *Permutation, Parametric, and Bootstrap Tests of
Hypotheses* (3rd ed.). Springer. (the `actor` shuffle)

Haberman, S. J. (1973). The analysis of residuals in cross-classified
tables. *Biometrics*, 29(1), 205-220. (standardised residuals)

Benjamini, Y. & Hochberg, Y. (1995). Controlling the false discovery
rate. *Journal of the Royal Statistical Society B*, 57(1), 289-300. (the
default `adjust = "fdr"`)

## Examples

``` r
set.seed(1)
seqs <- data.frame(
  V1 = sample(LETTERS[1:4], 60, TRUE),
  V2 = sample(LETTERS[1:4], 60, TRUE),
  V3 = sample(LETTERS[1:4], 60, TRUE),
  V4 = sample(LETTERS[1:4], 60, TRUE)
)
grp <- rep(c("X", "Y"), 30)
net <- build_network(seqs, method = "relative")
res <- sequence_compare(net, group = grp, sub = 2:3, test = "chisq")
# \donttest{
# Students are nested in teams, and Achiever is a team-level label:
# shuffle whole teams, not single students
net <- build_network(group_regulation_long, method = "relative",
                     actor = "Actor", action = "Action", time = "Time",
                     group = "Achiever")
set.seed(1)
sequence_compare(net, sub = 2, iter = 20, actor = "Group")
#> Sequence Comparison  [67 patterns | 2 groups: High, Low]
#>   Lengths: 2  |  min_freq: 5  |  permutation: 20 iter (fdr), actor: Group (200 actors, between)
#> 
#>  pattern               group count prop resid  effect p     
#>  cohesion->consensus   High   503  0.04   5.78 14.65  0.0778
#>  cohesion->consensus   Low    341  0.03  -5.78 14.65  0.0778
#>  discuss->consensus    High   851  0.07  12.60 13.93  0.0778
#>  discuss->consensus    Low    418  0.03 -12.60 13.93  0.0778
#>  plan->plan            High   948  0.07  -8.73 13.21  0.0778
#>  plan->plan            Low   1356  0.11   8.73 13.21  0.0778
#>  consensus->discuss    High   789  0.06  11.65 12.24  0.0778
#>  consensus->discuss    Low    401  0.03 -11.65 12.24  0.0778
#>  discuss->adapt        High    48  0.00 -11.08 12.05  0.0778
#>  discuss->adapt        Low    234  0.02  11.08 12.05  0.0778
#>  discuss->synthesis    High   213  0.02  -5.53  9.72  0.0778
#>  discuss->synthesis    Low    344  0.03   5.53  9.72  0.0778
#>  cohesion->cohesion    High    41  0.00   5.34  9.03  0.0778
#>  cohesion->cohesion    Low      5  0.00  -5.34  9.03  0.0778
#>  emotion->consensus    High   521  0.04   4.60  8.32  0.0778
#>  emotion->consensus    Low    388  0.03  -4.60  8.32  0.0778
#>  coregulate->consensus High    97  0.01  -4.33  8.21  0.0778
#>  coregulate->consensus Low    168  0.01   4.33  8.21  0.0778
#>  adapt->consensus      High    73  0.01  -6.20  8.13  0.0778
#>  adapt->consensus      Low    170  0.01   6.20  8.13  0.0778
#>   ... and 57 more patterns (114 rows); summary() returns them all
# }
```
