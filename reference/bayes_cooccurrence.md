# Bayesian comparison of two co-occurrence networks

`bayes_cooccurrence()` compares how often pairs of states appear
together in the same unit (a message, a day, a session) between two
groups, beyond what chance predicts from how common each state is. For
each pair it returns the lift in each group (1 = the two appear together
as often as chance predicts), the ratio of the two lifts with a credible
interval, and whether the pair is credibly different. How common each
state is, the node-level difference, is reported separately.

The comparison adjusts for unit size: a unit with more events contains
more states, so any two states are more likely to appear in it together
by chance. Chance is therefore judged among units of the same size, and
the sizes are combined with the same weights in both groups. Sizes too
rare to judge on their own (fewer than `min_units` units in a group) are
combined with neighbouring sizes, so units can be messages of 2 codes or
sequences of 100 events. Units with fewer than `min_size` events (with
the default 2, units holding a single state) cannot contain a pair and
are left out.

## Usage

``` r
bayes_cooccurrence(
  data,
  field,
  by = NULL,
  group,
  actor = NULL,
  size = NULL,
  prior = 0.5,
  min_size = 2L,
  min_units = 30L,
  ratio_threshold = 1.1,
  min_pair = 20L,
  draws = 4000L,
  ci = 0.95,
  seed = NULL
)

# S3 method for class 'net_bayes_cooc'
print(x, ...)

# S3 method for class 'net_bayes_cooc'
summary(object, what = c("pairs", "prevalence"), ...)

# S3 method for class 'net_bayes_cooc'
plot(x, significant_only = TRUE, title = NULL, state_colors = NULL, ...)
```

## Arguments

- data:

  The units, either a long data frame with one row per event (`field`
  the state column, `by` the unit column), or a 0/1 data frame with one
  row per unit (`field` the state columns, `by = NULL`).

- field:

  The column holding the states (long data), or the state columns (0/1
  data).

- by:

  Long data: the column identifying the unit (for example
  `"message_id"`). `NULL` for 0/1 data.

- group:

  The column giving each unit's group (two values, constant within a
  unit), or for 0/1 data a vector with one value per row. The first
  group (`x`) is the first factor level, or the first value in sorted
  order.

- actor:

  Optional: the column giving the actor each unit belongs to (constant
  within a unit), for example a student or session, when units are
  nested in actors. Default `NULL`: every unit treated as independent.

- size:

  The size of each unit: `"events"` (default for long data, the number
  of rows of the unit), `"states"` (the number of distinct states; the
  default for 0/1 data), or the name of a numeric column.

- prior:

  The prior's weight, in expected co-occurrences added to the "both"
  cell of every size. Default `0.5`.

- min_size:

  Units smaller than this are left out. Default `2`.

- min_units:

  Units are compared with units of the same size. Sizes with fewer than
  this many units, in either group, are combined with neighbouring sizes
  until they reach it. Default `30`.

- ratio_threshold:

  The lift ratio a pair must be beyond to be flagged. Default `1.1`.

- min_pair:

  The fewest units containing the pair, in each group, for it to be
  flagged (rarer pairs are reported with `rare = TRUE`). Default `20`.

- draws:

  Posterior (or, with `actor`, bootstrap) draws, at least 100. Default
  `4000`.

- ci:

  The mass of the credible interval. Default `0.95`.

- seed:

  An integer that makes the draws reproducible. Default `NULL`.

- x:

  A `net_bayes_cooc` object.

- ...:

  Ignored, or for `plot(type = "network")` passed to
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html).

- object:

  A `net_bayes_cooc` object.

- what:

  For [`summary()`](https://rdrr.io/r/base/summary.html): `"pairs"`
  (default) or `"prevalence"`.

- significant_only:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html): only the
  flagged pairs. Default `TRUE`.

- title:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html): the
  title.

- state_colors:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html): colours
  for the states, a named vector as in
  [`set_state_colors()`](https://pak.dynasite.org/Nestimate/reference/set_state_colors.md).
  Default `NULL`: the package's default state colours (Okabe-Ito, dealt
  in alphabetical order of the states), the colours the same states have
  in a network built from the same data. Nodes are filled with them; a
  state whose prevalence differs credibly shows its prevalence ratio
  (first group / second) under its name.

## Value

A `net_bayes_cooc` object, a list with

- results:

  One row per pair of states `a`, `b`: `both_x` and `both_y` (units with
  both), `share_x` and `share_y` (the share of units with both),
  `lift_x` and `lift_y` (the size-adjusted lifts, posterior medians;
  with `actor`, medians over the bootstrap draws), `ratio`,
  `ratio_lower` and `ratio_upper` (the median lift ratio `x / y` and its
  interval), `p_difference` (the probability of direction: the share of
  draws on the more probable side of a ratio of 1), `n_sizes` (the size
  groups with enough data, below), `consistent`, `rare` (fewer than
  `min_pair` units with both in either group) and `sig`. A size group
  has enough data when each group holds at least 2 units of that size
  and at least 5 of them contain the pair; `consistent` is `TRUE` when
  at least 2 size groups have enough data and the crude lift ratio of
  every one of them lies on the same side of 1 as `ratio`, and `FALSE`
  otherwise. With `actor`, also `pooled_lower`, `pooled_upper` and
  `width_ratio` (see *Details*).

- prevalence:

  One row per state: `share_x` and `share_y` (its observed share of
  units in each group), `ratio`, `ratio_lower` and `ratio_upper` (the
  posterior median share ratio `x / y` and its interval; with `actor`,
  over the bootstrap draws) and `sig` (the interval excludes 1 and the
  ratio is beyond `ratio_threshold`).

- ratio, ratio_lower, ratio_upper, sig, diff, p_values:

  Symmetric state x state matrices of the same, with `diff` the log lift
  ratio and `p_values` the two-sided p-equivalent
  `2 * (1 - p_difference)`, which is not a p-value.

- groups, n_units, n_dropped, sizes, size_range, settings:

  The two group labels, units per group, units left out for being too
  small, the labels of the size groups used (`"3"` or `"13-20"`), the
  smallest and largest unit size kept, and the settings.

- actor, n_actors:

  The `actor` column and the actors per group (`NULL` without `actor`).

- units, args:

  The parsed units (a units x states presence matrix `P`, the group
  indicator `g`, the size group `size` and the actor `cluster`) and the
  call's arguments, which
  [`bayes_sensitivity()`](https://pak.dynasite.org/Nestimate/reference/bayes_sensitivity.md)
  reruns.

[`print()`](https://rdrr.io/r/base/print.html) summarises it,
[`summary()`](https://rdrr.io/r/base/summary.html) returns `results`,
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
difference network, and
[`cooccurrence_pair()`](https://pak.dynasite.org/Nestimate/reference/cooccurrence_pair.md)
breaks one pair down into its parts.

## Details

For a pair \\a, b\\, group \\g\\ and unit size \\s\\, the counts of
units with both, \\a\\ only, \\b\\ only and neither are multinomial with
probabilities \\\theta\_{gs}\\, with prior \\\mathrm{Dirichlet}(c\\m)\\,
where \\m\\ is the table expected if \\a\\ and \\b\\ were unrelated
(from their shares in that size) and \\c\\ is set so the "both" cell
receives `prior` units. The lift is standardised over sizes with \\w_s\\
the pooled share of units of size \\s\\: \$\$L_g = \frac{\sum_s w_s
\theta\_{gs,11}}{\sum_s w_s \pi\_{gs,a}\pi\_{gs,b}}.\$\$ A pair is
flagged when the interval of \\L_x / L_y\\ excludes 1, the ratio is
beyond `ratio_threshold` (or below its inverse), and both groups have at
least `min_pair` units containing the pair.

Without `actor`, the interval comes from the Dirichlet posteriors, which
treat units as independent. With `actor`, it comes from a Bayesian
bootstrap over actors: whole actors are reweighted on each draw, so the
interval reflects how much actors differ. The interval that treats units
as independent is kept in the result for comparison (`pooled_lower`,
`pooled_upper`, and `width_ratio`, the nested interval's width over the
independent one's).

## References

Johnston, L. & Jendoubi, T. (2026). How Delivery Mode Reshapes Resource
Engagement: A Bayesian Differential Network Analysis. TNA Workshop 2026.

DuMouchel, W. (1999). Bayesian data mining in large frequency tables,
with an application to the FDA spontaneous reporting system. *The
American Statistician*, 53(3), 177-190.

Fienberg, S. E., & Holland, P. W. (1973). Simultaneous estimation of
multinomial cell probabilities. *Journal of the American Statistical
Association*, 68(343), 683-691.

Gotelli, N. J. (2000). Null model analysis of species co-occurrence
patterns. *Ecology*, 81(9), 2606-2621.

Noren, G. N., Hopstadius, J., & Bate, A. (2013). Shrinkage
observed-to-expected ratios for robust and transparent large-scale
pattern discovery. *Statistical Methods in Medical Research*, 22(1),
57-69.

Rubin, D. B. (1981). The Bayesian bootstrap. *The Annals of Statistics*,
9(1), 130-134.

## See also

[`cooccurrence()`](https://pak.dynasite.org/Nestimate/reference/cooccurrence.md)
to build a co-occurrence network;
[`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md)
for transition networks.

## Examples

``` r
# \donttest{
# High vs low achievers: states co-occur when they appear in the same
# student's sequence
co <- bayes_cooccurrence(group_regulation_long, field = "Action", by = "Actor",
                         group = "Achiever", seed = 1)
co
#> Bayesian Co-occurrence Comparison: High (x) vs Low (y)
#>   Units: 1000 vs 1000 (size >= 2; 0 and 0 smaller units excluded)  |  Unit size: events, 2 to 26 (23 size groups)
#>   Pairs: 36  |  Rare (fewer than 20 units with both): 0  |  Credibly different: 0 (consistent across sizes: 0)
#>   States with a credible difference in prevalence: 4 of 9
# Nested: students in teams
co_nested <- bayes_cooccurrence(group_regulation_long, field = "Action",
                                by = "Actor", group = "Achiever",
                                actor = "Group", seed = 1)
cooccurrence_pair(co_nested, "adapt", "synthesis")
#> Co-occurrence of adapt and synthesis: High vs Low (units of size 2 or more)
#> 
#>                                part  High   Low ratio
#>       Proportion of units with both 0.071 0.161 0.441
#>      Proportion of units with adapt 0.145 0.330 0.439
#>  Proportion of units with synthesis 0.276 0.327 0.844
#>                    Lift, unadjusted 1.774 1.492 1.189
#>        Lift, adjusted for unit size 1.320 1.169 1.129
#> 
#> Lift ratio, adjusted for unit size: 1.13 [0.98, 1.30]
#> 
#> 2 x 2 tables by unit size (rows: adapt; columns: synthesis)
#> 
#> size 2, High:  expected under independence 0, observed 0, lift -
#>          synthesis no synthesis Total
#> adapt            0            0     0
#> no adapt         2           45    47
#> Total            2           45    47
#> 
#> size 2, Low:  expected under independence 0, observed 0, lift 0.00
#>          synthesis no synthesis Total
#> adapt            0            1     1
#> no adapt         1           43    44
#> Total            1           44    45
#> 
#> size 3, High:  expected under independence 1, observed 3, lift 4.20
#>          synthesis no synthesis Total
#> adapt            3            2     5
#> no adapt         9           70    79
#> Total           12           72    84
#> 
#> size 3, Low:  expected under independence 0, observed 1, lift 2.64
#>          synthesis no synthesis Total
#> adapt            1            4     5
#> no adapt         4           57    61
#> Total            5           61    66
#> 
#> size 4, High:  expected under independence 0, observed 0, lift -
#>          synthesis no synthesis Total
#> adapt            0            0     0
#> no adapt         4           27    31
#> Total            4           27    31
#> 
#> size 4, Low:  expected under independence 0, observed 0, lift 0.00
#>          synthesis no synthesis Total
#> adapt            0            2     2
#> no adapt         2           31    33
#> Total            2           33    35
#> 
#> size 5, High:  expected under independence 0, observed 2, lift 4.80
#>          synthesis no synthesis Total
#> adapt            2            1     3
#> no adapt         3           30    33
#> Total            5           31    36
#> 
#> size 5, Low:  expected under independence 0, observed 0, lift 0.00
#>          synthesis no synthesis Total
#> adapt            0            2     2
#> no adapt         6           25    31
#> Total            6           27    33
#> 
#> size 6, High:  expected under independence 0, observed 0, lift 0.00
#>          synthesis no synthesis Total
#> adapt            0            4     4
#> no adapt         4           24    28
#> Total            4           28    32
#> 
#> size 6, Low:  expected under independence 1, observed 3, lift 2.83
#>          synthesis no synthesis Total
#> adapt            3            4     7
#> no adapt         2           24    26
#> Total            5           28    33
#> 
#> size 7, High:  expected under independence 1, observed 2, lift 2.92
#>          synthesis no synthesis Total
#> adapt            2            2     4
#> no adapt         4           27    31
#> Total            6           29    35
#> 
#> size 7, Low:  expected under independence 1, observed 1, lift 1.85
#>          synthesis no synthesis Total
#> adapt            1            4     5
#> no adapt         3           29    32
#> Total            4           33    37
#> 
#> size 8, High:  expected under independence 1, observed 3, lift 2.64
#>          synthesis no synthesis Total
#> adapt            3            2     5
#> no adapt         7           32    39
#> Total           10           34    44
#> 
#> size 8, Low:  expected under independence 1, observed 4, lift 2.69
#>          synthesis no synthesis Total
#> adapt            4            7    11
#> no adapt         1           25    26
#> Total            5           32    37
#> 
#> size 9, High:  expected under independence 1, observed 2, lift 2.24
#>          synthesis no synthesis Total
#> adapt            2            1     3
#> no adapt         9           25    34
#> Total           11           26    37
#> 
#> size 9, Low:  expected under independence 2, observed 2, lift 1.04
#>          synthesis no synthesis Total
#> adapt            2            5     7
#> no adapt         9           24    33
#> Total           11           29    40
#> 
#> size 10, High:  expected under independence 1, observed 2, lift 1.95
#>          synthesis no synthesis Total
#> adapt            2            5     7
#> no adapt         4           30    34
#> Total            6           35    41
#> 
#> size 10, Low:  expected under independence 5, observed 7, lift 1.37
#>          synthesis no synthesis Total
#> adapt            7           11    18
#> no adapt         8           27    35
#> Total           15           38    53
#> 
#> size 11-12, High:  expected under independence 2, observed 1, lift 0.58
#>          synthesis no synthesis Total
#> adapt            1            7     8
#> no adapt        12           40    52
#> Total           13           47    60
#> 
#> size 11-12, Low:  expected under independence 8, observed 11, lift 1.33
#>          synthesis no synthesis Total
#> adapt           11           19    30
#> no adapt        10           36    46
#> Total           21           55    76
#> 
#> size 13, High:  expected under independence 1, observed 3, lift 2.55
#>          synthesis no synthesis Total
#> adapt            3            2     5
#> no adapt         5           24    29
#> Total            8           26    34
#> 
#> size 13, Low:  expected under independence 3, observed 5, lift 1.67
#>          synthesis no synthesis Total
#> adapt            5            4     9
#> no adapt        10           26    36
#> Total           15           30    45
#> 
#> size 14, High:  expected under independence 0, observed 0, lift 0.00
#>          synthesis no synthesis Total
#> adapt            0            1     1
#> no adapt        10           27    37
#> Total           10           28    38
#> 
#> size 14, Low:  expected under independence 6, observed 7, lift 1.09
#>          synthesis no synthesis Total
#> adapt            7            7    14
#> no adapt        10           13    23
#> Total           17           20    37
#> 
#> size 15, High:  expected under independence 2, observed 4, lift 1.71
#>          synthesis no synthesis Total
#> adapt            4            3     7
#> no adapt         8           21    29
#> Total           12           24    36
#> 
#> size 15, Low:  expected under independence 4, observed 5, lift 1.41
#>          synthesis no synthesis Total
#> adapt            5            5    10
#> no adapt         6           15    21
#> Total           11           20    31
#> 
#> size 16, High:  expected under independence 2, observed 2, lift 1.04
#>          synthesis no synthesis Total
#> adapt            2            7     9
#> no adapt         7           26    33
#> Total            9           33    42
#> 
#> size 16, Low:  expected under independence 7, observed 7, lift 1.02
#>          synthesis no synthesis Total
#> adapt            7            8    15
#> no adapt        14           17    31
#> Total           21           25    46
#> 
#> size 17, High:  expected under independence 2, observed 2, lift 0.98
#>          synthesis no synthesis Total
#> adapt            2            7     9
#> no adapt         8           27    35
#> Total           10           34    44
#> 
#> size 17, Low:  expected under independence 5, observed 6, lift 1.11
#>          synthesis no synthesis Total
#> adapt            6            9    15
#> no adapt         7           14    21
#> Total           13           23    36
#> 
#> size 18-19, High:  expected under independence 3, observed 3, lift 0.94
#>          synthesis no synthesis Total
#> adapt            3            7    10
#> no adapt        21           44    65
#> Total           24           51    75
#> 
#> size 18-19, Low:  expected under independence 17, observed 17, lift 1.02
#>          synthesis no synthesis Total
#> adapt           17           13    30
#> no adapt        18           15    33
#> Total           35           28    63
#> 
#> size 20, High:  expected under independence 3, observed 5, lift 1.87
#>          synthesis no synthesis Total
#> adapt            5            4     9
#> no adapt         6           22    28
#> Total           11           26    37
#> 
#> size 20, Low:  expected under independence 8, observed 9, lift 1.10
#>          synthesis no synthesis Total
#> adapt            9            7    16
#> no adapt        10           11    21
#> Total           19           18    37
#> 
#> size 21, High:  expected under independence 3, observed 5, lift 1.99
#>          synthesis no synthesis Total
#> adapt            5            1     6
#> no adapt        13           24    37
#> Total           18           25    43
#> 
#> size 21, Low:  expected under independence 10, observed 12, lift 1.24
#>          synthesis no synthesis Total
#> adapt           12           11    23
#> no adapt         7           15    22
#> Total           19           26    45
#> 
#> size 22, High:  expected under independence 2, observed 5, lift 2.59
#>          synthesis no synthesis Total
#> adapt            5            0     5
#> no adapt        12           27    39
#> Total           17           27    44
#> 
#> size 22, Low:  expected under independence 7, observed 9, lift 1.23
#>          synthesis no synthesis Total
#> adapt            9            9    18
#> no adapt         4           10    14
#> Total           13           19    32
#> 
#> size 23, High:  expected under independence 8, observed 9, lift 1.15
#>          synthesis no synthesis Total
#> adapt            9            3    12
#> no adapt        21           13    34
#> Total           30           16    46
#> 
#> size 23, Low:  expected under independence 9, observed 10, lift 1.09
#>          synthesis no synthesis Total
#> adapt           10           12    22
#> no adapt        10           16    26
#> Total           20           28    48
#> 
#> size 24, High:  expected under independence 4, observed 5, lift 1.25
#>          synthesis no synthesis Total
#> adapt            5            5    10
#> no adapt         9           16    25
#> Total           14           21    35
#> 
#> size 24, Low:  expected under independence 8, observed 10, lift 1.18
#>          synthesis no synthesis Total
#> adapt           10            7    17
#> no adapt         8           11    19
#> Total           18           18    36
#> 
#> size 25, High:  expected under independence 8, observed 10, lift 1.26
#>          synthesis no synthesis Total
#> adapt           10            4    14
#> no adapt        15           15    30
#> Total           25           19    44
#> 
#> size 25, Low:  expected under independence 15, observed 18, lift 1.19
#>          synthesis no synthesis Total
#> adapt           18           10    28
#> no adapt         8           12    20
#> Total           26           22    48
#> 
#> size 26, High:  expected under independence 4, observed 3, lift 0.78
#>          synthesis no synthesis Total
#> adapt            3            6     9
#> no adapt        12           14    26
#> Total           15           20    35
#> 
#> size 26, Low:  expected under independence 15, observed 17, lift 1.12
#>          synthesis no synthesis Total
#> adapt           17            8    25
#> no adapt         8            8    16
#> Total           25           16    41
# }
```
