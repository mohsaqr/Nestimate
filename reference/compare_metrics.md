# Compare sequence metrics between groups, across periods, or both

`compare_metrics()` computes the
[`sequence_metrics()`](https://pak.dynasite.org/Nestimate/reference/sequence_metrics.md)
of every sequence and tests whether they differ between groups of people
(`group`), between periods of the same people (`period`), or both, with
the interaction of the two.
[`print()`](https://rdrr.io/r/base/print.html) shows a table of means
and tests, [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
draws them over the distributions, and
[`summary()`](https://rdrr.io/r/base/summary.html) returns the tables.

The unit of analysis is the actor. An actor with several sequences in
one period (several sessions in a week) enters with their mean, so a
person with many sequences does not count many times.

## Usage

``` r
compare_metrics(
  x,
  group = NULL,
  period = NULL,
  indices = NULL,
  actor = NULL,
  action = NULL,
  time = NULL,
  cols = NULL,
  adjust = "BH",
  ...
)

# S3 method for class 'net_metric_comparison'
print(x, digits = 2L, ...)

# S3 method for class 'net_metric_comparison'
summary(
  object,
  table = c("tests", "means", "pairs", "report", "data", "raw", "meta"),
  digits = 2L,
  ...
)

# S3 method for class 'net_metric_comparison'
plot(x, type = c("anova", "box", "bar"), ncol = 3L, ...)
```

## Arguments

- x:

  The sequences, in any form
  [`sequence_metrics()`](https://pak.dynasite.org/Nestimate/reference/sequence_metrics.md)
  accepts: a network or a group of networks, an event log (with `actor`,
  `action` and usually `time`) or a wide table.

- group:

  The column holding each person's group (a condition, an achievement
  level). It must be the same in all sequences of a person. Default
  `NULL`.

- period:

  The column holding the period of each sequence, such as `"phase"` from
  [`mark_phases()`](https://pak.dynasite.org/Nestimate/reference/mark_phases.md).
  An event log is split by it. Default `NULL`. With neither `group` nor
  `period`, a grouped network (or a `group_tna`) is compared by its own
  groups: as periods when the same people are in several of them, as
  groups otherwise. One grouped by two columns, a group and a period, is
  compared by both.

- indices:

  The numeric metrics to compare, by name, or `"all"`. Default `NULL`,
  which takes `dominant_proportion`, `transition_rate`,
  `mean_spell_duration`, `longitudinal_entropy` and `complexity_index`,
  and without `period` also `valid_n`, the number of observed positions.

- actor:

  The column identifying the person. Default `NULL`: the actor the
  network was built with, or every sequence its own person when there is
  none. `period` needs one. Name a team here to count each team once:
  the sequences of its members are averaged. An event log is cut into
  sequences by `actor`, so there the member goes in `session`, otherwise
  the events of a team are read as one sequence.

- action, time, cols:

  As in
  [`sequence_metrics()`](https://pak.dynasite.org/Nestimate/reference/sequence_metrics.md).
  Default `NULL`.

- adjust:

  The method of
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) for
  `p_adj`. Default `"BH"`.

- ...:

  For `compare_metrics()`: further arguments of
  [`sequence_metrics()`](https://pak.dynasite.org/Nestimate/reference/sequence_metrics.md),
  such as `burn_in` or `favorable`. Ignored by the methods.

- digits:

  For [`print()`](https://rdrr.io/r/base/print.html) and the `"report"`
  table: the decimals of means and F values. Default `2`.

- object:

  For [`summary()`](https://rdrr.io/r/base/summary.html): the result of
  `compare_metrics()`.

- table:

  For [`summary()`](https://rdrr.io/r/base/summary.html): `"tests"`
  (default), `"means"`, `"pairs"`, `"report"`, `"data"`, `"raw"` or
  `"meta"`; see *Value*.

- type:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html).
  `"anova"` (default) draws, for groups or periods, the distribution
  with the mean written beside it, the F test above it and a bracket
  over each pair that differs (Holm-adjusted p below 0.05, at most six);
  with both factors it is the interaction plot, the means of each group
  connected over the periods. `"box"` draws the distribution over people
  as boxplots, with the mean as a white point. `"bar"` draws the means
  as bars. Intervals are 95%.

- ncol:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html): the
  number of columns of panels. Default `3`.

## Value

An object of class `net_metric_comparison`. It holds the tables below,
as `x$tests`, `x$means` and so on; `summary(x, table = )` returns one as
a plain data frame. Beside them it keeps the settings `metrics` (the
metrics compared), `group`, `period`, `actor` and `adjust`, and `steps`,
the mean number of observed positions per sequence in each period
(`NULL` without `period`). The tables:

- `"tests"`:

  One row per metric and effect: `metric`, `effect` (`"group"`,
  `"period"` or `"group:period"`), `statistic` (F), `df1`, `df2`,
  `epsilon`, `p_value`, `p_adj` and `eta_squared`. A metric that does
  not vary has `NA`.

- `"means"`:

  One row per metric and cell: `group` and `period` (those compared),
  `n` (people), `mean`, `sd`, `median`, and the 95% interval `ci_lower`,
  `ci_upper`. With `period` the interval is the within-person one (Morey
  2008), which suits comparisons between periods; its width comes from
  the people present in every period.

- `"pairs"`:

  One row per metric and pair. With both factors `comparison` says
  whether groups or periods are compared and `within` the period or
  group they are compared in. Then `a`, `b`, `difference` (`b - a`),
  `ci_lower`, `ci_upper`, `statistic` (t), `df`, `p_value`, `p_adj` and
  `hedges_g`.

- `"report"`:

  The printed table of tests, formatted as text, ready for
  [`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html). With one
  factor it includes the mean (SD) of every level; with both the means
  are in `"means"`.

- `"data"`:

  The values tested: one row per person, and per period with `period`,
  with `id`, the `group` and `period` compared and a column per metric.

- `"raw"`:

  One row per sequence, before any averaging: its covariates and then
  every metric of
  [`sequence_metrics()`](https://pak.dynasite.org/Nestimate/reference/sequence_metrics.md),
  also those not compared.

- `"meta"`:

  The covariates of the sequences alone (actor, session, group,
  metadata), in the rows of `"raw"`.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
ggplot.

## Tests

- Groups:

  Welch's analysis of variance, which does not assume equal variances;
  with two groups it is Welch's t test squared.

- Periods:

  Repeated-measures analysis of variance: each person is compared with
  themselves. With three or more periods the degrees of freedom carry
  the Greenhouse-Geisser correction (column `epsilon`). People missing
  from some periods contribute the periods they have; `epsilon` is
  estimated from those present in all, and is its lower bound,
  `1 / (periods - 1)`, when there are none to estimate it from.

- Both:

  A mixed design. The group effect is tested between people, on the mean
  over the periods of each person present in all of them: a mean over
  some periods would mix the group with the periods it covers. The
  period effect, tested before the interaction enters, and the
  interaction are tested within people. The interaction asks whether the
  groups change differently.

`eta_squared` is the share of variance an effect accounts for: between
people for the group effect, and partial (of the effect and its error)
for the period effect and the interaction. `p_adj` corrects each effect
for the number of metrics tested. The pairwise table compares two groups
with Welch's t test and two periods with the paired t test, with Holm's
correction within each metric; with both factors the groups are compared
within each period and the periods within each group. `hedges_g` is
`(mean_b - mean_a) / s_pooled` times the small-sample correction
`1 - 3 / (4 * (n_a + n_b) - 9)`, with the same sign as `difference`;
`s_pooled` is the pooled standard deviation of the two sets of values,
for periods too (the pairing is ignored), so that it is comparable
between the two designs.

Clusters found from the sequences themselves differ by construction, so
their F and p describe the clusters and are not evidence that they
exist.

The period and interaction tests pool the variation of all groups, as
every mixed analysis of variance does, and so assume that the groups
vary to a similar degree. Where they do not, the interaction is affected
most: it is found too often when a smaller group varies more, too rarely
when a larger one does, and somewhat too often when one of several
groups of equal size varies far more than the others.

The tests compare means. A metric of very short sequences takes few
distinct values; look at its boxplot before reading its F. Most metrics
also depend on the length of the sequence (a longer one has room for
more states), so periods or groups with sequences of different length
can differ for that reason alone;
[`print()`](https://rdrr.io/r/base/print.html) shows the mean steps per
period, and `valid_n` can be compared as a metric.

## References

Welch, B. L. (1951). On the comparison of several mean values: an
alternative approach. *Biometrika*, 38(3/4), 330-336.

Greenhouse, S. W., & Geisser, S. (1959). On methods in the analysis of
profile data. *Psychometrika*, 24(2), 95-112.

Morey, R. D. (2008). Confidence intervals from normalized data: A
correction to Cousineau (2005). *Tutorials in Quantitative Methods for
Psychology*, 4(2), 61-64.

## See also

[`sequence_metrics()`](https://pak.dynasite.org/Nestimate/reference/sequence_metrics.md)
for the metrics and their permutation comparison,
[`mark_phases()`](https://pak.dynasite.org/Nestimate/reference/mark_phases.md)
for periods.

## Examples

``` r
# groups of people
groups <- compare_metrics(group_regulation_long, group = "Achiever",
                          actor = "Actor", action = "Action", time = "Time")
groups
#> Sequence metrics by Achiever
#>   2,000 cases (one per Actor): High 1,000, Low 1,000
#>   Achiever: Welch ANOVA
#> 
#> Mean (SD) and test
#>  Metric               High         Low          F     df        p      p adj.
#>  valid n              13.72 (7.50) 13.81 (7.42) 0.07  1, 1997.7 0.785  0.942 
#>  dominant proportion  0.36 (0.13)  0.37 (0.14)  0.25  1, 1967.9 0.620  0.930 
#>  transition rate      0.86 (0.15)  0.82 (0.17)  29.86 1, 1964.5 <0.001 <0.001
#>  mean spell duration  1.16 (0.21)  1.23 (0.28)  33.68 1, 1863.5 <0.001 <0.001
#>  longitudinal entropy 0.67 (0.17)  0.68 (0.19)  1.43  1, 1975.5 0.232  0.464 
#>  complexity index     0.67 (0.11)  0.67 (0.12)  0.00  1, 1979.0 0.976  0.976 
#>  eta sq.
#>  0.000  
#>  0.000  
#>  0.015  
#>  0.017  
#>  0.001  
#>  0.000  
#> 
#> p adj.: BH over the metrics. Pairwise comparisons: summary(x, table = "pairs")
plot(groups)


# a grouped network is compared by its own groups
courses <- build_network(group_regulation_long, actor = "Actor",
                         action = "Action", time = "Time",
                         group = "Course", method = "relative")
compare_metrics(courses)
#> Sequence metrics by Course
#>   2,000 cases (one per Actor): A 900, B 700, C 400
#>   Course: Welch ANOVA
#> 
#> Mean (SD) and test
#>  Metric               A            B            C            F     df       
#>  valid n              13.77 (7.55) 13.75 (7.46) 13.79 (7.28) 0.00  2, 1059.5
#>  dominant proportion  0.36 (0.13)  0.37 (0.14)  0.36 (0.14)  0.15  2, 1024.7
#>  transition rate      0.86 (0.16)  0.83 (0.17)  0.83 (0.17)  11.80 2, 1026.4
#>  mean spell duration  1.16 (0.22)  1.23 (0.30)  1.21 (0.23)  13.65 2, 1033.4
#>  longitudinal entropy 0.67 (0.17)  0.68 (0.19)  0.69 (0.18)  1.23  2, 1031.9
#>  complexity index     0.67 (0.11)  0.67 (0.11)  0.67 (0.11)  0.29  2, 1037.1
#>  p      p adj. eta sq.
#>  0.996  0.996  0.000  
#>  0.862  0.996  0.000  
#>  <0.001 <0.001 0.011  
#>  <0.001 <0.001 0.014  
#>  0.294  0.588  0.001  
#>  0.752  0.996  0.000  
#> 
#> p adj.: BH over the metrics. Pairwise comparisons: summary(x, table = "pairs")

# periods of the same people, and both
phased <- mark_phases(group_regulation_long, actor = "Actor",
                      time = "Time", n = 2, labels = c("early", "late"))
both <- compare_metrics(phased, group = "Achiever", period = "phase",
                        actor = "Actor", action = "Action", time = "Time",
                        indices = c("transition_rate", "complexity_index"))
both
#> Sequence metrics by Achiever and phase
#>   2,000 cases (one per Actor): High 1,000, Low 1,000
#>   2 periods; 2,000 cases in all of them
#>   mean steps per sequence: early 6.6, late 7.1
#>   Achiever: Welch ANOVA on the cases in all periods; phase and interaction: repeated-measures ANOVA
#> 
#> Mean (SD)
#>  Metric           Achiever early       late       
#>  transition rate  High     0.86 (0.18) 0.87 (0.18)
#>  transition rate  Low      0.84 (0.21) 0.81 (0.23)
#>  complexity index High     0.54 (0.23) 0.59 (0.17)
#>  complexity index Low      0.55 (0.23) 0.58 (0.19)
#> 
#> Tests
#>  Metric           Effect           F     df        p      p adj. eta sq.
#>  transition rate  Achiever         39.27 1, 1698.8 <0.001 <0.001 0.022  
#>  transition rate  phase            2.68  1, 1756   0.102  0.102  0.002  
#>  transition rate  Achiever x phase 4.16  1, 1756   0.042  0.042  0.002  
#>  complexity index Achiever         0.14  1, 1997.2 0.712  0.712  0.000  
#>  complexity index phase            96.56 1, 1998   <0.001 <0.001 0.046  
#>  complexity index Achiever x phase 8.91  1, 1998   0.003  0.006  0.004  
#> 
#> p adj.: BH over the metrics. Pairwise comparisons: summary(x, table = "pairs")
summary(both, table = "pairs")
#>             metric comparison within     a    b   difference    ci_lower
#> 1  transition_rate      group  early  High  Low -0.027087518 -0.04546857
#> 2  transition_rate      group   late  High  Low -0.056822582 -0.07538110
#> 3  transition_rate     period   High early late  0.002800236 -0.01347373
#> 4  transition_rate     period    Low early late -0.023937552 -0.04378524
#> 5 complexity_index      group  early  High  Low  0.008713282 -0.01164532
#> 6 complexity_index      group   late  High  Low -0.014914847 -0.03068622
#> 7 complexity_index     period   High early late  0.050711758  0.04002715
#> 8 complexity_index     period    Low early late  0.027083628  0.01580545
#>        ci_upper  statistic       df      p_value        p_adj    hedges_g
#> 1 -0.0087064685 -2.8903554 1728.283 3.896093e-03 1.168828e-02 -0.13758686
#> 2 -0.0382640605 -6.0050638 1801.160 2.307958e-09 9.231830e-09 -0.27477481
#> 3  0.0190742071  0.3377188  868.000 7.356567e-01 7.356567e-01  0.01629261
#> 4 -0.0040898661 -2.3670656  888.000 1.814335e-02 3.628670e-02 -0.11296593
#> 5  0.0290718805  0.8393541 1997.192 4.013711e-01 4.013711e-01  0.03752297
#> 6  0.0008565255 -1.8546558 1977.415 6.379417e-02 1.275883e-01 -0.08291159
#> 7  0.0613963667  9.3137505  999.000 7.632103e-20 3.052841e-19  0.24735167
#> 8  0.0383618071  4.7124033  999.000 2.794744e-06 8.384231e-06  0.12875152
plot(both, type = "bar")

```
