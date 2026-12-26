# Compare sequence metrics across groups or periods

`compare_metrics()` computes the sequence metrics from
[`sequence_metrics()`](https://pak.dynasite.org/Nestimate/reference/sequence_metrics.md)
for each sequence and tests whether those metrics differ between groups
of people, across periods of the same people, or both with their
interaction. The [`print()`](https://rdrr.io/r/base/print.html) method
shows a table of means and test results,
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws those
results over the distributions, and
[`summary()`](https://rdrr.io/r/base/summary.html) returns the
underlying tables.

The unit of analysis is the actor. When an actor has several sequences
in one period, such as several sessions in a week, that actor enters
with their mean so one person with many sequences does not count
multiple times.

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

  The sequences to compare. It can be a network, a group of networks, an
  event log with actor, action, and usually time columns, or a wide
  table.

- group:

  The column holding each person's group, such as a condition or
  achievement level. The value must be the same in all sequences of a
  person, and the default is `NULL`.

- period:

  The column holding the period of each sequence, such as `"phase"` from
  [`mark_phases()`](https://pak.dynasite.org/Nestimate/reference/mark_phases.md).
  An event log is split by this column, and the default is `NULL`. When
  both `group` and `period` are `NULL`, a grouped network, also one from
  the tna package, is compared by its own groups: as periods when the
  same people appear in several of them, and as groups otherwise. A
  network grouped by two columns, one for group and one for period, is
  compared by both.

- indices:

  Names of the numeric metrics to compare, or `"all"`. The default is
  `NULL`, which selects `dominant_proportion`, `transition_rate`,
  `mean_spell_duration`, `longitudinal_entropy`, and `complexity_index`,
  plus `valid_n` when `period` is `NULL`.

- actor:

  The column identifying the person. The default is `NULL`, which uses
  the actor from the network or treats each sequence as its own person
  when there is none. Comparing periods requires an actor column. Naming
  a team here counts each team once by averaging its members' sequences.
  An event log is cut into sequences by `actor`, so team members should
  go in `session`; otherwise the team's events are read as one sequence.

- action:

  The action column of an event log. The default is `NULL`.

- time:

  The timestamp column of an event log. The default is `NULL`.

- cols:

  The state columns of a wide table. The default is `NULL`.

- adjust:

  The method passed to
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) for
  `p_adj`. The default is `"BH"`.

- ...:

  For `compare_metrics()`, extra arguments passed to
  [`sequence_metrics()`](https://pak.dynasite.org/Nestimate/reference/sequence_metrics.md),
  such as `burn_in` or `favorable`. The methods ignore these arguments.

- digits:

  For [`print()`](https://rdrr.io/r/base/print.html) and the `"report"`
  table, the number of decimal places for means and `F` statistics. The
  default is `2`.

- object:

  For [`summary()`](https://rdrr.io/r/base/summary.html), the result
  returned by `compare_metrics()`.

- table:

  For [`summary()`](https://rdrr.io/r/base/summary.html), which table to
  return: `"tests"` (default), `"means"`, `"pairs"`, `"report"`,
  `"data"`, `"raw"`, or `"meta"`. See Value for details.

- type:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), the
  chart style. `"anova"` (default) plots distributions with the mean
  beside them, the `F` test above, and brackets over differing pairs
  (Holm-adjusted `p` below `0.05`, up to six per metric); with both
  factors it draws an interaction plot connecting group means across
  periods. `"box"` draws boxplots across people with the mean as a white
  point. `"bar"` draws bars for the means. Intervals are 95%.

- ncol:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), the
  number of panel columns. The default is `3`.

## Value

An object holding the tables below as `x$tests`, `x$means`, and so on.
`summary(x, table = )` returns one table as a data frame. The object
also stores `metrics`, `group`, `period`, `actor`, `adjust`, and `steps`
(the mean observed positions per sequence in each period, or `NULL`
without `period`).

- `"tests"`: One row per metric and effect, with columns `metric`,
  `effect` (`"group"`, `"period"`, or `"group:period"`), `statistic`
  (`F`), `df1`, `df2`, `epsilon`, `p_value`, `p_adj`, and `eta_squared`.
  A metric with no variation has `NA`.

- `"means"`: One row per metric and cell, with `group`, `period`, `n`
  (people), `mean`, `sd`, `median`, and 95% bounds `ci_lower` and
  `ci_upper`. With `period`, the interval is the within-person interval
  (Morey, 2008), which suits comparisons between periods and whose width
  uses people present in every period.

- `"pairs"`: One row per metric and pair. With both factors,
  `comparison` names whether groups or periods are compared, and
  `within` names the period or group held fixed. Also includes `a`, `b`,
  `difference` (`b - a`), `ci_lower`, `ci_upper`, `statistic` (`t`),
  `df`, `p_value`, `p_adj`, and `hedges_g`.

- `"report"`: The printed test table as text, ready for
  [`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html). With one
  factor it includes each level's mean (SD); with both factors the means
  are in `"means"`.

- `"data"`: The tested values, one row per person (and per period with
  `period`), with `id`, `group`, `period`, and one column per metric.

- `"raw"`: One row per sequence before averaging, containing covariates
  and every metric from
  [`sequence_metrics()`](https://pak.dynasite.org/Nestimate/reference/sequence_metrics.md),
  including metrics not compared.

- `"meta"`: Sequence covariates alone (`actor`, `session`, `group`,
  metadata) aligned to the rows of `"raw"`.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
ggplot object.

## Details

### Statistical tests

- Groups: Welch's analysis of variance tests between-group differences
  without assuming equal variances. With two groups, it equals the
  squared Welch's `t` test.

- Periods: Repeated-measures analysis of variance compares each person
  against themselves. With three or more periods, degrees of freedom
  receive the Greenhouse-Geisser correction (`epsilon`). People missing
  from some periods contribute the periods they have; `epsilon` is
  estimated from those present in all periods, or set to the lower bound
  `1 / (periods - 1)` when there are too few of them to estimate it.

- Both: A mixed design tests the group effect between people using the
  mean across periods for people present in all periods. Averaging over
  only some periods would mix the group with the periods covered. The
  period effect, tested before the interaction enters, and the
  interaction are tested within people. The interaction asks whether
  groups change differently across periods.

`eta_squared` gives the share of variance explained by an effect. For
the group effect, it is a share of the between-person variance; for the
period effect and interaction, it is partial, a share of the variance of
the effect and its error. `p_adj` adjusts each effect across the metrics
tested. Pairwise comparisons use Welch's `t` test for two groups and the
paired `t` test for two periods, with Holm's correction within each
metric. With both factors, groups are compared within each period and
periods within each group.

`hedges_g` equals `(mean_b - mean_a) / s_pooled` times the small-sample
correction `1 - 3 / (4 * (n_a + n_b) - 9)`, keeping the sign of
`difference`. Here `s_pooled` is the pooled standard deviation of both
sets of values, ignoring pairing for periods so values remain comparable
across designs.

### Interpretation notes

Clusters formed from the sequences themselves differ by construction.
Their `F` and `p` values describe those clusters and are not evidence
that they exist.

Period and interaction tests pool variation across all groups, assuming
similar variance across groups. Unequal variances affect the interaction
most: it appears too often when a smaller group varies more, too rarely
when a larger group varies more, and somewhat too often when one of
several equal-sized groups varies far more than the others.

The tests compare means. Very short sequences produce few distinct
values on a metric, so inspect the boxplot before reading `F`. Most
metrics also depend on sequence length because longer sequences allow
more states. Groups or periods with different lengths can differ for
that reason alone. [`print()`](https://rdrr.io/r/base/print.html) shows
mean steps per period, and `valid_n` can be compared as a metric.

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
