# Compare two tables of transition effects

`effects_agreement()` measures how far two
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
tables lead to the same conclusions about the transitions they share. It
answers two common questions: whether the results depend on the random
resamples, by comparing two runs with different seeds, and whether they
depend on how a covariate is coded, for example as a score or in groups.
Each row of the result is one contrast.

## Usage

``` r
effects_agreement(a, b)

# S3 method for class 'net_effects_agreement'
print(x, digits = 2L, ...)
```

## Arguments

- a, b:

  Two `net_transition_effects` tables. Two tables of one contrast each
  are compared directly, also when their terms differ (one covariate
  coded two ways); otherwise each contrast of `a` is compared with the
  same term and values in `b`, one row per contrast, with `term`,
  `reference` and `comparison` first.

- x:

  For the [`print()`](https://rdrr.io/r/base/print.html) method: the
  result of `effects_agreement()`.

- digits:

  For the [`print()`](https://rdrr.io/r/base/print.html) method:
  decimals shown. Default `2`.

- ...:

  Ignored.

## Value

A data frame of class `net_effects_agreement` with one row per contrast:

- `term`, `reference`, `comparison`:

  The covariate and its two values, when several contrasts are compared.

- `compared`:

  The number of transitions present in both tables with a difference and
  an interval in both. All other columns use these.

- `correlation`:

  The correlation between the differences of the two tables, from -1 to
  1.

- `same_sign`:

  The share of transitions whose differences have the same sign, from 0
  to 1.

- `excludes_zero_a`, `excludes_zero_b`, `excludes_zero_both`:

  The number of transitions whose interval excludes zero in `a`, in `b`
  and in both.

- `opposite`:

  The number of transitions whose intervals exclude zero in both tables
  but in opposite directions. Any value above 0 is a contradiction
  between the tables.

- `same_verdict`:

  The share of transitions on which the tables agree whether the
  interval excludes zero, from 0 to 1.

- `max_limit_diff`, `mean_limit_diff`:

  The largest and the mean absolute difference between the limits of the
  intervals, as probabilities.

[`print()`](https://rdrr.io/r/base/print.html) shows one line per
measure and one column per contrast, rounded to `digits` decimals.

## Details

Good agreement shows as a correlation and a `same_verdict` close to 1,
no `opposite` transitions, and small differences between the limits. Two
runs of one model share their point estimates, so their correlation is 1
(missing when all differences are equal), and only the measures of the
intervals are informative. Agreement shows that the results are stable
against that choice. It does not show that they are correct.

## See also

[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
for the tables that are compared.

## Examples

``` r
net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
                  time = "Time")
fit <- transition_regression(net, covariates = "Achiever", actor = "Group")
set.seed(1)
a <- transition_effects(fit, term = "Achiever", values = c("Low", "High"), iter = 20)
set.seed(2)
b <- transition_effects(fit, term = "Achiever", values = c("Low", "High"), iter = 20)
# two seeds: only the limits of the intervals can differ (20 resamples for speed)
effects_agreement(a, b)
#> Agreement of two transition effects tables
#> 
#>  measure                        a against b
#>  transitions compared           46         
#>  correlation of the differences 1.00       
#>  share with the same sign       1.00       
#>  intervals excluding zero in a  25         
#>  intervals excluding zero in b  25         
#>  excluding zero in both         24         
#>  of those, opposite signs       0          
#>  share with the same verdict    0.96       
#>  largest change of a limit      0.03       
#>  mean change of a limit         0.01       
```
