# Compare two tables of transition effects

`effects_agreement()` measures how far two
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
tables lead to the same conclusions about the transitions they share.
Researchers use it to check stability across random resamples run with
different seeds. They also use it to check whether results change when a
covariate is coded in another way, such as a score or groups. Each row
of the returned table summarizes one contrast.

## Usage

``` r
effects_agreement(a, b)

# S3 method for class 'net_effects_agreement'
print(x, digits = 2L, ...)
```

## Arguments

- a, b:

  Two tables produced by
  [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
  that contain the contrasts to compare. When both tables hold only one
  contrast, the function compares them directly even if their terms
  differ, such as one covariate coded two ways. When either table holds
  several contrasts, each contrast in `a` is matched to the same `term`,
  `reference`, and `comparison` in `b`, and the result places those
  three columns first. A contrast of `a` that `b` does not have is left
  out.

- x:

  The result object returned by `effects_agreement()`, passed to the
  [`print()`](https://rdrr.io/r/base/print.html) method.

- digits:

  The number of decimal places shown when
  [`print()`](https://rdrr.io/r/base/print.html) formats non-count
  measures, with a default of `2`. Changing this value only alters how
  rounded numbers are displayed.

- ...:

  Additional arguments that are ignored by
  [`print()`](https://rdrr.io/r/base/print.html).

## Value

The function returns a data frame with one row per compared contrast.

- `term`, `reference`, `comparison`: The covariate and its two compared
  values, included when several contrasts are compared.

- `compared`: The number of transitions present in both tables with a
  difference and an interval in both, which all remaining columns use.

- `correlation`: The correlation between the differences in the two
  tables, ranging from `-1` to `1`.

- `same_sign`: The share of compared transitions whose differences have
  the same sign, from `0` to `1`.

- `excludes_zero_a`, `excludes_zero_b`, `excludes_zero_both`: The counts
  of transitions whose interval excludes zero in `a`, in `b`, and in
  both tables.

- `opposite`: The count of transitions whose intervals exclude zero in
  both tables with opposite signs, where any value above `0` signals a
  contradiction.

- `same_verdict`: The share of compared transitions where both tables
  agree on whether the interval excludes zero, from `0` to `1`.

- `max_limit_diff`, `mean_limit_diff`: The largest and the mean absolute
  difference between the interval limits of the two tables, expressed as
  probabilities.

Calling [`print()`](https://rdrr.io/r/base/print.html) displays one row
per measure and one column per contrast, rounded to `digits` decimals.

## Details

Strong agreement appears as a correlation and a `same_verdict` near `1`,
an `opposite` count of `0`, and small differences between the interval
limits of the two tables. When you compare two runs from the same fitted
model, both tables share the same point estimates. Their correlation is
therefore `1`, or missing when all differences are equal, so only the
interval measures are informative. Agreement shows that conclusions hold
up under that choice, not that they are correct.

## See also

[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
for creating the tables that this function compares.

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
