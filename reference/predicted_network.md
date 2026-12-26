# Predict the transition network at a value of a covariate

`predicted_network()` computes the transition network expected by a
[`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)
model at a chosen covariate value. For example, it can represent the
expected transition network for students with high achievement. The
result is a network like that of
[`build_tna()`](https://pak.dynasite.org/Nestimate/reference/build_tna.md),
so it can be plotted and inspected with the same tools.

## Usage

``` r
predicted_network(x, term = NULL, value = NULL)
```

## Arguments

- x:

  A fitted model object returned by
  [`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md).
  With `mixed = TRUE`, the returned network represents a typical actor
  and unit with random effects set to zero.

- term:

  A character string naming the covariate to fix, or `NULL` to average
  fitted probabilities across the observed data. When `term` is `NULL`
  on a maximum-likelihood model without covariates, the result matches
  the TNA network.

- value:

  The target value or values for `term`, given as numbers or factor
  levels. A single value returns one network, whereas multiple values or
  `NULL` return a grouped network object with one network per value;
  omitting `value` uses the 25th and 75th percentiles (`p25` and `p75`)
  of a numeric covariate over the fitted transitions, or all levels for
  factors, and named values label the resulting networks.

## Value

For a single value or when `term` is `NULL`, the function returns a
relative network object containing the predicted transition
probabilities. For multiple values, it returns a grouped network object
with labels such as `"achievement: p25 (0.268)"` or `"week = 12"`. Both
forms can be drawn with
[`plot()`](https://rdrr.io/r/graphics/plot.default.html).

Any starting state that is never left, or whose departures never include
the requested level, receives a row of zeros and is recorded in
`params$unavailable_rows`. When the model was fitted on an htna network,
the result is one too: each state keeps its party, such as human or AI,
and the network can be drawn with `htna::plot_htna()`.

## Details

### Standardization and covariates

Building a network from a subset of students alone would also reflect
other differences, such as the week of the course. This function holds
all other covariates at their observed values and changes only the
chosen covariate. It allows only for covariates that are in the model,
and the output does not include uncertainty intervals; use
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
for intervals and contrasts.

### Averaging procedure

For each starting state, `term` is set to the requested value across
transitions leaving that state, and the model predicts next-state
probabilities. Averaging those predictions across transitions implements
standardization, also known as g-computation (Robins, 1986). Longer
sequences with more transitions carry greater weight in the average.

## References

Robins, J. (1986). A new approach to causal inference in mortality
studies with a sustained exposure period. *Mathematical Modelling*, 7,
1393-1512.
[doi:10.1016/0270-0255(86)90088-6](https://doi.org/10.1016/0270-0255%2886%2990088-6)

## See also

[`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)
to fit the model;
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
for the differences between two values, with intervals.

## Examples

``` r
net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
                  time = "Time")
fit <- transition_regression(net, covariates = "Achiever", actor = "Group")
# the expected network if every sequence came from a high achiever
predicted_network(fit, term = "Achiever", value = "High")
#> Transition Network (relative probabilities) [directed]
#>   Weights: [0.001, 0.575]  |  mean: 0.115
#> 
#>   Strongest edges (10 of 78):
#>    from      to        weight
#>    synthesis consensus 0.575 
#>    cohesion  consensus 0.536 
#>    adapt     consensus 0.517 
#>    discuss   consensus 0.425 
#>    monitor   discuss   0.370 
#>    consensus plan      0.364 
#>    emotion   consensus 0.336 
#>    plan      plan      0.328 
#>    emotion   cohesion  0.326 
#>    plan      consensus 0.294  
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix.
```
