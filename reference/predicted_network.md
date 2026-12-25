# Predict the transition network at a value of a covariate

`predicted_network()` returns the network that a
[`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)
expects at a chosen value of a covariate, for example the network of
students with high achievement. The result is a network like that of
[`build_tna()`](https://pak.dynasite.org/Nestimate/reference/build_tna.md)
and can be drawn and inspected in the same way.

## Usage

``` r
predicted_network(x, term = NULL, value = NULL)
```

## Arguments

- x:

  A fitted model from
  [`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md).
  With `mixed = TRUE` the network is that of a typical actor and unit,
  with the random effects at zero.

- term:

  Character or `NULL`. The covariate to set. `NULL` averages the fitted
  probabilities over the data, which for a model without covariates
  fitted by maximum likelihood is the TNA network.

- value:

  The value(s) `term` is set to: numbers, or levels for a factor. One
  value gives one network. Several, or none, give a `netobject_group`
  with one network per value; without values, a numeric covariate is set
  to its 25th and 75th percentile over the transitions the model is
  fitted on (named `p25` and `p75`), and a factor to each of its levels,
  one network per level. Named values name the networks.

## Value

For one value, or without `term`, a `netobject` (method `"relative"`)
whose weights are the predicted probabilities; for several values, a
`netobject_group` of them, named like `"achievement: p25 (0.268)"` or
`"week = 12"`. [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
draws either. A state that is never left, or whose departures never have
the requested level, has a row of zeros and is listed in
`params$unavailable_rows`. When the model was fitted on an htna network,
the result is one too: each state keeps its party, such as human or AI,
and `htna::plot_htna()` draws it.

## Details

A network built only from the students with high achievement would also
reflect anything else in which they differ, such as the week of the
course. The predicted network holds the other covariates of the model at
the values that were observed for everyone. It changes one covariate and
leaves the rest as they are. It allows only for covariates that are in
the model, and it carries no intervals;
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
gives them.

For each state, the covariate is set to the chosen value in every
transition that leaves the state, the model predicts the probabilities
of the next state, and these are averaged over the transitions. This is
called standardization or g-computation (Robins, 1986). Sequences with
more transitions weigh more in the average.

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
