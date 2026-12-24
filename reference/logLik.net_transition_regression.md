# Likelihood and coefficients of a transition regression

[`logLik()`](https://rdrr.io/r/stats/logLik.html) gives the multinomial
log-likelihood of the fitted model, summed over the origin states;
[`AIC()`](https://rdrr.io/r/stats/AIC.html) and
[`BIC()`](https://rdrr.io/r/stats/AIC.html) are computed from it.
[`nobs()`](https://rdrr.io/r/stats/nobs.html) gives the number of
transitions and [`coef()`](https://rdrr.io/r/stats/coef.html) the
coefficients as one tidy table.

## Usage

``` r
# S3 method for class 'net_transition_mixed'
coef(object, ...)

# S3 method for class 'net_transition_mixed'
nobs(object, ...)

# S3 method for class 'net_transition_mixed'
logLik(object, ...)

# S3 method for class 'net_transition_regression'
logLik(object, ...)

# S3 method for class 'net_transition_regression'
nobs(object, ...)

# S3 method for class 'net_transition_regression'
coef(object, ...)
```

## Arguments

- object:

  A `net_transition_regression` from
  [`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md).

- ...:

  Unused.

## Value

[`logLik()`](https://rdrr.io/r/stats/logLik.html): an object of class
`logLik` with attributes `df` (the number of coefficients) and `nobs`
(the number of transitions).
[`nobs()`](https://rdrr.io/r/stats/nobs.html): an integer.
[`coef()`](https://rdrr.io/r/stats/coef.html): a data frame with one row
per coefficient and columns `from` (origin state), `to` (destination),
`baseline` (the destination the logit is taken against), `term` and
`estimate` (on the logit scale); origin states with a single destination
have no rows.

## Details

The log-likelihood is the sum, over the transitions, of the log fitted
probability of the destination that occurred. It is unpenalised under
every estimator, so models whose origin states use different estimators
are on one scale. Its `df` counts every coefficient the data determine,
so a covariate that repeats another adds none. For an origin state
fitted with the penalised or the bias-reduced estimator that count
overstates the model's freedom, so
[`AIC()`](https://rdrr.io/r/stats/AIC.html) and
[`BIC()`](https://rdrr.io/r/stats/AIC.html) are then approximate:
[`logLik()`](https://rdrr.io/r/stats/logLik.html) warns with class
`nestimate_penalized_df` and names the states. Transitions of one actor
are not independent; [`BIC()`](https://rdrr.io/r/stats/AIC.html) uses
the number of transitions as the sample size, which favours smaller
models more than the number of actors would. Compare models whose
conclusions matter with a method that respects the clustering.

## See also

[`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)

## Examples

``` r
net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
                  time = "Time")
fit <- transition_regression(net, covariates = "progress", actor = "Group")
logLik(fit)
#> 'log Lik.' -42633.35 (df=138)
AIC(fit)
#> [1] 85542.7
head(coef(fit))
#>    from         to baseline        term   estimate
#> 1 adapt  consensus cohesion (Intercept)  0.7203909
#> 2 adapt coregulate cohesion (Intercept) -2.1545699
#> 3 adapt    discuss cohesion (Intercept) -1.6301818
#> 4 adapt    emotion cohesion (Intercept) -0.4892369
#> 5 adapt    monitor cohesion (Intercept) -1.4369237
#> 6 adapt       plan cohesion (Intercept) -3.4064306
```
