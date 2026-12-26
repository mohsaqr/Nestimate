# Likelihood and coefficients of a transition regression

[`logLik()`](https://rdrr.io/r/stats/logLik.html) computes the
multinomial log-likelihood of a fitted transition regression summed over
origin states, which [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
[`BIC()`](https://rdrr.io/r/stats/AIC.html) use.
[`nobs()`](https://rdrr.io/r/stats/nobs.html) returns the number of
transitions used in the fit.
[`coef()`](https://rdrr.io/r/stats/coef.html) returns the estimated
regression coefficients in one tidy table.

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

  A fitted model from
  [`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md).
  A mixed fit (`mixed = TRUE`) has coefficients and a number of
  transitions but no multinomial log-likelihood, so
  [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`AIC()`](https://rdrr.io/r/stats/AIC.html), and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) cannot be used on it.
  Compare it with other models with
  [`transition_cv()`](https://pak.dynasite.org/Nestimate/reference/transition_cv.md).

- ...:

  Unused additional arguments passed to the generic methods.

## Value

- [`logLik()`](https://rdrr.io/r/stats/logLik.html): A `logLik` object
  with `df` set to the sum of estimated parameters and `nobs` set to the
  number of transitions.

- [`nobs()`](https://rdrr.io/r/stats/nobs.html): An integer giving the
  number of transitions.

- [`coef()`](https://rdrr.io/r/stats/coef.html): A data frame with one
  row per estimated coefficient and columns `from` (origin state), `to`
  (destination), `baseline` (reference destination for the logit),
  `term`, and `estimate` (on the logit scale). Origin states with a
  single destination contribute no rows.

## Details

For a transition regression fit, the log-likelihood sums the log fitted
probability of each observed destination across all transitions. Because
it is unpenalised under every estimator, fits whose origin states use
different estimators remain on a common likelihood scale.

The degrees of freedom count every coefficient determined by the data,
so a duplicate covariate adds none. When an origin state uses a
penalised or bias-reduced estimator, that count overstates model
freedom, so [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
[`BIC()`](https://rdrr.io/r/stats/AIC.html) are approximate, and
[`logLik()`](https://rdrr.io/r/stats/logLik.html) gives a warning that
names these states. Because transitions within one actor are not
independent and [`BIC()`](https://rdrr.io/r/stats/AIC.html) uses
transition count as sample size, it favours smaller models more than an
actor-level sample size would. Compare models whose conclusions matter
with a method that accounts for clustering.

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
