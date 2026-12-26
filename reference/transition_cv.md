# Compare transition regressions on held-out actors

`transition_cv()` compares fitted transition regression models by how
well each one predicts transitions for actors it did not see during
fitting. Each model is refitted with one fold of actors held out, then
scored using log loss on those held-out transitions. Standard
information criteria such as [`AIC()`](https://rdrr.io/r/stats/AIC.html)
and [`BIC()`](https://rdrr.io/r/stats/AIC.html) assume transitions are
independent, so comparing models this way respects the clustering of
transitions within actors.

## Usage

``` r
transition_cv(..., folds = 10L, iter = 2000L, level = 0.95, epsilon = 1e-06)
```

## Arguments

- ...:

  Two or more transition regression fits of the same transitions with
  the same `actor`, named or unnamed. The first fit serves as the
  reference for the log-loss differences. There is no default.

- folds:

  An integer between 2 and the number of actors that sets how many
  groups actors are split into for cross-validation. The default is
  `10`. Changing it changes how much training data each refit receives
  and how many times each model is refitted.

- iter:

  An integer giving the number of actor resamples used to build the
  uncertainty interval for each difference. The default is `2000`.
  Larger values reduce Monte Carlo variation in the interval endpoints.

- level:

  A numeric value between 0 and 1 giving the nominal coverage of the
  difference interval. The default is `0.95`. Higher values widen the
  interval.

- epsilon:

  A numeric floor applied to predicted probabilities before taking
  logarithms in the log loss. The default is `1e-6`. Changing it alters
  the penalty assigned to very unlikely or unseen transitions.

## Value

A data frame with one row per model and these columns:

- `model`: Label for the fitted model.

- `parameters`: Total parameter count for the fit.

- `transitions`: Number of held-out transitions evaluated.

- `actors`: Number of distinct actors in the data.

- `log_loss`: Mean log loss per held-out transition; lower is better.

- `floored`: Count of held-out transitions whose predicted probability
  was strictly less than `epsilon`.

- `difference`: Mean log loss minus that of the first model; negative
  values mean better performance than the first model.

- `lower`: Lower bound of the interval for `difference`, or `NA` for the
  first model.

- `upper`: Upper bound of the interval for `difference`, or `NA` for the
  first model.

- `excludes_zero`: Logical indicator of whether the interval excludes
  zero (`lower > 0 | upper < 0`), or `NA` for the first model.

## Details

Actors are the resampling unit because transitions from the same actor
are not independent. The function assigns actors at random to `folds`
groups of nearly equal size, using one assignment for every model so
comparisons are paired. Call
[`set.seed()`](https://rdrr.io/r/base/Random.html) beforehand if you
want the fold assignment to repeat.

For each fold, every model is refitted on the remaining actors and
predicts the destination of each transition made by the held-out actors.
With `estimator = "auto"`, the estimator of each origin state is chosen
again on each training set so held-out actors do not influence it. Log
loss is minus the mean log predicted probability of the observed
destination, so lower values indicate better prediction.

Any destination never seen from an origin state in a training fold
receives a predicted probability of zero. The same happens for any
destination at a categorical covariate value that did not appear for
that origin state in the training fold. Before computing log loss,
predicted probabilities are floored at `epsilon` using
`pmax(p, epsilon)`.

To judge whether one model predicts better across actors than the first
model, the function computes the difference in log loss for each actor's
held-out transitions. It then resamples actors with replacement `iter`
times from those held-out losses, without refitting, to form a
percentile interval at `level`. The interval treats the fold assignment
as fixed.

### Mixed models and edge cases

A mixed fit (`transition_regression(mixed = TRUE)`) is refitted on each
training fold. Because a held-out actor has no observed training history
for its random intercepts, each destination probability is averaged over
1,000 draws from the fitted normal distribution rather than evaluated at
zero. All mixed models share the same draws, so two identical models
have a difference of exactly zero. Their parameter count sums the fixed
effects and the standard deviations.

If a refit has no model for an origin state because no covariate varies
among its departures, it predicts the training proportions. When a
training fold cannot estimate a coefficient because covariates are
aliased, that coefficient is set to zero, with a warning.

## References

Roberts, D. R., Bahn, V., Ciuti, S., et al. (2017). Cross-validation
strategies for data with temporal, spatial, hierarchical, or
phylogenetic structure. *Ecography*, 40(8), 913-929.

## See also

[`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md),
[`logLik.net_transition_regression()`](https://pak.dynasite.org/Nestimate/reference/logLik.net_transition_regression.md)

## Examples

``` r
net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
                  time = "Time")
plain <- transition_regression(net, actor = "Group")
timed <- transition_regression(net, covariates = "progress", actor = "Group")
set.seed(1)
transition_cv(plain, timed, folds = 3, iter = 200)
#>   model parameters transitions actors log_loss floored  difference        lower
#> 1 plain         69       25533    200 1.674800       0 0.000000000           NA
#> 2 timed        138       25533    200 1.676412       0 0.001612257 0.0005904734
#>         upper excludes_zero
#> 1          NA            NA
#> 2 0.002405124          TRUE
```
