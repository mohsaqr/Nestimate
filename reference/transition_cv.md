# Compare transition regressions on held-out actors

Each model is refitted with one fold of actors left out and then
predicts the transitions of those actors. The models are compared by
their log loss on transitions they did not see, which respects the
clustering of transitions within actors:
[`AIC()`](https://rdrr.io/r/stats/AIC.html) and
[`BIC()`](https://rdrr.io/r/stats/AIC.html) assume independent
transitions.

## Usage

``` r
transition_cv(..., folds = 10L, iter = 2000L, level = 0.95, epsilon = 1e-06)
```

## Arguments

- ...:

  Two or more `net_transition_regression` or `net_transition_mixed` fits
  of the same transitions with the same `actor`, named or not. The first
  is the reference of the differences.

- folds:

  Integer between 2 and the number of actors. Default `10`.

- iter:

  Integer. Resamples of actors for the interval. Default `2000`.

- level:

  Numeric. Coverage of the interval. Default `0.95`.

- epsilon:

  Numeric. Smallest predicted probability used in the log loss. Default
  `1e-6`.

## Value

A data frame with one row per model: `model`, `parameters`,
`transitions`, `actors`, `log_loss` (per transition, held out),
`floored` (held-out transitions whose predicted probability was raised
to `epsilon`), `difference` (log loss minus that of the first model;
negative means better than the first), `lower`, `upper` (its interval;
missing for the first model) and `excludes_zero`.

## Details

The actors (the resampling unit of the fit) are assigned at random to
`folds` groups of nearly equal size, one assignment shared by every
model; call [`set.seed()`](https://rdrr.io/r/base/Random.html) first to
reproduce it. For each group every model is refitted on the other groups
and predicts the destination of every transition of the left-out actors.
With `estimator = "auto"` the estimator of each origin state is chosen
again on every training set, so the left-out actors have no part in it.
The log loss of a model is minus the mean log predicted probability of
the destination that occurred; lower is better. A destination a refit
never saw from that origin state has predicted probability zero, and so
has every destination at a categorical value the refit never saw there.
A zero is raised to `epsilon`.

The difference in log loss between each model and the first is given
with a percentile interval from resampling actors (their held-out
losses, without refitting), so it reflects how consistently one model
predicts better across actors. The interval treats the fold assignment
as fixed.

A mixed fit (`transition_regression(mixed = TRUE)`) is refitted on each
training fold. A held-out actor is new to it, so its random intercepts
are unknown: each destination's probability is averaged over 1,000 draws
of them from their fitted normal distribution, not set at zero. The
draws are shared by the mixed models compared, so two equal models
differ by exactly zero. Its `parameters` count the fixed effects and the
standard deviations. An origin state the refit has no model for (no
covariate varies among its departures) predicts the training
proportions. A categorical value that the training departures from an
origin state never had predicts nothing (zero), and a coefficient a
training fold cannot estimate (aliased covariates) is set to zero, with
a warning of class `nestimate_rank_deficient`.

Raises `nestimate_bad_input` when fewer than two fits are given, when a
fit is not a transition regression, or when the fits do not share their
transitions and actor.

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
