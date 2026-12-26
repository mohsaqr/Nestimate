# Simulate sequences from a transition regression

[`simulate()`](https://rdrr.io/r/stats/simulate.html) draws new
sequences from a fitted transition regression model. Researchers use it
to check whether the fitted model reproduces observed sequence patterns
and to run simulation studies. Each simulated sequence keeps the first
state, length, and covariate values of an observed sequence, while later
states are drawn from the fitted probabilities for the current state and
step covariates.

## Usage

``` r
# S3 method for class 'net_transition_regression'
simulate(object, nsim = 1, seed = NULL, ...)

# S3 method for class 'net_transition_mixed'
simulate(object, nsim = 1, seed = NULL, ...)
```

## Arguments

- object:

  A fitted transition regression model, either a fit from
  [`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)
  without random intercepts or a mixed fit created with `mixed = TRUE`.
  For a mixed fit, each copy draws new random intercepts for every
  actor, unit, and next state from their fitted normal distributions, so
  copies vary across actors as the model specifies. This is also what
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) does for an lme4
  model by default. When a covariate is split with `within_between`, in
  either fit, the between part uses the actor's mean over departures
  from the current state, and a sequence stops in a state its actor
  never left in the data. The fitted table must include the `position`
  column from
  [`transition_data()`](https://pak.dynasite.org/Nestimate/reference/transition_data.md).

- nsim:

  An integer giving how many simulated copies of the data to generate.
  The default is `1`.

- seed:

  Either `NULL` (the default) or an integer passed to
  [`set.seed()`](https://rdrr.io/r/base/Random.html) before drawing.
  With an integer, the session's previous random state is restored when
  the function finishes.

- ...:

  Unused extra arguments.

## Value

A data frame with one row per simulated transition and the columns `sim`
(copy index), `sequence`, `position`, the actor column, `from`, `to`,
and the model's covariates. The `seed` attribute stores the random state
from which the draws started.

## Details

### Stopping and gaps

A simulated sequence stops early when it reaches a state the model
cannot leave, such as a state never left in the data or a categorical
covariate level never seen among departures from that state. Its
remaining steps are not returned. Where the observed data contain a gap
from a missing state or an omitted transition, simulation starts again
from the observed state after the gap.

## See also

[`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md),
[`transition_cv()`](https://pak.dynasite.org/Nestimate/reference/transition_cv.md)

## Examples

``` r
net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
                  time = "Time")
fit <- transition_regression(net, covariates = "progress", actor = "Group")
drawn <- simulate(fit, nsim = 2, seed = 1)
head(drawn)
#>   sim sequence position Group      from        to  progress
#> 1   1        1        1     1  cohesion consensus 0.1428571
#> 2   1        1        2     1 consensus   discuss 0.2857143
#> 3   1        1        3     1   discuss   discuss 0.4285714
#> 4   1        1        4     1   discuss synthesis 0.5714286
#> 5   1        1        5     1 synthesis     adapt 0.7142857
#> 6   1        1        6     1     adapt   emotion 0.8571429
```
