# Model how the transitions between states differ with covariates

`transition_regression()` relates the transitions of a sequence network
to covariates, such as a student's achievement or the progress of a
session. For every origin state, the function models which state comes
next given the covariates at that point. The output contains one
submodel per origin state, fitted to the transitions that leave it.

A standard transition network averages over everyone. Fitting one
network per group shows group differences, but it requires a categorical
covariate and handles one grouping at a time. `transition_regression()`
accepts numeric covariates and fits several covariates together, so each
effect is read with the others held constant. When no covariates are
supplied, the model reproduces the transition probabilities of
[`build_tna()`](https://pak.dynasite.org/Nestimate/reference/build_tna.md).

The estimated coefficients describe associations rather than causal
effects. Because they are log odds and hard to interpret directly,
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
converts them into differences in transition probability with intervals.
[`predicted_network()`](https://pak.dynasite.org/Nestimate/reference/predicted_network.md)
returns the network expected at a chosen covariate value, and
[`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md)
traces probabilities along a numeric covariate.

## Usage

``` r
transition_regression(
  x,
  covariates = NULL,
  actor = NULL,
  estimator = c("auto", "penalized", "firth", "multinom"),
  drop_missing = FALSE,
  covariate_data = NULL,
  by = NULL,
  session_progress = NULL,
  mixed = FALSE,
  unit = NULL,
  within_between = NULL,
  standardize = TRUE
)

# S3 method for class 'net_transition_mixed'
summary(object, ...)

# S3 method for class 'net_transition_mixed'
print(x, ...)

# S3 method for class 'net_transition_regression'
print(x, ...)

# S3 method for class 'net_transition_regression'
summary(object, ...)

# S3 method for class 'net_transition_regression'
plot(x, term = NULL, value = NULL, ...)

# S3 method for class 'net_transition_mixed'
plot(x, term = NULL, value = NULL, ...)
```

## Arguments

- x:

  Supplies the transition network or table to model. For
  `transition_regression()`, pass a network from
  [`build_ftna()`](https://pak.dynasite.org/Nestimate/reference/build_ftna.md)
  or
  [`build_tna()`](https://pak.dynasite.org/Nestimate/reference/build_tna.md),
  a grouped network, a clustering from
  [`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md),
  a table from
  [`transition_data()`](https://pak.dynasite.org/Nestimate/reference/transition_data.md),
  or a compatible model from
  [`tna::tna()`](https://sonsoles.me/tna/reference/build_model.html),
  [`tna::ftna()`](https://sonsoles.me/tna/reference/build_model.html),
  or
  [`tna::group_model()`](https://sonsoles.me/tna/reference/group_model.html)
  built with
  [`tna::prepare_data()`](https://sonsoles.me/tna/reference/prepare_data.html)
  so that it keeps the covariates. The weights must be the counts or
  proportions of adjacent transitions, so attention and co-occurrence
  networks and networks with windows, start or end states cannot be
  used. Grouped networks and clusterings allow the group or cluster
  column to act as a covariate. When a network was grouped by several
  columns, the group values cannot contain `"-"`. For
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), pass the
  fitted model object.

- covariates:

  Names the predictors included in the regression, taken from network
  metadata, `covariate_data`, or `progress` and `session_progress` (see
  [`transition_data()`](https://pak.dynasite.org/Nestimate/reference/transition_data.md)).
  The default is `NULL`, which fits an intercept-only model without
  covariates. Numeric covariates receive one slope, while character or
  factor covariates receive one coefficient for every level after the
  first reference level.

- actor:

  Identifies the column naming who produced each sequence, such as a
  student or team. It must be in the transitions table and cannot also
  be listed in `covariates`. The default is `NULL`, which uses the
  `sequence` column, so
  [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
  and
  [`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md)
  resample sequences and
  [`coef_table()`](https://pak.dynasite.org/Nestimate/reference/coef_table.md)
  treats transitions as independent. Supplying `actor` adjusts intervals
  in
  [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
  and
  [`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md)
  and clusters standard errors in
  [`coef_table()`](https://pak.dynasite.org/Nestimate/reference/coef_table.md),
  without changing point estimates unless `within_between` or `mixed` is
  used.

- estimator:

  Chooses the estimation method for non-mixed models, defaulting to
  `"auto"`. Other accepted choices are `"penalized"`, `"firth"`, and
  `"multinom"`. Changing it switches between maximum likelihood,
  ridge-style penalization, and bias-reduced estimation.

- drop_missing:

  Controls how rows with missing covariate values are handled. The
  default `FALSE` stops and reports how many transitions are missing a
  covariate. Setting `TRUE` removes those rows, reports how many
  transitions and sequences were dropped, and risks bias if missingness
  is not random.

- covariate_data:

  Provides an external data frame of covariates, such as one row per
  student, defaulting to `NULL`. It is joined to transitions using `by`
  and is allowed only when `x` is a network. Adding it supplies
  covariates that are not already stored in the network. Apart from the
  key columns, it cannot have a column that the network already has.

- by:

  Specifies the key column or columns shared by the network metadata and
  `covariate_data`. Each key value must appear once in `covariate_data`.
  Keys absent from `covariate_data` produce missing covariate values and
  a message.

- session_progress:

  Accepts `c(session = , within = )` to name the session column and the
  enclosing unit column, such as a student, defaulting to `NULL`. It
  adds `session_progress`, defined as a session's rank among its unit's
  sessions divided by the total count. Sessions are ordered by the
  trailing number in their identifier.

- mixed:

  Chooses whether to fit random intercepts for actors and units within
  them. The default `FALSE` fits fixed-effect multinomial models without
  random intercepts. Setting `TRUE` requires `covariates`, `actor`, and
  `glmmTMB` (1.1.9 or later), ignores `estimator`, and changes the model
  to a mixed specification.

- unit:

  Names the sub-actor grouping column, such as a chat within a student,
  when `mixed = TRUE`. The default `NULL` uses the sequence as the unit.
  Supplying `unit` replaces the sequence as the level nested in `actor`,
  and is not allowed when `mixed = FALSE`.

- within_between:

  Names numeric covariates that also appear in `covariates` to split
  into between-actor and within-actor terms. The default `NULL` leaves
  covariates unsplit. Splitting replaces each named covariate with two
  columns so cross-actor differences and within-actor shifts are
  estimated separately.

- standardize:

  Controls whether numeric covariates are centered and scaled by their
  standard deviation during fitting, defaulting to `TRUE`. Coefficients
  are returned on the original scale either way. Turning it off leaves
  predictors unscaled during optimization and can make penalties or
  thresholds sensitive to units.

- object:

  Supplies the fitted model to the
  [`summary()`](https://rdrr.io/r/base/summary.html) methods.

- ...:

  Forwards extra options to
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
  in the [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  methods, including `nrow` or `ncol` to arrange multiple panels, of
  which up to four share a row by default. The other methods do not use
  these extra arguments.

- term, value:

  For the [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  methods, selects the covariate (`term`) and the value or values
  (`value`) to evaluate, matching
  [`predicted_network()`](https://pak.dynasite.org/Nestimate/reference/predicted_network.md).
  Passing `term` without `value` plots a numeric covariate at its 25th
  and 75th percentiles and a categorical one at every level. Omitting
  `term` draws one network at the observed covariate values.

## Value

Returns the fitted regression, or the fitted mixed model when
`mixed = TRUE`. [`print()`](https://rdrr.io/r/base/print.html) reports
total transitions and states, covariates, and how the states were
fitted; [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws
predicted networks with `cograph`;
[`coef()`](https://rdrr.io/r/stats/coef.html) returns coefficients; and
[`coef_table()`](https://pak.dynasite.org/Nestimate/reference/coef_table.md)
adds standard errors and tests.

[`summary()`](https://rdrr.io/r/base/summary.html) returns a data frame
with one row per origin state:

- `from`: Names the origin state.

- `transitions`: Counts transitions leaving the state, where low counts
  imply imprecise estimates.

- `targets`: Counts distinct destination states observed after the
  state; unobserved targets have probability `0`.

- `parameters`: Counts estimated coefficients including intercepts.
  Collinear covariates add none.

- `deviance`: Gives minus twice the log-likelihood (lower means closer
  fit), which grows with the transition count and is not comparable
  between states. For penalized fits it includes the penalty, which
  [`logLik()`](https://rdrr.io/r/stats/logLik.html) does not. It is `NA`
  for a state that is never left.

- `estimator`: Records `"multinom"`, `"penalized"`, `"firth"`, or
  `"none"` when a state is never left or always transitions to one
  target.

- `converged`: Indicates whether estimation converged; do not interpret
  rows where this is `FALSE`.

For a mixed model, the columns after `transitions` are:

- `units`: Counts units with transitions from the state.

- `converged`: Matches the convergence flag above, and is `NA` (along
  with `units` and the columns below) when no mixed model was fitted for
  the state, because it is never left, always leads to one target, or
  has no covariate that varies.

- `warnings`: Counts warnings emitted during estimation.

- `sd_actor`, `sd_unit`: Give random-intercept standard deviations on
  the log-odds scale, that is, how much actors, and units of one actor,
  differ in their tendency to move to a given destination after the
  covariates are taken into account; `sd_unit` is `NA` when each actor
  has one unit.

- `share_actor`, `share_unit`: Give the same as shares of the total
  variance `sd_actor^2 + sd_unit^2 + pi^2 / 6`, from `0` to `1`. Near
  `0`, actors or units are alike. The last term is the variance of the
  choice of one destination in a logit model.

The returned object also stores:

- `fits`: Holds the per-origin-state fitted models.

- `transitions`: Stores the fitted transition table, one row per
  transition.

- `covariates`, `actor`, `standardize`: Record the active settings, with
  `within_between` covariates split into their two parts and `actor`
  recorded as `"sequence"` when `NULL`.

- `estimator`: Present only without `mixed`, recording the estimator
  each state is refitted with in
  [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
  resamples.

- `unit`: Present only with `mixed`, recording the nested unit.

- `within_between`: Records the covariates that were split, when given.

- `converged`: Records per-state convergence flags.

- `call`: Stores the matched call so
  `update(fit, covariates = "Course")` can refit with one changed
  argument.

## Details

### Reading the fitted model

Begin with [`summary()`](https://rdrr.io/r/base/summary.html) to inspect
how many transitions support each origin state and whether estimation
converged. Next, inspect probabilities with
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md).
In the example below, a high achiever moves from `discuss` to
`consensus` with probability `0.42` versus `0.21` for a low achiever,
roughly twice as often.

Each coefficient is a change in log odds that compares one destination
state against a baseline rather than against all destinations together.
The baseline is the first destination state in the network's state
order. A positive coefficient therefore does not prove that a
destination becomes more likely; the baseline may have fallen instead.
[`coef_table()`](https://pak.dynasite.org/Nestimate/reference/coef_table.md)
shows an example.

Probabilities leaving one origin state must sum to `1`. When one
destination probability rises, at least one other must fall. Effects
across destinations from the same origin state are therefore coupled
rather than independent findings.

### The model

For origin state `i`, the probability of moving to state `j` given
covariates `z` follows a multinomial logit:

    P(next = j | present = i, z) = exp(alpha_ij + beta_ij' z) / sum_k(exp(alpha_ik + beta_ik' z))

The denominator sums over the destination states observed after `i`,
with `alpha` and `beta` set to `0` at the baseline. As in a transition
network, the next state depends on the current state and covariates
rather than earlier history.

Covariates that are constant across transitions from origin state `i`
are omitted from that state's fit, leaving their intervals missing
there. Unobserved levels of a categorical covariate are also dropped; if
the reference level is absent, the next observed level serves as
reference for that state.

### Between and within actors

A numeric covariate that varies within an actor blends two questions:
whether actors with higher levels behave differently, and whether an
actor shifts when its own level rises. Those two slopes can even have
opposite signs.

`within_between` splits a covariate `v` into two terms (Curran & Bauer,
2011; Bell & Jones, 2015):

- `v_between`: Holds the actor's mean of `v`, comparing actors against
  one another.

- `v_within`: Holds the deviation from that mean, comparing an actor
  against itself without stable between-actor differences.

Means are computed over the actor's transitions from each origin state,
so they can vary across origin states. When `actor` is omitted, the
sequence replaces the actor. Pass the split names, such as
`term = "v_within"`, to
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md),
[`predicted_network()`](https://pak.dynasite.org/Nestimate/reference/predicted_network.md),
and
[`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md).

### Nested data

When sequences are nested, such as sessions within students or students
within teams, treating transitions as independent can narrow intervals
too much. Two strategies address clustering:

- Passing `actor` estimates population-average transition coefficients
  while computing uncertainty across actors.
  [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
  resamples whole actors, and
  [`coef_table()`](https://pak.dynasite.org/Nestimate/reference/coef_table.md)
  clusters standard errors by actor. Both need many actors to be
  accurate, and actors with more transitions weigh more heavily. Stable
  differences between actors can be attributed to a covariate that goes
  with them.

- Setting `mixed = TRUE` fits actor-specific tendencies so coefficients
  describe a typical actor. Choose this when between-actor differences
  matter or a few actors contribute much of the data, knowing it takes
  longer and rests on more assumptions.

### Estimators

- `"auto"`: Uses maximum likelihood first, switching to `"penalized"`
  for origin states where estimation fails to converge, any coefficient
  other than an intercept exceeds `10` in magnitude, or its standard
  error, after allowing for the correlation between covariates, exceeds
  `10` (per standard deviation for numeric covariates). Separation,
  where a destination never occurs at some level of a covariate and the
  estimate grows without limit, commonly triggers this fallback. In the
  example, high achievers never move from `adapt` to `coregulate`. The
  column `estimator` of
  [`summary()`](https://rdrr.io/r/base/summary.html) shows where the
  penalty was used.

- `"penalized"`: Applies a normal prior with mean `0` and standard
  deviation `5` to every coefficient, including intercepts, for all
  origin states. It keeps estimates finite while barely shifting
  well-identified effects.

- `"firth"`: Applies Firth's (1993) bias reduction via
  [`brglm2::brmultinom()`](https://rdrr.io/pkg/brglm2/man/brmultinom.html),
  keeping estimates finite and reducing small-sample bias. It runs
  slowly when numeric covariates are present.

- `"multinom"`: Fits unpenalized maximum likelihood via
  [`nnet::multinom()`](https://rdrr.io/pkg/nnet/man/multinom.html) for
  every state. Use it only when penalties are unwanted, and inspect
  large coefficients carefully.

Without covariates, `"auto"` and `"multinom"` match the transition
network probabilities, and the other estimators stay very close.

### Units of numeric covariates

A numeric slope measures the log-odds change per unit of the predictor.
Rescaling a `0`-`100` grade to `0`-`1` multiplies its coefficient by
`100` even though the underlying effect is unchanged.

By default, `standardize = TRUE` centers and scales numeric covariates
by their mean and standard deviation within each origin state during
fitting, then back-transforms the reported coefficients. Penalties,
thresholds, and predictions then stay invariant to scale or large
offsets like calendar years, while categorical covariates remain
untouched.

With `standardize = FALSE`, predictors remain unstandardized during
optimization. Penalties and thresholds then depend on raw units, and
covariates far from `0` can distort estimates without a warning. Refits
in
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
and
[`transition_cv()`](https://pak.dynasite.org/Nestimate/reference/transition_cv.md)
reuse the same setting.

### Mixed model

When `mixed = TRUE`, each actor and each nested unit receives a random
intercept per destination state. For origin state `i`, move counts
`n_sj` of sequence `s` to destination `j` follow a Poisson log-linear
formulation:

    log(E[n_sj]) = gamma_s + alpha_j + beta_j' z_s + a_uj + b_vj

Here `gamma_s` is the sequence intercept, `a_uj ~ N(0, sigma_actor^2)`
is the random intercept of actor `u`, and `b_vj ~ N(0, sigma_unit^2)` is
that of unit `v`. If each actor has only one unit among transitions from
a state, only the actor intercept is fitted there.

To make move counts irrelevant to how a sequence allocates transitions,
`gamma_s` is integrated over a wide normal prior with standard deviation
`20`, implementing the multinomial-Poisson random-effects equivalence
(Baker, 1994; Chen & Kuo, 2001).

In 1,000 simulated datasets with `50` to `200` actors, `500` to `1,000`
sequences, and up to `20` states per sequence, 95% intervals covered the
true coefficient in 95% of cases. Estimated `sd_actor` averaged `0.18`,
`0.28`, and `0.47` for true values `0.2`, `0.3`, and `0.5`, and averaged
`0.10` (rarely above `0.17`) under zero actor variation. It is never
exactly `0`, so a value of this size is not evidence that actors differ.
`sd_unit` requires many transitions per unit; with these data it
averaged `0.14` when the true value was `0`.

Each sequence must belong to one actor and one unit with covariates
constant within the sequence. The model counts the moves of a whole
sequence, so time-varying covariates like `progress` belong in a
`mixed = FALSE` model. The estimates are the most probable values under
weak priors: normal with mean `0` and standard deviation `5` on fixed
effects (with numeric covariates standardized unless
`standardize = FALSE`), and gamma(1, 2) on standard deviations, which
prevents zero variance estimates (Chung et al., 2013).

[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md),
[`predicted_network()`](https://pak.dynasite.org/Nestimate/reference/predicted_network.md)
and
[`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md)
report probabilities for a typical actor and unit with zero random
intercepts. The intervals come from the estimated distribution of the
fixed effects, not from resampled actors. They rely on the random
intercepts being specified correctly and are typically narrower. A
categorical level that never occurs among the transitions from a state
has no estimate there.
[`transition_cv()`](https://pak.dynasite.org/Nestimate/reference/transition_cv.md)
averages over random intercepts for held-out actors, and
[`simulate()`](https://rdrr.io/r/stats/simulate.html) draws new ones.
[`logLik()`](https://rdrr.io/r/stats/logLik.html),
[`AIC()`](https://rdrr.io/r/stats/AIC.html), and
[`BIC()`](https://rdrr.io/r/stats/AIC.html) are unavailable because the
likelihood scale differs from non-mixed fits; use
[`transition_cv()`](https://pak.dynasite.org/Nestimate/reference/transition_cv.md)
to compare them.

## References

Baker, S. G. (1994). The multinomial-Poisson transformation. *The
Statistician*, 43(4), 495-504.
[doi:10.2307/2348134](https://doi.org/10.2307/2348134)

Bell, A., & Jones, K. (2015). Explaining fixed effects: Random effects
modeling of time-series cross-sectional and panel data. *Political
Science Research and Methods*, 3(1), 133-153.
[doi:10.1017/psrm.2014.7](https://doi.org/10.1017/psrm.2014.7)

Chen, Z., & Kuo, L. (2001). A note on the estimation of the multinomial
logit model with random effects. *The American Statistician*, 55(2),
89-95.
[doi:10.1198/000313001750358545](https://doi.org/10.1198/000313001750358545)

Chung, Y., Rabe-Hesketh, S., Dorie, V., Gelman, A., & Liu, J. (2013). A
nondegenerate penalized likelihood estimator for variance parameters in
multilevel models. *Psychometrika*, 78(4), 685-709.
[doi:10.1007/s11336-013-9328-2](https://doi.org/10.1007/s11336-013-9328-2)

Curran, P. J., & Bauer, D. J. (2011). The disaggregation of
within-person and between-person effects in longitudinal models of
change. *Annual Review of Psychology*, 62, 583-619.
[doi:10.1146/annurev.psych.093008.100356](https://doi.org/10.1146/annurev.psych.093008.100356)

Firth, D. (1993). Bias reduction of maximum likelihood estimates.
*Biometrika*, 80(1), 27-38.
[doi:10.1093/biomet/80.1.27](https://doi.org/10.1093/biomet/80.1.27)

Saqr, M., López-Pernas, S., Törmänen, T., Kaliisa, R., Misiejuk, K., &
Tikka, S. (2025). Transition network analysis: A novel framework for
modeling, visualizing, and identifying the temporal patterns of learners
and learning processes. *Proceedings of LAK 2025*, 351-361.
[doi:10.1145/3706468.3706513](https://doi.org/10.1145/3706468.3706513)

## See also

[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
for probability differences with intervals;
[`predicted_network()`](https://pak.dynasite.org/Nestimate/reference/predicted_network.md)
for networks at covariate values;
[`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md)
for probabilities along numeric covariates;
[`coef_table()`](https://pak.dynasite.org/Nestimate/reference/coef_table.md)
for coefficient tests;
[`transition_cv()`](https://pak.dynasite.org/Nestimate/reference/transition_cv.md)
for predictive comparison;
[`transition_data()`](https://pak.dynasite.org/Nestimate/reference/transition_data.md)
for the transition table;
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
for nonparametric two-group comparisons.

## Examples

``` r
net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
                  time = "Time")

# do high and low achievers move differently between the states?
fit <- transition_regression(net, covariates = "Achiever", actor = "Group")
summary(fit)
#>         from transitions targets parameters  deviance estimator converged
#> 1      adapt         509       7         12  1406.958 penalized      TRUE
#> 2   cohesion        1695       9         16  5132.406 penalized      TRUE
#> 3  consensus        6329       9         16 20844.951  multinom      TRUE
#> 4 coregulate        1970       9         16  7165.059  multinom      TRUE
#> 5    discuss        3951       9         16 14462.678  multinom      TRUE
#> 6    emotion        2837       9         16  9352.742 penalized      TRUE
#> 7    monitor        1433       9         16  4937.692  multinom      TRUE
#> 8       plan        6157       9         16 19179.427  multinom      TRUE
#> 9  synthesis         652       8         14  1942.244 penalized      TRUE

# the predicted transitions of high achievers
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

# progress split into differences between groups and changes within a group
split <- transition_regression(net, covariates = "progress", actor = "Group",
                               within_between = "progress")
split
#> Transition regression: 25533 transitions from 9 states
#>   Covariates: progress_between, progress_within
#>   Resampling unit: Group
#>   Rows fitted: 9 multinom
#>   Converged: 9 of 9 rows
#>   summary() gives the fit of every row; transition_effects() and predicted_network() read the model.
# \donttest{
# random intercepts per group and per sequence, on 30 groups for speed
if (requireNamespace("glmmTMB", quietly = TRUE)) {
  some <- subset(group_regulation_long, Group %in% c(1:15, 101:115))
  some_net <- build_ftna(some, action = "Action", actor = "Actor", time = "Time")
  mixed <- transition_regression(some_net, covariates = "Achiever",
                                 actor = "Group", mixed = TRUE)
  summary(mixed)
}
#> Warning: package version mismatch: 
#> glmmTMB was built with TMB package version 1.9.25
#> Current TMB package version is 1.9.27
#> Please re-install glmmTMB from source or restore original ‘TMB’ package (see '?reinstalling' for more information)
#>         from transitions units converged warnings   sd_actor   sd_unit
#> 1      adapt          87    74      TRUE        0 0.29298948 0.3651561
#> 2   cohesion         267   168      TRUE        0 0.15317093 0.2883137
#> 3  consensus         974   263      TRUE        0 0.08191016 0.1799896
#> 4 coregulate         303   176      TRUE        0 0.17805560 0.2481949
#> 5    discuss         613   228      TRUE        0 0.16277083 0.1698097
#> 6    emotion         425   214      TRUE        0 0.14854669 0.2255533
#> 7    monitor         222   153      TRUE        0 0.13025190 0.1962234
#> 8       plan         971   252      TRUE        0 0.09271136 0.1252537
#> 9  synthesis         101    89      TRUE        0 0.31906709 0.4630221
#>   share_actor  share_unit
#> 1 0.046050159 0.071529343
#> 2 0.013394840 0.047458659
#> 3 0.003984036 0.019237231
#> 4 0.018239036 0.035438577
#> 5 0.015582491 0.016959324
#> 6 0.012845012 0.029614679
#> 7 0.009977373 0.022643813
#> 8 0.005149355 0.009398699
#> 9 0.051910861 0.109319508
# }
```
