# Model how the transitions between states differ with covariates

`transition_regression()` relates the transitions of a sequence network
to covariates, such as the achievement of a student or the progress of a
session. For every state it models which state comes next, given the
covariates of the sequence at that point. The result is one model per
origin state, the state a transition leaves, fitted on the transitions
that leave it.

A transition network averages over everyone. Building one network per
group shows how groups differ, but it needs a categorical covariate and
takes one grouping at a time. The regression also takes numeric
covariates, and it takes several covariates together, so each is read
with the others held constant. Without covariates it gives the
transition probabilities of
[`build_tna()`](https://pak.dynasite.org/Nestimate/reference/build_tna.md).

The coefficients are associations. A covariate that goes with a
transition does not thereby cause it. They are log odds and hard to read
directly:
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
turns them into differences in transition probability with intervals,
[`predicted_network()`](https://pak.dynasite.org/Nestimate/reference/predicted_network.md)
into the network expected at a value of a covariate, and
[`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md)
into the probabilities along a numeric one.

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

  A transition network built from sequences with
  [`build_ftna()`](https://pak.dynasite.org/Nestimate/reference/build_ftna.md)
  or
  [`build_tna()`](https://pak.dynasite.org/Nestimate/reference/build_tna.md),
  a grouped network, a clustering from
  [`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md),
  or a table from
  [`transition_data()`](https://pak.dynasite.org/Nestimate/reference/transition_data.md).
  A model of the tna package is also accepted:
  [`tna::tna()`](https://sonsoles.me/tna/reference/build_model.html),
  [`tna::ftna()`](https://sonsoles.me/tna/reference/build_model.html) or
  [`tna::group_model()`](https://sonsoles.me/tna/reference/group_model.html),
  built from
  [`tna::prepare_data()`](https://sonsoles.me/tna/reference/prepare_data.html)
  so that it keeps the covariates. In a grouped network or a clustering,
  the group or cluster can be used as a covariate. For the
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods, the
  fitted model.

- covariates:

  The names of the covariates: columns of the network's metadata, of
  `covariate_data`, or `progress` and `session_progress` (see
  [`transition_data()`](https://pak.dynasite.org/Nestimate/reference/transition_data.md)).
  A numeric covariate has one slope; a character or factor covariate has
  one coefficient for every level but the first, which is the reference.
  `NULL` (default) fits the model without covariates.

- actor:

  The column that says who produced each sequence, such as the student
  of a session or the team of a student. The intervals of
  [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
  and
  [`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md)
  and the standard errors of
  [`coef_table()`](https://pak.dynasite.org/Nestimate/reference/coef_table.md)
  then allow for the likeness of one actor's sequences. With `NULL`
  (default) the first two resample sequences, and
  [`coef_table()`](https://pak.dynasite.org/Nestimate/reference/coef_table.md)
  treats the transitions as independent. The coefficients are the same
  either way, unless `within_between` or `mixed` is used. See *Nested
  data*.

- estimator:

  How the coefficients are estimated: `"auto"` (default), `"penalized"`,
  `"firth"` or `"multinom"`. See *Estimators*.

- drop_missing:

  What happens to transitions with a missing covariate. `FALSE`
  (default) stops with their number; `TRUE` leaves them out and says how
  many. Leaving them out can bias the result when the missing values are
  not random.

- covariate_data:

  A data frame of covariates that are not in the network, such as one
  row per student. It is joined to the transitions by `by`, and can be
  given only when `x` is a network. Default `NULL`.

- by:

  The key column or columns shared by the network's metadata and
  `covariate_data`. Each key must occur once in `covariate_data`. A key
  without a row there gives missing covariates and a message.

- session_progress:

  `c(session = , within = )`, the names of the session column and of the
  column of the unit that has the sessions, such as the student. It adds
  the covariate `session_progress`: the position of a session among the
  sessions of its unit, divided by their number. The sessions are
  ordered by the number that ends their id. Default `NULL`.

- mixed:

  Whether to fit random intercepts for the actors and the units within
  them. `FALSE` (default) fits the model without them. `TRUE` needs
  `covariates`, `actor` and the glmmTMB package (1.1.9 or later), and
  does not use `estimator`. See *Mixed model*.

- unit:

  With `mixed = TRUE`: the column of the level nested in `actor`, such
  as the chat of a student. `NULL` (default) uses the sequence.

- within_between:

  Numeric covariates, also named in `covariates`, to split into a
  difference between actors and a change within an actor. `NULL`
  (default) splits none. See *Between and within actors*.

- standardize:

  Whether numeric covariates are standardized while the model is fitted
  (default `TRUE`). The coefficients are reported in the original units
  either way. See *Units of numeric covariates*.

- object:

  For the [`summary()`](https://rdrr.io/r/base/summary.html) methods:
  the fitted model.

- ...:

  For the [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  methods: further arguments of
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html),
  and `nrow` or `ncol` to arrange several networks, of which up to four
  share a row. Not used by the other methods.

- term, value:

  For the [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  methods: the covariate, and the value or values it is set to, as in
  [`predicted_network()`](https://pak.dynasite.org/Nestimate/reference/predicted_network.md).
  With `term` and no `value`, a numeric covariate is drawn at its 25th
  and 75th percentile and a categorical one at each level. Without
  `term`, one network is drawn, with the covariates as observed.

## Value

A `net_transition_regression` object, or a `net_transition_mixed` object
with `mixed = TRUE`. [`print()`](https://rdrr.io/r/base/print.html)
gives the number of transitions and states, the covariates, and how the
states were fitted.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
predicted networks with the cograph package.
[`coef()`](https://rdrr.io/r/stats/coef.html) returns the coefficients
and
[`coef_table()`](https://pak.dynasite.org/Nestimate/reference/coef_table.md)
adds their standard errors and tests.

[`summary()`](https://rdrr.io/r/base/summary.html) returns a data frame
with one row per origin state, which shows what the model of that state
rests on:

- `from`:

  The origin state.

- `transitions`:

  The number of transitions that leave it. A state with few transitions
  has imprecise coefficients.

- `targets`:

  The number of different next states observed after it. A next state
  that was never observed after it has probability 0.

- `parameters`:

  The number of coefficients, intercepts included.

- `deviance`:

  Minus twice the log-likelihood, lower for a closer fit. It grows with
  the number of transitions, so it is not comparable between states. For
  a penalized state it includes the penalty;
  [`logLik()`](https://rdrr.io/r/stats/logLik.html) does not.

- `estimator`:

  The estimator that was used: `"multinom"`, `"penalized"` or `"firth"`,
  or `"none"` for a state that is never left or always left to the same
  state, where there is nothing to estimate.

- `converged`:

  Whether the estimation reached a solution. Do not interpret a state
  for which it is `FALSE`.

For a mixed model the columns after `transitions` are:

- `units`:

  The number of units with a transition from the state.

- `converged`:

  As above. It is `NA`, as are the columns below, for a state without a
  mixed model: one that is never left, is always left to the same state,
  or has no covariate that varies.

- `warnings`:

  The number of warnings raised during the estimation.

- `sd_actor`, `sd_unit`:

  The standard deviations of the random intercepts, in log odds: how
  much actors, and units of one actor, differ in their tendency to move
  to a given next state after the covariates are taken into account.
  `sd_unit` is `NA` when every actor has one unit.

- `share_actor`, `share_unit`:

  The same as shares of the total variance, from 0 to 1. Near 0, actors
  or units are alike. The total is `sd_actor^2 + sd_unit^2 + pi^2 / 6`,
  the last term being the variance of the choice of one next state in a
  logit model.

The object also holds:

- `fits`:

  The fitted model of every origin state.

- `transitions`:

  The table that was fitted, one row per transition.

- `covariates`, `actor`, `standardize`:

  The settings used, with covariates named in `within_between` replaced
  by their two parts, and `"sequence"` for an `actor` of `NULL`.

- `estimator`:

  Only without `mixed`: the estimator each state is refitted with in the
  resamples of
  [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md).

- `unit`, `within_between`:

  Only with `mixed`: the level nested in the actor and, when given, the
  covariates that were split.

- `converged`:

  Whether each state converged.

- `call`:

  The call, so `update(fit, covariates = "Course")` fits the model again
  with one argument changed.

## How to read the result

Start with [`summary()`](https://rdrr.io/r/base/summary.html): the
number of transitions behind each origin state, and whether it
converged. Then read the effects as probabilities with
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md).
In the example, a high achiever moves from discuss to consensus with a
probability of 0.42 and a low achiever with 0.21, so the transition is
about twice as likely among high achievers.

The coefficients compare one next state with another, not with all of
them. The coefficient of a next state is the change in the log odds of
moving there rather than to the baseline, which is the first next state
in the order of the network's states. A positive coefficient therefore
does not mean that the transition becomes more likely; the baseline may
have become less likely.
[`coef_table()`](https://pak.dynasite.org/Nestimate/reference/coef_table.md)
shows an example.

The probabilities that leave one state sum to 1. When one of them rises,
others have to fall, so the effects of a covariate on the transitions
from one state are not separate findings.

## The model

For origin state \\i\\, the probability of moving to state \\j\\ with
covariates \\z\\ is a multinomial logit: \$\$P(X\_{t+1} = j \mid X_t =
i, z) = \frac{\exp(\alpha\_{ij} + \beta\_{ij}^\top z)}{\sum_k
\exp(\alpha\_{ik} + \beta\_{ik}^\top z)}.\$\$ The sum runs over the next
states observed after \\i\\, and \\\alpha\\ and \\\beta\\ are 0 for the
baseline. As in a transition network, the next state depends on the
present state and the covariates and not on the states before it.

A covariate that has only one value among the transitions from a state
cannot be related to where they go. It is left out of that state's
model, and the interval of its effect there is missing. A level of a
categorical covariate that never occurs among these transitions is left
out too; when it is the reference level, the next level that occurs
takes its place in that state.

## Estimators

- `"auto"`:

  Maximum likelihood, and `"penalized"` for the states where maximum
  likelihood fails: the estimation does not converge, a coefficient
  exceeds 10 in absolute value, or its standard error, after allowing
  for the correlation between covariates, exceeds 10 (for a numeric
  covariate, per standard deviation). This usually happens when a next
  state never occurs at some level of a covariate, because the estimate
  then grows without limit. In the example, high achievers never move
  from adapt to coregulate. The column `estimator` of
  [`summary()`](https://rdrr.io/r/base/summary.html) shows where the
  penalty was used.

- `"penalized"`:

  The penalty for every state. It is a normal prior with mean 0 and
  standard deviation 5 on every coefficient, intercepts included. It
  keeps the estimates finite and changes a coefficient that the data
  determine well very little.

- `"firth"`:

  Firth's (1993) bias reduction, from
  [`brglm2::brmultinom()`](https://rdrr.io/pkg/brglm2/man/brmultinom.html).
  It also keeps the estimates finite and reduces their bias in small
  samples. It is slow with continuous covariates.

- `"multinom"`:

  Maximum likelihood for every state, from
  [`nnet::multinom()`](https://rdrr.io/pkg/nnet/man/multinom.html).
  Choose it when no penalty may be used, and check for very large
  coefficients.

Without covariates, `"auto"` and `"multinom"` reproduce the
probabilities of the transition network; the other two come very close
to them.

## Units of numeric covariates

A coefficient of a numeric covariate is the change in log odds for one
unit of it. A grade recorded from 0 to 1 therefore has a coefficient 100
times as large as the same grade from 0 to 100, although the effect is
the same.

By default every numeric covariate is centred at its mean and divided by
its standard deviation over the transitions from the origin state while
the model is fitted, and the coefficients are converted back to the
original units. The penalty and the limit of 10 then treat all
covariates alike, and the predicted probabilities do not depend on
whether a grade is out of 1 or 100, or on a covariate that starts far
from 0, such as a calendar year. Categorical covariates are not changed.

With `standardize = FALSE` the covariates are used as they are. The
penalty and the limit then depend on their units, and a covariate far
from 0 can give wrong estimates without a warning. Every refit, in the
resamples of
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
and the folds of
[`transition_cv()`](https://pak.dynasite.org/Nestimate/reference/transition_cv.md),
uses the same setting.

## Between and within actors

A numeric covariate that varies within an actor carries two questions:
do actors with higher values behave differently, and does an actor
behave differently when its own value is higher? One slope mixes the two
answers, which can even have opposite signs. `within_between` separates
them (Curran & Bauer, 2011; Bell & Jones, 2015) by replacing covariate
`v` with two:

- `v_between`:

  The actor's mean of `v`. Its coefficient compares actors with each
  other.

- `v_within`:

  The deviation from that mean. Its coefficient compares an actor with
  itself, so stable differences between actors do not affect it.

The mean is taken over the actor's transitions from the origin state,
the rows that state's model is fitted on, so it can differ between
origin states. Without `actor`, the sequence takes its place. Use the
new names, such as `term = "v_within"`, in
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md),
[`predicted_network()`](https://pak.dynasite.org/Nestimate/reference/predicted_network.md)
and
[`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md).

## Nested data

Transitions are often nested: a student has several sessions, or a team
several students, and sequences of one actor resemble each other.
Treating them as independent can make the intervals too narrow. There
are two ways to deal with this.

With `actor`, the coefficients describe the average over all
transitions, and the uncertainty is computed over actors:
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
resamples whole actors, and
[`coef_table()`](https://pak.dynasite.org/Nestimate/reference/coef_table.md)
clusters its standard errors by actor. Both need many actors to be
accurate. An actor with more transitions counts more, and stable
differences between actors can be attributed to a covariate that goes
with them.

With `mixed = TRUE`, every actor has its own tendencies, and the
coefficients describe a typical actor. It is the choice when the
differences between actors are of interest or when a few actors produced
much of the data. It takes longer and depends on more assumptions.

## Mixed model

Each actor, and each unit within an actor, has a random intercept for
every next state. For each origin state, the number of moves \\n\_{sj}\\
of sequence \\s\\ to next state \\j\\ has a Poisson model, \$\$\log
E\[n\_{sj}\] = \gamma_s + \alpha_j + \beta_j^\top z_s + a\_{uj} +
b\_{vj},\$\$ where \\\gamma_s\\ is the intercept of the sequence,
\\a\_{uj} \sim N(0, \sigma\_{actor}^2)\\ the random intercept of actor
\\u\\ and \\b\_{vj} \sim N(0, \sigma\_{unit}^2)\\ that of unit \\v\\.
When every actor has one unit among the transitions from a state, only
the actor's intercept is fitted there.

The model describes how a sequence divides its moves over the next
states, so how many moves it makes should have no influence. The
intercept \\\gamma_s\\ is therefore averaged over a very wide normal
distribution (standard deviation 20). This is how a multinomial logit
with random intercepts is fitted through a Poisson model (Baker, 1994;
Chen & Kuo, 2001).

*Accuracy.* In 1,000 simulated datasets with 50 to 200 actors, 500 to
1,000 sequences and up to 20 states per sequence, the 95% intervals of
the coefficients contained the true value in 95% of cases. The estimated
`sd_actor` was on average 0.18, 0.28 and 0.47 for a true 0.2, 0.3 and
0.5. It is never exactly 0: for actors who did not differ at all it was
0.10 on average and rarely above 0.17. A value of this size is not
evidence that actors differ. `sd_unit` needs many transitions per unit;
with these data it was 0.14 when the true value was 0.

*Requirements.* Every sequence belongs to one actor and one unit, and
the covariates are constant within a sequence. The model counts the
moves of a whole sequence, so a covariate that changes inside it, such
as `progress`, belongs in a model with `mixed = FALSE`.

*Estimation.* The estimates are the most probable values under weak
priors: normal with mean 0 and standard deviation 5 on the fixed
coefficients, with numeric covariates standardized unless
`standardize = FALSE`, and gamma(1, 2) on the standard deviations, which
keeps them from being estimated as exactly 0 (Chung et al., 2013).

*Reading it.*
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md),
[`predicted_network()`](https://pak.dynasite.org/Nestimate/reference/predicted_network.md)
and
[`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md)
give the probabilities of a typical actor and unit, whose random
intercepts are 0. The intervals come from the estimated distribution of
the fixed coefficients, not from resampled actors. They rely on the
random intercepts being specified correctly and are usually narrower. A
level of a categorical covariate that never occurs among the transitions
from a state has no estimate there.
[`transition_cv()`](https://pak.dynasite.org/Nestimate/reference/transition_cv.md)
predicts an actor left out of the fit by averaging over the random
intercepts, and
[simulate()](https://pak.dynasite.org/Nestimate/reference/simulate.net_transition_regression.md)
draws new ones. [`logLik()`](https://rdrr.io/r/stats/logLik.html), and
so [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
[`BIC()`](https://rdrr.io/r/stats/AIC.html), are not available, because
the likelihood is on another scale than that of a model without random
intercepts; compare the two with
[`transition_cv()`](https://pak.dynasite.org/Nestimate/reference/transition_cv.md).

## Errors and warnings

- `nestimate_not_transition_counts`:

  The network's weights are not the counts or proportions of its
  adjacent transitions, as in attention or co-occurrence networks and in
  networks with windows, start or end states.

- `nestimate_missing_covariate`:

  A covariate is missing for some transitions and `drop_missing` is
  `FALSE`.

- `nestimate_bad_key`, `nestimate_duplicate_key`,
  `nestimate_column_clash`:

  `by` is missing or not in both tables, a key occurs twice in
  `covariate_data`, or `covariate_data` has a column that the network
  already has.

- `nestimate_ambiguous_group`:

  The network was grouped by several columns and a group's value
  contains `"-"`, so the columns cannot be restored from the group
  names.

- `nestimate_missing_package`:

  glmmTMB is needed for `mixed = TRUE`, or cograph for
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), and is not
  installed.

- `nestimate_bad_input`:

  Any other argument that cannot be used, such as a covariate that is
  not a column, an `actor` that is also a covariate, a `unit` without
  `mixed`, a covariate that varies within a sequence with `mixed`, or a
  `within_between` covariate that is not numeric.

- `nestimate_no_converge`:

  A warning that names the states whose model did not converge.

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
for differences in probability with intervals;
[`predicted_network()`](https://pak.dynasite.org/Nestimate/reference/predicted_network.md)
for the network at a value of a covariate;
[`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md)
for the probabilities along a numeric covariate;
[`coef_table()`](https://pak.dynasite.org/Nestimate/reference/coef_table.md)
for the coefficients with their tests;
[`transition_cv()`](https://pak.dynasite.org/Nestimate/reference/transition_cv.md)
to compare models by how well they predict;
[`transition_data()`](https://pak.dynasite.org/Nestimate/reference/transition_data.md)
for the table that is fitted;
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
to compare two groups without a model.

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
