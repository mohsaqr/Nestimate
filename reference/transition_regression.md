# Transition regression

Regresses the next state of a sequence on covariates, separately for
every current state: one multinomial logit per row of the transition
matrix, \$\$P(X\_{t+1} = j \mid X_t = i, z) = \frac{\exp(\alpha\_{ij} +
\beta\_{ij}^\top z)}{\sum_k \exp(\alpha\_{ik} + \beta\_{ik}^\top
z)}.\$\$ Row \\i\\ is fitted only on the transitions that leave \\i\\.
With no covariates the fitted probabilities are the observed row
proportions, the relative TNA weights. Effects are read from the fitted
model with
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md),
[`predicted_network()`](https://pak.dynasite.org/Nestimate/reference/predicted_network.md)
and
[`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md).

## Usage

``` r
# S3 method for class 'net_transition_mixed'
summary(object, ...)

# S3 method for class 'net_transition_mixed'
print(x, ...)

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
  within_between = NULL
)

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

- object, ...:

  For the [`summary()`](https://rdrr.io/r/base/summary.html) method: an
  object of class `net_transition_regression` or `net_transition_mixed`;
  further arguments are ignored. For the
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method, `...`
  is passed to
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html).

- x:

  A network (see
  [`transition_data()`](https://pak.dynasite.org/Nestimate/reference/transition_data.md))
  or a table returned by
  [`transition_data()`](https://pak.dynasite.org/Nestimate/reference/transition_data.md).

- covariates:

  Character vector of covariate columns. Numeric columns enter as a
  slope, character or factor columns as one slope per level against the
  first. `NULL` fits intercepts only, which reproduces TNA.

- actor:

  Character or `NULL`. The column whose units the bootstraps of
  [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
  and
  [`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md)
  resample, such as the student when each student holds several
  sequences. `NULL` resamples sequences. Without `within_between` and
  `mixed`, the fit itself does not use it; with `within_between` it
  defines the actor means, and with `mixed = TRUE` it carries the outer
  random intercept.

- estimator:

  `"auto"` (default): maximum likelihood with
  [`nnet::multinom()`](https://rdrr.io/pkg/nnet/man/multinom.html),
  refitted penalized for a row whose fit does not converge or has a
  slope above 10 in absolute value (separation). `"penalized"`: every
  row with a normal(0, 5) prior on the coefficients
  (`multinom(decay = 0.02)`). `"firth"`: Firth's bias reduction
  ([`brglm2::brmultinom()`](https://rdrr.io/pkg/brglm2/man/brmultinom.html)),
  slow with continuous covariates. `"multinom"`: maximum likelihood
  only.

- drop_missing:

  Logical. `FALSE` (default) stops when a transition has a missing
  covariate (class `nestimate_missing_covariate`); `TRUE` leaves those
  transitions out with a message.

- covariate_data:

  Optional data frame of covariates kept outside the network, such as
  one row per student, joined to the transitions by `by`.

- by:

  Character. The key column(s) shared by the network's metadata and
  `covariate_data`. Each key must appear once in `covariate_data`.

- session_progress:

  Optional `c(session = , within = )`, two column names. Adds
  `session_progress`: the position of a session among the sessions of
  its `within` unit, divided by their number. Sessions are ordered by
  the number that ends their id.

- mixed:

  Logical. `FALSE` (default) fits the regression described above. `TRUE`
  fits the mixed model of the section "Mixed model", with random
  intercepts for `actor` and for `unit` within it; it needs the glmmTMB
  package and says so when it is missing. `estimator` is then not used,
  `covariates` must be given and be constant within a sequence, and
  `actor` must be given.

- unit:

  With `mixed = TRUE`: the column naming the level nested in `actor`
  (for example the chat of a student). `NULL` (default) uses the
  sequence.

- within_between:

  Character or `NULL` (default). Numeric covariates, also named in
  `covariates`, to split into a between part and a within part (Curran &
  Bauer, 2011; Bell & Jones, 2015). Each such covariate `v` is replaced
  by `v_between`, the mean of `v` over the actor's departures from the
  origin state, and `v_within`, the deviation from that mean. Each
  origin state's model weights departures, so the mean is taken over the
  same rows the model reads, and differs between origin states.
  `v_between` compares actors; `v_within` compares an actor with itself,
  free of stable differences between actors. With `actor = NULL` (only
  without `mixed`, which needs `actor`) the sequence stands in for the
  actor. Read the two parts with `term = "v_between"` or
  `term = "v_within"` in
  [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md),
  [`predicted_network()`](https://pak.dynasite.org/Nestimate/reference/predicted_network.md)
  and
  [`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md).
  The new column names must be free.

- term, value:

  For the [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  method: the covariate and its value(s), as in
  [`predicted_network()`](https://pak.dynasite.org/Nestimate/reference/predicted_network.md).
  With `term` and no `value`, the networks at its two default values are
  drawn side by side. Up to four networks share one row; pass `nrow` or
  `ncol` for another layout.

## Value

An object of class `net_transition_regression`: a list with `fits` (one
fitted model per current state), `transitions` (the table that was
fitted), `covariates`, `actor` (`"sequence"` when `NULL` was given),
`estimator` (per state, the setting the bootstraps refit with: under
`"auto"`, `"penalized"` for a state that was refitted penalized and
`"auto"` otherwise; under another estimator, its name), `converged` (per
state) and `call`, so that `update(fit, covariates = ...)` refits with
one argument changed. [`summary()`](https://rdrr.io/r/base/summary.html)
returns a data frame with one row per current state: `from`,
`transitions`, `targets` (next states reached), `parameters`, `deviance`
(as the fitting function reports it, so for a penalized state it
includes the penalty; [`logLik()`](https://rdrr.io/r/stats/logLik.html)
is unpenalized), `estimator` (the estimator that produced the fit:
`"multinom"`, `"penalized"`, `"firth"`, or `"none"` for a state never
left or left to a single next state), `converged`.
[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
predicted network(s) with cograph and returns `x` invisibly.

## Details

A row that does not converge raises a warning of class
`nestimate_no_converge`. The penalized fit is the maximum a posteriori
estimate under independent normal(0, 5) priors; it keeps the estimates
finite under separation and moves a well-identified slope little.

## Mixed model

Transitions are often nested: several sequences (chats, sessions) of one
actor (student), and many transitions within a sequence. The default fit
gives every transition the same weight and has no term for the actor, so
stable differences between actors can be attributed to the covariates.
With `mixed = TRUE` each actor, and each unit within an actor, has its
own tendency towards every next state. For each origin state the counts
of sequence \\s\\ moving to next state \\j\\ are given a Poisson model
with the linear predictor of a baseline-category logit, \$\$\log
E\[n\_{sj}\] = \gamma_s + \alpha_j + \beta_j' z_s + a\_{uj} +
b\_{vj},\$\$ with a fixed intercept \\\gamma_s\\ per sequence, next
state intercepts and covariate slopes, and random intercepts \\a\_{uj}
\sim N(0, \sigma\_{actor}^2)\\ per actor and next state and \\b\_{vj}
\sim N(0, \sigma\_{unit}^2)\\ per unit and next state. Without the
random intercepts this is exactly the multinomial logit given each
sequence's departures (Baker, 1994). With them it is a Poisson surrogate
of the multinomial mixed logit (Chen & Kuo, 2001) and not the same
likelihood: the number of departures of a sequence also informs the
random intercepts. In simulations from a multinomial mixed logit the
contrasts of
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
were close to the truth at every size tried. The standard deviations
need many departures per unit to be estimated and came out too small:
with about four departures per unit the data hardly identify them (0.40
for a true 0.6 at the actor level, and the unit level not at all), and
with sixty they were 0.52 for 0.6 and 0.20 for 0.3. Read `sd_actor` and
`sd_unit` as lower bounds. When every actor has one unit the two levels
are one grouping, and only the actor's intercept is fitted. Estimation
is by maximum a posteriori with weak priors: normal(0, 5) on the fixed
effects and gamma(1, 2) on each standard deviation, which keeps it off
the zero boundary (Chung et al., 2013). The fixed intercept per sequence
absorbs whatever varies only inside a sequence, so a covariate of the
position within a sequence belongs in the default fit, and every
sequence must belong to one actor and one unit.

The result has class `net_transition_mixed`: a list with `fits` (one fit
per origin state), `transitions` (the table that was fitted),
`covariates` (after any `within_between` split), `actor`, `unit`
(`"sequence"` when `NULL` was given), `converged` (per origin state),
`within_between` and `call`; it has no `estimator`. Its
[`summary()`](https://rdrr.io/r/base/summary.html) has one row per
origin state: `from`, `transitions`, `units` (units with a departure
from the state), `converged`, `warnings` (raised while fitting),
`sd_actor` and `sd_unit` (the standard deviations of the random
intercepts) and `share_actor`, `share_unit` (their shares of the latent
variance, \\\sigma^2 / (\sigma\_{actor}^2 + \sigma\_{unit}^2 + \pi^2 /
3)\\).
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
reads it into the same table as the default fit, with the random effects
at zero (a typical actor and unit) and intervals from draws of the fixed
effects, which are valid when the random effects are specified correctly
and are usually narrower than the actor bootstrap. A level of a
categorical covariate that never occurs among the departures of an
origin state has no estimate there, and its contrasts are unavailable.
[`predicted_network()`](https://pak.dynasite.org/Nestimate/reference/predicted_network.md),
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
[`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md)
read a mixed fit the same way: random effects at zero, intervals from
draws of the fixed effects.
[`transition_cv()`](https://pak.dynasite.org/Nestimate/reference/transition_cv.md)
refits it on each training fold and predicts a held-out actor by
averaging over the random effects, because that actor's own are unknown.
[`simulate()`](https://rdrr.io/r/stats/simulate.html) draws new random
intercepts for every copy, actor and unit.
[`coef()`](https://rdrr.io/r/stats/coef.html) gives the fixed effects
and [`nobs()`](https://rdrr.io/r/stats/nobs.html) the number of
transitions; [`logLik()`](https://rdrr.io/r/stats/logLik.html) raises
`nestimate_bad_input`, because the Poisson surrogate's likelihood is not
on the scale of the multinomial likelihood of a fit without random
effects. A missing glmmTMB raises `nestimate_missing_package`.

## References

Saqr, M., López-Pernas, S., Törmänen, T., Kaliisa, R., Misiejuk, K., &
Tikka, S. (2025). Transition network analysis: A novel framework for
modeling, visualizing, and identifying the temporal patterns of learners
and learning processes. *Proceedings of LAK 2025*, 351-361.
[doi:10.1145/3706468.3706513](https://doi.org/10.1145/3706468.3706513)

Baker, S. G. (1994). The multinomial-Poisson transformation. *The
Statistician*, 43(4), 495-504.

Chen, Z., & Kuo, L. (2001). A note on the estimation of the multinomial
logit model with random effects. *The American Statistician*, 55(2),
89-95.

Curran, P. J., & Bauer, D. J. (2011). The disaggregation of
within-person and between-person effects in longitudinal models of
change. *Annual Review of Psychology*, 62, 583-619.
[doi:10.1146/annurev.psych.093008.100356](https://doi.org/10.1146/annurev.psych.093008.100356)

Bell, A., & Jones, K. (2015). Explaining fixed effects: Random effects
modeling of time-series cross-sectional and panel data. *Political
Science Research and Methods*, 3(1), 133-153.
[doi:10.1017/psrm.2014.7](https://doi.org/10.1017/psrm.2014.7)

Chung, Y., Rabe-Hesketh, S., Dorie, V., Gelman, A., & Liu, J. (2013). A
nondegenerate penalized likelihood estimator for variance parameters in
multilevel models. *Psychometrika*, 78(4), 685-709.

## See also

[`transition_data()`](https://pak.dynasite.org/Nestimate/reference/transition_data.md),
[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md),
[`predicted_network()`](https://pak.dynasite.org/Nestimate/reference/predicted_network.md),
[`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md)

## Examples

``` r
net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
                  time = "Time")
fit <- transition_regression(net, covariates = c("Achiever", "progress"),
                             actor = "Group")
fit
#> Transition regression: 25533 transitions from 9 states
#>   Covariates: Achiever, progress
#>   Resampling unit: Group
#>   Rows fitted: 5 multinom, 4 penalized
#>   Converged: 9 of 9 rows
#>   summary() gives the fit of every row; transition_effects() and predicted_network() read the model.
summary(fit)
#>         from transitions targets parameters  deviance estimator converged
#> 1      adapt         509       7         18  1402.313 penalized      TRUE
#> 2   cohesion        1695       9         24  5119.741 penalized      TRUE
#> 3  consensus        6329       9         24 20831.347  multinom      TRUE
#> 4 coregulate        1970       9         24  7160.190  multinom      TRUE
#> 5    discuss        3951       9         24 14453.671  multinom      TRUE
#> 6    emotion        2837       9         24  9346.956 penalized      TRUE
#> 7    monitor        1433       9         24  4928.519  multinom      TRUE
#> 8       plan        6157       9         24 19170.103  multinom      TRUE
#> 9  synthesis         652       8         21  1938.772 penalized      TRUE
# progress split into each group's mean and the deviation from it
split <- transition_regression(net, covariates = "progress", actor = "Group",
                               within_between = "progress")
summary(split)
#>         from transitions targets parameters  deviance estimator converged
#> 1      adapt         509       7         18  1407.082  multinom      TRUE
#> 2   cohesion        1695       9         24  5210.966  multinom      TRUE
#> 3  consensus        6329       9         24 20974.607 penalized      TRUE
#> 4 coregulate        1970       9         24  7197.354  multinom      TRUE
#> 5    discuss        3951       9         24 14808.584  multinom      TRUE
#> 6    emotion        2837       9         24  9390.798  multinom      TRUE
#> 7    monitor        1433       9         24  4929.524  multinom      TRUE
#> 8       plan        6157       9         24 19279.000  multinom      TRUE
#> 9  synthesis         652       8         21  2011.792  multinom      TRUE
# \donttest{
# random intercepts per group and per sequence within a group, on 30 groups
if (requireNamespace("glmmTMB", quietly = TRUE)) {
  some <- subset(group_regulation_long, Group %in% c(1:15, 101:115))
  some_net <- build_ftna(some, action = "Action", actor = "Actor", time = "Time")
  mixed <- transition_regression(some_net, covariates = "Achiever",
                                 actor = "Group", mixed = TRUE)
  summary(mixed)
  set.seed(1)
  transition_effects(mixed, iter = 200, adjust = TRUE)
}
#> Warning: package version mismatch: 
#> glmmTMB was built with TMB package version 1.9.25
#> Current TMB package version is 1.9.27
#> Please re-install glmmTMB from source or restore original ‘TMB’ package (see '?reinstalling' for more information)
#> Transition effects of Achiever: Low against High
#>   42 transitions tested, 11 with an interval that excludes zero
#>   [95% interval]; * the interval of the difference excludes zero
#> 
#>        from         to High  Low             difference               ratio
#>     discuss  consensus 0.42 0.17 -0.25 [-0.31, -0.18] *   0.41 [0.31, 0.53]
#>   synthesis  consensus 0.55 0.35  -0.21 [-0.38, 0.02]     0.63 [0.39, 1.04]
#>   synthesis      adapt 0.21 0.36   0.15 [-0.05, 0.30]     1.69 [0.84, 3.73]
#>        plan       plan 0.29 0.43    0.13 [0.07, 0.19] *   1.46 [1.22, 1.76]
#>  coregulate    discuss 0.16 0.29    0.13 [0.04, 0.21] *   1.80 [1.15, 2.77]
#>       adapt  consensus 0.57 0.45  -0.12 [-0.31, 0.25]     0.78 [0.52, 2.24]
#>   synthesis coregulate 0.02 0.15    0.12 [0.01, 0.25] *  6.42 [1.07, 49.13]
#>  coregulate       plan 0.28 0.16 -0.12 [-0.20, -0.02] *   0.57 [0.37, 0.88]
#>   synthesis       plan 0.16 0.04  -0.12 [-0.23, 0.00]     0.24 [0.06, 1.03]
#>     discuss      adapt 0.05 0.16    0.11 [0.08, 0.16] *   3.50 [2.37, 5.64]
#>        plan    emotion 0.19 0.10 -0.09 [-0.13, -0.05] *   0.52 [0.37, 0.73]
#>   consensus    discuss 0.24 0.15 -0.09 [-0.15, -0.04] *   0.63 [0.47, 0.81]
#>     discuss    discuss 0.15 0.24    0.09 [0.02, 0.16] *   1.55 [1.09, 2.21]
#>  coregulate  consensus 0.09 0.17    0.08 [0.00, 0.15] *   1.91 [1.04, 3.65]
#>  coregulate    emotion 0.22 0.14  -0.08 [-0.16, 0.02]     0.64 [0.42, 1.11]
#>     emotion  consensus 0.33 0.25  -0.08 [-0.15, 0.03]     0.77 [0.60, 1.12]
#>    cohesion coregulate 0.10 0.17   0.06 [-0.03, 0.13]     1.60 [0.79, 2.68]
#>     emotion    emotion 0.04 0.10    0.06 [0.02, 0.11] *   2.66 [1.38, 5.91]
#>       adapt coregulate 0.01 0.07   0.06 [-0.16, 0.14]   7.20 [0.21, 295.68]
#>     monitor    discuss 0.32 0.38   0.06 [-0.05, 0.18]     1.19 [0.86, 1.71]
#>   consensus       plan 0.36 0.42   0.06 [-0.01, 0.11]     1.15 [0.98, 1.33]
#>    cohesion       plan 0.15 0.10  -0.05 [-0.12, 0.03]     0.66 [0.38, 1.29]
#>     discuss  synthesis 0.13 0.17   0.04 [-0.01, 0.10]     1.32 [0.91, 1.97]
#>   consensus coregulate 0.15 0.18   0.04 [-0.01, 0.08]     1.26 [0.93, 1.67]
#>    cohesion  consensus 0.51 0.47  -0.04 [-0.19, 0.07]     0.93 [0.69, 1.15]
#>     monitor  consensus 0.21 0.17  -0.04 [-0.14, 0.07]     0.83 [0.44, 1.43]
#>     emotion   cohesion 0.34 0.31  -0.03 [-0.13, 0.05]     0.91 [0.68, 1.14]
#>     emotion    discuss 0.11 0.07  -0.03 [-0.10, 0.03]     0.70 [0.36, 1.42]
#>  coregulate    monitor 0.11 0.08  -0.03 [-0.09, 0.03]     0.71 [0.39, 1.35]
#>   consensus    emotion 0.08 0.06  -0.03 [-0.06, 0.01]     0.67 [0.43, 1.07]
#>       adapt   cohesion 0.26 0.28   0.02 [-0.15, 0.20]     1.08 [0.60, 2.96]
#>       adapt    emotion 0.10 0.11   0.02 [-0.14, 0.15]     1.18 [0.41, 5.12]
#>     discuss coregulate 0.07 0.09   0.02 [-0.02, 0.05]     1.25 [0.71, 2.08]
#>    cohesion    emotion 0.10 0.08  -0.01 [-0.08, 0.05]     0.86 [0.41, 1.65]
#>     emotion       plan 0.11 0.13   0.01 [-0.04, 0.08]     1.12 [0.69, 1.97]
#>        plan  consensus 0.28 0.27  -0.01 [-0.07, 0.04]     0.95 [0.77, 1.17]
#>        plan    discuss 0.07 0.08   0.01 [-0.02, 0.04]     1.12 [0.75, 1.71]
#>     monitor    emotion 0.07 0.07  -0.01 [-0.07, 0.07]     0.93 [0.35, 2.45]
#>     monitor       plan 0.21 0.20  -0.00 [-0.10, 0.10]     0.98 [0.59, 1.69]
#>        plan    monitor 0.07 0.07  -0.00 [-0.03, 0.03]     0.95 [0.65, 1.48]
#>     discuss    emotion 0.11 0.11  -0.00 [-0.04, 0.05]     1.00 [0.64, 1.57]
#>   consensus  consensus 0.08 0.08  -0.00 [-0.04, 0.03]     0.99 [0.60, 1.48]
#>     p p_adjusted
#>  0.01      0.029
#>  0.11      0.170
#>  0.10      0.170
#>  0.01      0.029
#>  0.01      0.029
#>  0.64      0.500
#>  0.05      0.120
#>  0.01      0.029
#>  0.07      0.150
#>  0.01      0.029
#>  0.01      0.029
#>  0.01      0.029
#>  0.01      0.029
#>  0.04      0.100
#>  0.12      0.170
#>  0.15      0.200
#>  0.18      0.220
#>  0.01      0.029
#>  0.26      0.280
#>  0.31      0.320
#>  0.08      0.160
#>  0.20      0.240
#>  0.17      0.220
#>  0.12      0.170
#>  0.54      0.470
#>  0.47      0.420
#>  0.47      0.420
#>  0.24      0.270
#>  0.34      0.340
#>  0.10      0.170
#>  0.74      0.530
#>  0.79      0.550
#>  0.43      0.410
#>  0.63      0.500
#>  0.73      0.530
#>  0.68      0.520
#>  0.62      0.500
#>  0.90      0.580
#>  0.99      0.610
#>  0.87      0.580
#>  0.91      0.580
#>  0.92      0.580
#> 
# }
```
