# Changelog

## Nestimate 1.5.2

- [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
  and
  [`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md)
  draw their bootstrap intervals about twice as fast, with the same
  numbers under the same seed: the patterns of each resample are counted
  without [`aggregate()`](https://rdrr.io/r/stats/aggregate.html), each
  distinct covariate row is predicted once, and a resample is a set of
  row numbers instead of a new data frame.
- `transition_regression(estimator = "firth")` is about ten times
  faster: brglm2 is given one row per distinct covariate row with the
  counts of the next states. Coefficients agree with the earlier ones to
  4e-15 and the reported deviance is unchanged.

## Nestimate 1.5.1

- `coef_table(style = "bars")`: the heading of a categorical covariate
  reads “Achiever: Low (against High)” instead of “AchieverLow”. No
  number changes.
- [`predicted_network()`](https://pak.dynasite.org/Nestimate/reference/predicted_network.md)
  of a
  [`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)
  fitted on an htna network returns htna networks, which
  `htna::plot_htna()` draws. They used to lose the assignment of the
  states to the parties.

## Nestimate 1.5.0

- [`coef_table()`](https://pak.dynasite.org/Nestimate/reference/coef_table.md)
  gains four options; without them the table is the same as before. For
  a transition regression, `baseline = "common"` compares each next
  state with the most common one instead of the first, and `min_count`
  leaves out transitions that occur fewer times than this.
  `significant = TRUE` keeps the coefficients with a star.
  `style = "bars"` sets the table in an HTML document with a heading per
  origin state, a bar per estimate and a separate table per covariate.

## Nestimate 1.4.7

- [`summary()`](https://rdrr.io/r/base/summary.html) of a
  [`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)
  fit that was saved and read in a new R session no longer stops with
  “object ‘to’ not found”. The error was new in 1.4.6; no result
  changes.

## Nestimate 1.4.6

- [`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)
  and
  [`transition_data()`](https://pak.dynasite.org/Nestimate/reference/transition_data.md)
  accept a model of the tna package directly:
  [`tna::tna()`](https://sonsoles.me/tna/reference/build_model.html),
  [`tna::ftna()`](https://sonsoles.me/tna/reference/build_model.html) or
  [`tna::group_model()`](https://sonsoles.me/tna/reference/group_model.html),
  also with `mixed = TRUE`. The covariates are the columns that
  [`tna::prepare_data()`](https://sonsoles.me/tna/reference/prepare_data.html)
  kept.
- [`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)
  fits numeric covariates on their standardized values and reports the
  coefficients in the original units, so the penalty and the choice made
  by `estimator = "auto"` no longer depend on a covariate’s units.
  `standardize = FALSE` turns this off. The coefficients of penalized
  origin states can change.
- `transition_regression(mixed = TRUE)` integrates the intercept of each
  sequence out instead of estimating it. The standard deviations of the
  actors were too small before; estimates and intervals of mixed fits
  change.
- `estimator = "auto"` recognises separated data from the standard
  errors as well, so a rare value that predicts a next state perfectly
  no longer passes as a converged fit.
- [`coef_table()`](https://pak.dynasite.org/Nestimate/reference/coef_table.md)
  clusters the standard errors by `actor` whenever `actor` is given,
  also when each actor has one sequence, as its help page says. In
  origin states with a penalty, or without a finite estimate, a
  clustered error is never reported below the model’s own, because it
  shrinks towards zero there. Standard errors are missing for a state
  that a single actor leaves.
- [`transition_cv()`](https://pak.dynasite.org/Nestimate/reference/transition_cv.md)
  chooses the estimator again in every training set. It used the choice
  made on all actors, including those left out.
- [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
  and
  [`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md)
  report no interval for an origin state that a single actor leaves, nor
  for the effect of a covariate that has one value there. They gave
  intervals of width zero. `min_resamples` now also applies to the
  interval of the ratio, and rises and falls are counted from the
  intervals.
- Covariates named `n`, `.n`, `counts` or `X`, or with spaces in the
  name, are read correctly; the first two gave wrong coefficients
  without a warning.
- Unused factor levels and collinear covariates no longer remove every
  standard error or count as parameters in
  [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html). Coefficients that cannot
  be told apart raise a warning (`nestimate_rank_deficient`) and have no
  standard error.
- The mixed model uses the first declared level of a factor as the
  reference, as the plain model does, and decides for each origin state
  whether actors and units can be told apart. Categorical covariates are
  always coded against a reference level, also ordered factors.
- [`simulate()`](https://rdrr.io/r/stats/simulate.html) splits
  `within_between` covariates for the state the simulated sequence is
  in, and starts again after a gap in a sequence.
- [`transition_data()`](https://pak.dynasite.org/Nestimate/reference/transition_data.md)
  warns when a metadata column has the name of one of its own columns
  and leaves it out; `progress` was overwritten silently.
- [`transition_scope()`](https://pak.dynasite.org/Nestimate/reference/transition_scope.md)
  reads times as
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
  does and leaves out events without an actor.
- The change network of `plot(transition_effects())` draws both
  directions when they are equal. State names with spaces are no longer
  confused in `summary(transition_curve())`,
  [`effects_agreement()`](https://pak.dynasite.org/Nestimate/reference/effects_agreement.md)
  and `within_between`.
- Models with logical covariates, a single next state, one intercept
  under `estimator = "firth"`, or unseen character levels in
  [`transition_cv()`](https://pak.dynasite.org/Nestimate/reference/transition_cv.md)
  no longer stop with an error.

## Nestimate 1.4.5

- [`sequence_metrics()`](https://pak.dynasite.org/Nestimate/reference/sequence_metrics.md)
  no longer has the arguments `actor`, `action` and `time`. For an event
  log, build the network first:
  `sequence_metrics(build_network(data, actor = , action = , time = ))`
  gives the same indices. A call that still sets them stops with an
  error that says so.
  [`compare_metrics()`](https://pak.dynasite.org/Nestimate/reference/compare_metrics.md)
  keeps its `actor`, `action` and `time`.
- [`sequence_metrics()`](https://pak.dynasite.org/Nestimate/reference/sequence_metrics.md)
  compares groups with the sequence as the unit: the permutation test no
  longer shuffles the group labels within the actor or session. The
  indices, means, differences and effect sizes are unchanged; the
  p-values of a group comparison can change, most when the groups are
  parts of the same sessions.
- The help page of
  [`sequence_metrics()`](https://pak.dynasite.org/Nestimate/reference/sequence_metrics.md)
  says when `complexity_index` is `NA` and that
  `cyclic_feedback_strength` is 0 below 3 positions.

## Nestimate 1.4.4

- New
  [`check_model()`](https://pak.dynasite.org/Nestimate/reference/check_model.md)
  assesses every edge of a relative or frequency network with
  bootstrapping, Bayesian certainty and permutation, and classifies an
  edge as stable when more than half of the methods support it.
  [`summary()`](https://rdrr.io/r/base/summary.html) gives one row per
  edge; [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws
  the comparison as a network or a heatmap, or the edges supported by
  chosen methods.
- New
  [`permutation_edges()`](https://pak.dynasite.org/Nestimate/reference/permutation_edges.md)
  tests each edge against the order of the states, by shuffling the
  states within each sequence. It warns that it is not a stability test
  by itself.
- [`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
  and
  [`bayes_certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md)
  accept `consistency_range = "adaptive"`, which narrows the range as
  the number of transitions `N` grows: its lower multiplier is
  `0.51 + 0.44 * N / (N + 4400)`. The default stays `c(0.75, 1.25)`;
  when it is wider than the adaptive range,
  [`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
  says so in a message.
- [`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md):
  `weight_x` and `weight_y` of the edge table are now the observed
  weights, as in
  [`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
  and
  [`bayes_certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md),
  so a transition that is never observed has weight 0. The posterior
  means they held are in the new columns `mean_x` and `mean_y`. `diff`
  is still the posterior mean of the difference. No posterior, interval
  or flagged edge changes.
- `bayes_compare(actor = )`: the columns `pooled_x` and `pooled_y` of
  the ICC table are now `nested_x` and `nested_y`, with the values
  reversed (`TRUE` = fitted as nested), and the elements `hierarchical`
  and `pooled` of the result are now `nested` and `independent`. Code
  that reads the old names must be updated; results saved earlier still
  print and rerun.
- The printed output and plots of
  [`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md),
  [`bayes_cooccurrence()`](https://pak.dynasite.org/Nestimate/reference/bayes_cooccurrence.md)
  and
  [`bayes_sensitivity()`](https://pak.dynasite.org/Nestimate/reference/bayes_sensitivity.md)
  say “flagged” where they said “credibly different”, because a flag
  needs the thresholds as well as the interval.
- The vignette on Bayesian inference is revised by Laura J. Johnston.

## Nestimate 1.4.3

- The help pages were checked against the code and corrected. Statements
  the code contradicted were fixed. Among them:
  - [`boot_glasso()`](https://pak.dynasite.org/Nestimate/reference/boot_glasso.md)
    drops the drawn share of rows (it said it kept it);
  - [`predict_links()`](https://pak.dynasite.org/Nestimate/reference/predict_links.md)
    scores are weight products under the default `weighted = TRUE`;
  - [`build_wtna()`](https://pak.dynasite.org/Nestimate/reference/build_wtna.md)
    edges count pairs of rows;
  - [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
    needs no `values` for a factor with more than two levels;
  - [`centrality_stability()`](https://pak.dynasite.org/Nestimate/reference/centrality_stability.md)
    runs a drop proportion that drops no sequence on the full data;
  - [`markov_order_test()`](https://pak.dynasite.org/Nestimate/reference/markov_order_test.md)’s
    example used 19 permutations, too few to select any order.
    Undocumented columns and fields were added, and every index of
    [`sequence_metrics()`](https://pak.dynasite.org/Nestimate/reference/sequence_metrics.md)
    now has its formula, denominator and a worked example. No result
    changes.
- [`bayes_sensitivity()`](https://pak.dynasite.org/Nestimate/reference/bayes_sensitivity.md)
  reruns a frequency comparison fitted with a numeric `exposure` (it
  stopped with an error), also when `exposure` itself is varied.
- [`path_counts()`](https://pak.dynasite.org/Nestimate/reference/path_counts.md)
  keeps its `path`, `count` and `proportion` columns when no trajectory
  holds `k` states.
- [`build_mogen()`](https://pak.dynasite.org/Nestimate/reference/build_mogen.md)
  refuses empty-string states with a classed error
  (`nestimate_bad_input`) where it stopped with “NAs are not allowed in
  subscripted assignments”.
- New
  [`coef_table()`](https://pak.dynasite.org/Nestimate/reference/coef_table.md)
  gives the coefficients of a transition regression (plain or mixed), of
  the covariate model of
  [`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md)
  and
  [`build_mmm()`](https://pak.dynasite.org/Nestimate/reference/build_mmm.md),
  of an
  [`outcome_model()`](https://pak.dynasite.org/Nestimate/reference/outcome_model.md)
  or of a
  [`build_mlvar()`](https://pak.dynasite.org/Nestimate/reference/build_mlvar.md)
  fit (its lagged effects), with standard errors, Wald intervals, odds
  ratios, p-values (optionally adjusted) and significance stars, by
  origin state or cluster. `print(x, html = TRUE)` opens it as a page;
  in an R Markdown or Quarto document it is set as a ruled table, as
  latents sets its tables (HTML, booktabs in LaTeX, Markdown elsewhere);
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  estimates with their intervals. It is an addition:
  [`effects_table()`](https://pak.dynasite.org/Nestimate/reference/effects_table.md),
  [`coefs()`](https://pak.dynasite.org/Nestimate/reference/coefs.md) and
  every existing result are unchanged.
- The readers of a transition regression now read a mixed fit
  (`transition_regression(mixed = TRUE)`), which before only
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
  did.
  [`predicted_network()`](https://pak.dynasite.org/Nestimate/reference/predicted_network.md),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
  [`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md)
  give the network of a typical actor and unit (random effects at zero),
  with intervals from draws of the fixed effects.
  [`transition_cv()`](https://pak.dynasite.org/Nestimate/reference/transition_cv.md)
  refits the mixed model on each training fold and predicts a held-out
  actor by averaging over 1,000 draws of its random intercepts.
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) draws new random
  intercepts for every copy, actor and unit.
  [`coef()`](https://rdrr.io/r/stats/coef.html) gives the fixed effects
  and [`nobs()`](https://rdrr.io/r/stats/nobs.html) the number of
  transitions. [`logLik()`](https://rdrr.io/r/stats/logLik.html) stops
  with a message: the likelihood of the mixed fit is that of a Poisson
  surrogate, not on the scale of the multinomial.
- The bars of the
  [`sequence_compare()`](https://pak.dynasite.org/Nestimate/reference/sequence_compare.md)
  pyramid now end at their value on the axis. The bars start at the edge
  of the gap that holds the p-values, and the axis counted from its
  middle.
- [`compare_networks()`](https://pak.dynasite.org/Nestimate/reference/compare_networks.md)
  plots and tables write a p-value below 0.001 as `p < 0.001`, not as
  0.000.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an
  [`entropy_trajectory()`](https://pak.dynasite.org/Nestimate/reference/entropy_trajectory.md)
  gives the yellow of the palette to a group only when no other colour
  is left.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
  [`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md)
  result labels each edge with its difference to three decimals (it was
  rounded to two first, so 0.076 was written .080) and leaves room for
  the labels of the loops.
- [`print()`](https://rdrr.io/r/base/print.html) of
  `permutation(actor = )` says what a missing ICC needs: actors with two
  or more sequences in one network, and transition shares that vary. It
  named only the second.

## Nestimate 1.4.2

- Diffusion centrality is always scaled to 0-1, as in tna. The
  `normalize_diffusion` argument of
  [`net_centrality()`](https://pak.dynasite.org/Nestimate/reference/net_centrality.md)
  and
  [`centrality_stability()`](https://pak.dynasite.org/Nestimate/reference/centrality_stability.md)
  is removed, and giving it stops with an error; the arguments after it
  move one place forward, which matters only for calls that give them by
  position. Default values are unchanged.

## Nestimate 1.4.1

- New `build_network(actor_weight = )` sets how much each actor’s
  transitions count, for networks counted from sequences. `"pooled"`,
  the default, counts every transition once. `"icc"` uses the Kish
  effective size, so an actor’s weight grows with its data but never
  passes one over the intraclass correlation; `"sqrt"` uses the square
  root of the count and `"equal"` gives every actor the same weight.
  [`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
  and
  [`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
  reweight every shuffle and resample. The verbs that cannot rebuild
  such a network refuse it.
- New `build_network(scaling_scope = "all")` puts the networks of a
  group on one scale, so a scaled weight means the same in every group.
  [`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
  and
  [`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
  keep that scale.
- New `equal_actors` in
  [`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
  (`"mean"`, `"max"`) and in
  [`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
  for grouped networks (`"mean"`) compares the groups at the same number
  of actors, by drawing the larger group down to the smaller one.
- [`print()`](https://rdrr.io/r/base/print.html) of a
  `permutation(actor = )` result also gives the effective number of
  actors: how many equal-sized actors the transitions are worth.
- [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
  also says when a column named `order` is not used, so that events with
  the same time keep their row order.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an
  [`entropy_trajectory()`](https://pak.dynasite.org/Nestimate/reference/entropy_trajectory.md)
  draws a group’s loess trend when `span` times its windows is at least
  5 (was 4). With 4 neighbours the farthest gets tricube weight 0, so
  each local quadratic passed through 3 points with no residual degrees
  of freedom, and whether loess warned depended on the platform’s
  rounding. At the default `span = 0.4` a trend now needs 13 windows;
  groups with 10 to 12 are drawn as their windows with the
  `nestimate_sparse_trajectory` warning.
- `bayes_compare(actor = )` counts a hierarchical fit as converged when
  L-BFGS-B stops on a failed line search at a minimum (gradient within
  1e-4 of zero, positive-definite Hessian). A fit started at its exact
  mode stopped with code 0 on one platform and code 52 on another, and
  the second warned `nestimate_no_converge`.
- The Rao-Scott test
  ([`mosaic_test()`](https://pak.dynasite.org/Nestimate/reference/mosaic_test.md),
  `mosaic_plot(nested = TRUE)`,
  [`mosaic_analysis()`](https://pak.dynasite.org/Nestimate/reference/mosaic_analysis.md))
  treats a trace of design effects below 1e-8 as zero and stops with
  `nestimate_bad_input`. When no contrast varies between actors the
  trace is about 1e-30, of either sign depending on the platform, and a
  positive one gave an F statistic in the tens of trillions.

## Nestimate 1.4.0

- [`compare_metrics()`](https://pak.dynasite.org/Nestimate/reference/compare_metrics.md)
  and a
  [`sequence_metrics()`](https://pak.dynasite.org/Nestimate/reference/sequence_metrics.md)
  group comparison keep every table they were computed from, and
  `summary(x, table = )` returns them. `"raw"` (`x$raw`) has one row per
  sequence, its covariates and then its indices; `"meta"` (`x$meta`) has
  the covariates alone.
  [`compare_metrics()`](https://pak.dynasite.org/Nestimate/reference/compare_metrics.md)
  also gives `"data"`, the values tested, one row per person and period,
  and `x$report`.
- [`sequence_metrics()`](https://pak.dynasite.org/Nestimate/reference/sequence_metrics.md)
  returns the covariates of each sequence (actor, group, metadata)
  before its indices. A covariate named like an index is left out, with
  a message. The `meta` argument is gone from the usage, because the
  tables above replace it; calls that give it by name work as before.
- [`mark_phases()`](https://pak.dynasite.org/Nestimate/reference/mark_phases.md)
  and the widths of the stacked bars of
  [`plot_state_frequencies()`](https://pak.dynasite.org/Nestimate/reference/plot_state_frequencies.md)
  are now in the declared equivalence tests, and those of
  [`sequence_metrics()`](https://pak.dynasite.org/Nestimate/reference/sequence_metrics.md)
  and
  [`compare_metrics()`](https://pak.dynasite.org/Nestimate/reference/compare_metrics.md)
  cover every index, the burn-in, the effect sizes, the intervals and
  the adjusted p-values.
- New articles on the website: *Centrality analysis with Nestimate* and
  *Plotting MCML descriptives*. *Comparing sequence metrics with
  compare_metrics()* now defines every metric and explains the initial
  state and the burn-in.

## Nestimate 1.3.22

- [`compare_networks()`](https://pak.dynasite.org/Nestimate/reference/compare_networks.md)
  says when the networks are on different scales and the difference
  measures are not reliable: raw counts or co-occurrence with unequal
  sums, or different kinds of weight (counts and probabilities,
  probabilities and correlations). The message has class
  `nestimate_different_scales`; the results are unchanged.
- New `sequence_metrics(burn_in = )`: the initial state is the most
  frequent one of the opening steps, given as a number (`3`) or a share
  of each sequence (`0.3`), and is reported in a new `initial_state`
  column beside `first_state`. The `initial_state_*` and
  `emergent_state*` indices compare the steps after the burn-in with it;
  `burn_in_for = "all"` computes the other indices after the burn-in
  too. Nothing changes without `burn_in`.
- New `mark_phases(burn_in = )`, which labels each actor’s opening
  events `"burn-in"` and divides the rest into phases, and
  `mark_phases(period = "day")`, `"week"` or `"month"`, which labels
  events with their calendar period.
- [`mark_phases()`](https://pak.dynasite.org/Nestimate/reference/mark_phases.md)
  refuses a wide table. It labelled the rows, so the first half of the
  people became phase 1 and the rest phase 2.
- New [`plot()`](https://rdrr.io/r/graphics/plot.default.html) for a
  [`sequence_metrics()`](https://pak.dynasite.org/Nestimate/reference/sequence_metrics.md)
  group comparison: one panel per index with each group’s mean and 95%
  interval.
- [`plot_state_frequencies()`](https://pak.dynasite.org/Nestimate/reference/plot_state_frequencies.md)
  draws a network or a group of networks as one thin stacked bar per
  group (`style = "stacked"`, the new default), so the groups can be
  compared and the figure stays compact. The treemaps filled the whole
  figure; `style = "marimekko"` still draws them, and stays the default
  for `htna` networks and `mcml` objects.
- New
  [`compare_metrics()`](https://pak.dynasite.org/Nestimate/reference/compare_metrics.md)
  compares the sequence metrics between groups of people (Welch ANOVA),
  across periods of the same people (repeated-measures ANOVA with the
  Greenhouse-Geisser correction), or both with their interaction. One
  value per person and period enters. It prints a table of means, tests
  and effect sizes, gives pairwise comparisons with
  `summary(x, table = "pairs")`, and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  distributions with their means, the F test and brackets over the pairs
  that differ, or the interaction plot with both factors; `type = "box"`
  and `type = "bar"` draw boxplots and bars. The article “Comparing
  sequence metrics with compare_metrics()” shows all three comparisons.
- An actor, session or group column named like an argument of
  [`order()`](https://rdrr.io/r/base/order.html), such as `method` or
  `decreasing`, no longer stops the call or splits one person into
  several.

## Nestimate 1.3.21

- New `nested_method = "permutation"` in
  [`mosaic_analysis()`](https://pak.dynasite.org/Nestimate/reference/mosaic_analysis.md)
  and
  [`mosaic_plot()`](https://pak.dynasite.org/Nestimate/reference/mosaic_plot.md),
  and `method = "permutation"` in
  [`mosaic_test()`](https://pak.dynasite.org/Nestimate/reference/mosaic_test.md):
  Pearson’s chi-square referred to 10,000 shuffles of whole actors
  between the levels of the variable that is constant within actors (a
  group, a condition, a grade band). `mosaic_plot(seed = )` fixes the
  shuffles.
- New `nested_method = "gee_adjusted"` (`method = "gee_adjusted"` in
  [`mosaic_test()`](https://pak.dynasite.org/Nestimate/reference/mosaic_test.md)):
  the GEE Wald test with the bias-reduced cluster-robust covariance of
  Bell and McCaffrey (2002), reported as an F statistic with estimated
  denominator degrees of freedom (Pustejovsky and Tipton 2018).
- [`mosaic_test()`](https://pak.dynasite.org/Nestimate/reference/mosaic_test.md)
  runs the two new tests only when asked for, and its `note` column no
  longer carries a remark on the GEE row. The help pages of the nested
  tests say what each computes.

## Nestimate 1.3.20

- Landscape figures: long state names are wrapped and no longer run into
  the rings, state names and values in light colours are darkened, long
  arrows of one window no longer lie on top of each other, the end caps
  stay wide enough with many periods, and the 3D views label the second
  axis with its periods instead of numbering the states.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
  [`stability_landscape()`](https://pak.dynasite.org/Nestimate/reference/stability_landscape.md)
  with more than three states writes the dwell and the share under each
  cup; the exit probabilities are in `summary(x, table = "exits")`. The
  circulation view carries no point markers.
- The 3D surfaces of
  [`landscape_trend()`](https://pak.dynasite.org/Nestimate/reference/landscape_trend.md),
  [`landscape_surface()`](https://pak.dynasite.org/Nestimate/reference/landscape_surface.md)
  and the circulation view draw a box wider than deep: the states axis
  takes a third of the number of states times the depth (between 1 and
  2.5), so five or more cups are no longer squeezed side by side. Each
  surface figure has a colour key for its depth (or potential).

## Nestimate 1.3.19

- The figures of
  [`stability_landscape()`](https://pak.dynasite.org/Nestimate/reference/stability_landscape.md),
  [`landscape_surface()`](https://pak.dynasite.org/Nestimate/reference/landscape_surface.md)
  and
  [`landscape_trend()`](https://pak.dynasite.org/Nestimate/reference/landscape_trend.md)
  no longer carry explanatory text underneath; the help pages hold it. A
  short note remains only when something is not drawn or is capped.

## Nestimate 1.3.18

- `landscape_trend(periods = "Month")` and
  `sequence_plot(periods = "Month")` read the column from the network;
  it no longer has to be in `session`.
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
  keeps the columns of every event in the new `$event_metadata` (ids and
  free text excepted), and the sequences are split by it.
  [`sequence_plot()`](https://pak.dynasite.org/Nestimate/reference/sequence_plot.md)
  drew all of an actor’s actions in their most frequent period before.
- `plot(type = "timeline")`, `"rings"` and `"wheel"` of a
  [`landscape_trend()`](https://pak.dynasite.org/Nestimate/reference/landscape_trend.md)
  with more than 20 windows draw at most 12 evenly spaced ones, separate
  windows (1-50, 51-100, …) where possible, and the caption says so.
  Hundreds of overlapping windows squeezed the figure into an unreadable
  strip.

## Nestimate 1.3.17

- Fixed:
  [`sequence_plot()`](https://pak.dynasite.org/Nestimate/reference/sequence_plot.md)
  and
  [`distribution_plot()`](https://pak.dynasite.org/Nestimate/reference/distribution_plot.md)
  of a grouped network stopped with “numbers of columns of arguments do
  not match” when the groups’ longest sequences differed in length.
- [`sequence_plot()`](https://pak.dynasite.org/Nestimate/reference/sequence_plot.md)’s
  default heatmap draws one panel per group, each with its own
  dendrogram, for a grouped network, a `group_tna`, a mixture fit and
  `group =`. It pooled the groups into one carpet before. A clustering
  with a distance matrix, or a given `tree`, stays one carpet; `tree`
  with `group` is an error.
- `sequence_plot(periods = )` reads grouped networks, clusterings and
  mixture fits, one panel per group or cluster.
- New `landscape_trend(periods = "day")`: one landscape per day (week,
  session, …) in the data, each with its own tick, for a network built
  with `actor` and `session = "day"`. Actors are resampled, not their
  days.
- Text periods that end in a number are ordered by it: `"day 10"`
  follows `"day 9"`, not `"day 1"`.
- Fixed: `main` was not visible above grouped sequence and distribution
  plots.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
  [`landscape_trend()`](https://pak.dynasite.org/Nestimate/reference/landscape_trend.md)
  along time leaves out windows at the ends that hold under 10% of the
  fullest window’s transitions, and says how many; the new `min_share`
  sets the share (`0` draws all). State labels no longer overlap or get
  cut off, and the lines carry no point markers.

## Nestimate 1.3.16

- New tutorial on the website: Regression Transition Network Analysis
  (RTNA) with the Nestimate R package. It shows how to test what
  transitions depend on, such as skill, course week or grades, on
  simulated data that can be downloaded.

## Nestimate 1.3.15

- The declared equivalence tests cover
  [`bayes_certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md)
  under its new name (`tests/equivalence/verify.json` lists it beside
  [`certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md)).

## Nestimate 1.3.14

- `bayes_compare(actor = )` adds one adaptive stage to its importance
  sampler (population Monte Carlo; Cappé et al., 2004). The first set of
  draws is weighted to the posterior, the proposal is moved to where
  those draws lie, and a second set is drawn. When actors barely differ,
  the first set alone kept as few as 50 effective draws of 40,000, so
  one or two states warned `nestimate_no_converge` at any seed on
  `group_regulation_long` with `actor = "Group"`; they now keep 6,000 to
  18,000 and do not warn. **Hierarchical results change** under the same
  seed. Hierarchical frequency comparisons take about twice as long.

## Nestimate 1.3.13

- [`certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md)
  is now
  [`bayes_certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md),
  named like the other Bayesian functions.
  [`certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md)
  still works.
- New vignette, *Bayesian Inference for Transition Networks*:
  [`bayes_certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md),
  [`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md),
  [`bayes_cooccurrence()`](https://pak.dynasite.org/Nestimate/reference/bayes_cooccurrence.md),
  [`bayes_sensitivity()`](https://pak.dynasite.org/Nestimate/reference/bayes_sensitivity.md)
  and
  [`entropy_bayes()`](https://pak.dynasite.org/Nestimate/reference/entropy_bayes.md)
  on one dataset, each with a table of its arguments.
- [`summary()`](https://rdrr.io/r/base/summary.html) of an
  [`entropy_bayes()`](https://pak.dynasite.org/Nestimate/reference/entropy_bayes.md)
  result returns a data frame instead of printing two tables: one row
  per edge by default, one row per chain-level quantity with
  `table = "chain"`. For a group the default is now the edge table.
- The
  [`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md)
  help page shows the `prior_icc` and `prior_spread` paragraph in full;
  in 1.3.12 it was cut at a percent sign.

## Nestimate 1.3.12

- `bayes_compare(actor = )` samples the hierarchical posteriors by
  importance resampling (Rubin, 1988) instead of a normal approximation,
  which missed skewed posteriors: intervals of large rate and choice
  ratios covered the truth 72% of the time, now 94%. **Hierarchical
  results change** under the same seed.
- [`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md)
  gains `prior_icc` and `prior_spread`, the prior on how much actors
  differ. The default is wider (ICC 0.05, spread 2.5; before, spread
  1.5), so the ICC’s intervals cover 0.91 to 0.99 instead of 0.37 to
  0.99.
- Fixed: `exposure = "transitions"` with an actor who has only one-state
  sequences stopped with an error.
- [`subtract_networks()`](https://pak.dynasite.org/Nestimate/reference/subtract_networks.md)
  points to `cograph::splot(d)`.

## Nestimate 1.3.11

- [`print()`](https://rdrr.io/r/base/print.html) of a
  [`bayes_sensitivity()`](https://pak.dynasite.org/Nestimate/reference/bayes_sensitivity.md)
  result points to `summary(x, run = )` and `plot(x, run = )` instead of
  the `$fits` list.
- [`summary()`](https://rdrr.io/r/base/summary.html) of a transition
  regression documents that `deviance` is the fitting function’s, so for
  a penalized state it includes the penalty;
  [`logLik()`](https://rdrr.io/r/stats/logLik.html) is unpenalized.
- Declared equivalence tests for `certainty(actor = )` (design effects
  against an independent moment estimate),
  [`bayes_cooccurrence()`](https://pak.dynasite.org/Nestimate/reference/bayes_cooccurrence.md),
  [`cooccurrence_pair()`](https://pak.dynasite.org/Nestimate/reference/cooccurrence_pair.md),
  [`bayes_sensitivity()`](https://pak.dynasite.org/Nestimate/reference/bayes_sensitivity.md),
  and the remaining transition-regression methods
  ([`coef()`](https://rdrr.io/r/stats/coef.html),
  [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`nobs()`](https://rdrr.io/r/stats/nobs.html),
  [`simulate()`](https://rdrr.io/r/stats/simulate.html),
  [`transition_cv()`](https://pak.dynasite.org/Nestimate/reference/transition_cv.md),
  `within_between`, and
  [`summary()`](https://rdrr.io/r/base/summary.html) of a mixed fit
  against glmmTMB). These tests are not part of the CRAN build.

## Nestimate 1.3.10

- `certainty(actor = )` estimates each state’s design effect by moments,
  from the Pearson chi-square of the actors x destinations table (Brier,
  1980; Koehler & Wilson, 1986). The hierarchical fit of 1.3.9 drew the
  concentration from its prior when the data said little, so identical
  actors got design effects of 1.1 to 1.7 and a state every actor left
  for the same place got 8; the moment estimate is 1 or close to it
  there. `summary(x, table = "states")` reports `icc` in place of
  `alpha` and `converged`.
- [`summary()`](https://rdrr.io/r/base/summary.html) of a grouped
  bootstrap or certainty no longer fails when a network has no edges.
- Clearer errors: `certainty(actor = )` on a network without its
  sequences, and `actor =` on a one-hot network whose own actor column
  is missing.

## Nestimate 1.3.9

- [`certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md)
  gains `actor` and `min_actors`: with sequences nested in actors, each
  state’s counts are divided by a design effect estimated with a
  hierarchical Dirichlet-Multinomial, so the intervals follow the
  effective number of transitions. When the actors are alike nothing
  changes; when they differ the pooled intervals were too narrow
  (coverage 0.61 at 95% in a simulation, 0.95 with `actor`).
  `summary(x, table = "states")` gives the design effect per state, the
  edge summary gains `nested`, and
  [`summary()`](https://rdrr.io/r/base/summary.html) of a grouped result
  takes `table`.
- [`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)
  gains `within_between`: a numeric covariate is split into its mean
  over the actor’s departures from each origin state (`v_between`) and
  the deviation from it (`v_within`) (Curran & Bauer, 2011; Bell &
  Jones, 2015), in the ordinary and the mixed model.
- `actor =` works on one-hot networks in
  [`certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md),
  [`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md),
  [`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
  and
  [`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md);
  the time-point rows are mapped to the network’s own units. It used to
  stop with a count mismatch.

## Nestimate 1.3.8

- `bayes_compare(actor = )`: a hierarchical fit (the negative binomial
  for volume, the Dirichlet-Multinomial for choice) that does not
  converge now warns with class `nestimate_no_converge`, naming the
  model, the network and the states. It used to pass unreported.

## Nestimate 1.3.7

- [`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md)
  on frequency networks fits a Gamma-Poisson rate model (Johnston &
  Jendoubi, 2026): each transition’s rate is the volume of moves out of
  its state times the choice of where they go, and edges are compared as
  rate ratios with credible intervals. **Results for frequency networks
  change**: the estimates, intervals and flagged edges differ from
  1.3.6, the result gains class `net_bayes_rate`, the fields
  `mean_threshold` and `bound_threshold` and the summary column
  `ci_width` are gone for frequency networks, and
  [`summary()`](https://rdrr.io/r/base/summary.html) gains `ratio`,
  `volume_ratio`, `choice_ratio` and their intervals. Relative networks
  give the same results as 1.3.6.
- [`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md)
  gains `actor`, a hierarchical comparison with units nested in actors
  (a Dirichlet-Multinomial for relative networks and a negative binomial
  for frequency networks, both by Laplace approximation), and
  `exposure`, `ratio_threshold`, `ratio_bound`, `min_count` and
  `min_actors`. `plot(type = "split")` draws the volume, choice and rate
  panels of a frequency comparison.
- New
  [`bayes_cooccurrence()`](https://pak.dynasite.org/Nestimate/reference/bayes_cooccurrence.md):
  a Bayesian comparison of two groups’ co-occurrence networks as lift
  ratios, standardised for unit size, with a Bayesian bootstrap over
  actors when `actor` is given.
  [`cooccurrence_pair()`](https://pak.dynasite.org/Nestimate/reference/cooccurrence_pair.md)
  gives the 2 x 2 tables behind one pair.
- New
  [`bayes_sensitivity()`](https://pak.dynasite.org/Nestimate/reference/bayes_sensitivity.md):
  reruns a Bayesian comparison with one setting changed at a time and
  reports which edges stay, leave or join the credible set.
- The nodes of every Bayesian comparison plot are filled with the
  states’ own colours
  ([`state_colors()`](https://pak.dynasite.org/Nestimate/reference/state_colors.md),
  `state_colors =` for one figure); blue and red mark direction on the
  edges only. A state whose volume or prevalence differs credibly shows
  its ratio under its name.

## Nestimate 1.3.6

- The package site builds again: a suggested package of the development
  version of cograph left CRAN and stopped the build after 1.3.2.

## Nestimate 1.3.5

- `plot(type = "dumbbell")` of a
  [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
  table: the title gives the values compared beside their labels
  (`50.6 (p25)`), each row’s number carries the interval of the
  difference, the probability axis starts at zero, and the labels have
  room at the right edge.

## Nestimate 1.3.4

- [`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)
  gains `mixed = TRUE`: the regression with random intercepts per
  `actor` and per `unit` within an actor (for example per student and
  per chat) for every next state. It is fitted with glmmTMB, a suggested
  package, and the call says how to install it when it is missing.
  [`summary()`](https://rdrr.io/r/base/summary.html) gives the standard
  deviations of the random intercepts per origin state, and
  [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
  reads the fit into the same table as for the default fit, with
  intervals from draws of the fixed effects, so the same plots apply.
  Covariates must be constant within a sequence. The model is a Poisson
  surrogate of the multinomial mixed logit: in simulation its contrasts
  were close to the truth, while the standard deviations of the random
  intercepts need many departures per unit and came out too small, so
  they are lower bounds.
- `transition_effects(adjust = )` takes `TRUE` or `FALSE` (default):
  `TRUE` reports the bootstrap p-value and Storey’s adjusted value. The
  types `"storey"` and `"none"` are still accepted, as is `"interval"`
  for `FALSE`.

## Nestimate 1.3.3

- [`landscape_trend()`](https://pak.dynasite.org/Nestimate/reference/landscape_trend.md)
  flow views: a trend with one window draws a “not estimable” panel in
  `plot(type = "circulation")` instead of a persp error; blocks that all
  have size 0 draw empty rings and wheels; networks traced along a
  covariate number their positions within each network, and each
  network’s end caps hold its own last window; the wheel names the
  states beside the start cap.
- The flows and circulation tables gain `resamples`, the resamples each
  interval rests on.
- The change network of
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
  [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
  table labels each edge with the signed difference in probability
  (`-0.13`), so a fall cannot be read as a rise;
  `label_with = "probabilities"` gives the two probabilities, which now
  always read reference first (the arrow used to turn with the edge,
  `0.12 <- 0.24`). A key under the network says what the colours, the
  line types and the labels mean (`key = FALSE` omits it). Every drawn
  change is labelled by default (`label_top = Inf`, was 8), and a label
  moves along its edge when a node or another label is in the way.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
  [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
  table gains two views. `type = "dumbbell"` draws one row per
  transition whose interval excludes zero, from its probability at the
  reference value to its probability at the comparison value, so level,
  direction and size are read together. `type = "terms"` draws the same
  transitions under every covariate of the table, each difference with
  its interval.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
  [`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md)
  gains `type = "panels"` (one panel per transition, on its own scale,
  coloured by whether its change rises, falls or is unclear) and
  `type = "composition"` (for each origin state in `from`, where its
  departures go along the covariate, as stacked areas that sum to one).
- `plot(curve, top_n = )` with more than six lines no longer drops point
  shapes with a warning. `plot(fit, term = , value = )` and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of several
  change networks lay up to four networks in one row instead of a square
  grid. The bars of one contrast are titled with the covariate.
- `plot(type = "bars")` of a
  [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
  table marks each interval that excludes zero with a star, and its
  legend names the values compared (`higher at p75`, `higher at p25`)
  instead of “the comparison” and “the reference”. `type = "dumbbell"`
  is redrawn to be read at page width: an open circle at the reference
  value and a filled circle at the comparison value joined by a solid
  bar (no arrow heads, no dashed lines), the signed difference printed
  beside each row, several contrasts stacked one above the other on one
  probability scale, and a caption naming the two values.
- [`summary()`](https://rdrr.io/r/base/summary.html) of a
  [`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)
  fit restored with [`readRDS()`](https://rdrr.io/r/base/readRDS.html)
  or from a knitr cache reported 0 parameters for every origin state
  when the fitting package had not been loaded in the session; it now
  reports the coefficient counts.
- [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
  and
  [`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md)
  leave an origin state out of a bootstrap draw when its refit did not
  converge, instead of using its predictions.
  [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
  gains `min_resamples` (default half of `iter`): an interval resting on
  fewer usable draws is reported as unavailable, with a warning of class
  `nestimate_few_resamples`. `as.data.frame(x, what = "support")`
  returns one row per origin state with its transitions, the resampled
  units that contribute a departure, the estimator, the refits that did
  not converge and the fewest usable draws among its tested transitions.
- A
  [`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)
  fit gains [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`nobs()`](https://rdrr.io/r/stats/nobs.html) and
  [`coef()`](https://rdrr.io/r/stats/coef.html), so
  [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) work. The log-likelihood
  is read from the fitted probabilities and is unpenalised under every
  estimator (the deviance of a penalised origin state includes its
  penalty); [`logLik()`](https://rdrr.io/r/stats/logLik.html) warns with
  class `nestimate_penalized_df` when penalised origin states make the
  degrees of freedom, and so AIC and BIC, approximate.
  [`coef()`](https://rdrr.io/r/stats/coef.html) returns one row per
  coefficient (`from`, `to`, `baseline`, `term`, `estimate`).
- New
  [`transition_cv()`](https://pak.dynasite.org/Nestimate/reference/transition_cv.md)
  compares transition regressions on actors left out of the fit: every
  model is refitted without one fold of actors and scored by its log
  loss on their transitions, and the difference from the first model is
  given with an interval from resampling actors. It respects the
  clustering that [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) ignore.
- New [`simulate()`](https://rdrr.io/r/stats/simulate.html) method for a
  [`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)
  fit: sequences that keep the first state, length and covariates of the
  observed ones, with every following state drawn from the fitted
  probabilities at that step. Returns one row per simulated transition.
- [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) of a
  [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
  table returns every tested transition as a plain data frame, with
  `direction` (`"rises"`, `"falls"`, `"unclear"`, `"unavailable"`) and
  `term =` to keep one covariate.

## Nestimate 1.3.2

- [`landscape_trend()`](https://pak.dynasite.org/Nestimate/reference/landscape_trend.md)
  sizes its windows by the sequence length: `window = 0.2` (the new
  default) is 20% of the length, rounded and kept within the new
  `window_limits = c(3, Inf)` and below the length, so 15 time points
  give 3-step windows and 50 give 10. A whole number still sets the
  window directly. The default was a fixed 5 steps, whose overlapping
  windows averaged course-to-course changes away.
  [`print()`](https://rdrr.io/r/base/print.html) reports the window and
  the share it came from.
- [`landscape_trend()`](https://pak.dynasite.org/Nestimate/reference/landscape_trend.md)
  records the net movement between every pair of states in each window
  or slice, and the net flux of each window’s stationary chain, with
  intervals from the same resamples: `summary(x, table = "flows")` and
  `summary(x, table = "circulation")`. Four new views draw them, with
  straight tapered arrows for the movements whose interval excludes 0
  (`arrows = "all"` or `"none"`): `plot(x, type = "timeline")` (one row
  of blocks per state, as thick as its height, with start and end caps),
  `"rings"` (the same on concentric rings), `"wheel"` (a circular index
  plot) and `"circulation"` (the occupancy surface with each cup’s floor
  traced and the circulation over its ridges). The heights and their
  intervals are unchanged.

## Nestimate 1.3.1

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) of a
  [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
  table take `term =`, which selects one covariate of a table computed
  for several, so each covariate’s change network, bars or summary is
  drawn or listed by one call.

## Nestimate 1.3.0

- Transition regression accepts character state labels in transition
  tables and reuses converged maximum-likelihood fits during automatic
  estimator selection.
- Predictions identify unsupported origin states. Contrast summaries and
  agreement checks distinguish unavailable intervals from intervals that
  include zero.
- Transition curves report the requested interval coverage and use a
  legend to identify transitions without overlapping endpoint labels.

## Nestimate 1.2.1

### New

- **Transition regression.**
  [`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)
  regresses the next state on covariates, one multinomial logit per
  current state; with no covariates it reproduces the TNA weights. It
  reads a network directly, including a grouped network or a clustering,
  whose group or cluster becomes a covariate, and joins covariates kept
  in a table of their own (`covariate_data`, `by`).
  [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
  gives the difference and the ratio between the networks predicted at
  two values of a covariate, for every transition, with intervals from a
  bootstrap of the `actor` units, and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws it as a
  network of changes.
  [`predicted_network()`](https://pak.dynasite.org/Nestimate/reference/predicted_network.md)
  returns the network at one value,
  [`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md)
  the probabilities along a numeric covariate,
  [`effects_agreement()`](https://pak.dynasite.org/Nestimate/reference/effects_agreement.md)
  compares two contrast tables, and
  [`transition_scope()`](https://pak.dynasite.org/Nestimate/reference/transition_scope.md)
  tells transitions inside one unit (such as one message) from
  transitions across units. Without `term`,
  [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
  reports every covariate from one bootstrap; without `values`, a
  numeric covariate is compared at its 25th and 75th percentile and a
  factor at each level against the first. `update(fit, covariates = )`
  refits with one argument changed.

### Fixed

- **[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
  network** works without loading cograph first. Before, a network, a
  group of networks, a multilevel network and a bootstrap or permutation
  result fell through to base
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and failed
  with “‘x’ is a list, but does not have components ‘x’ and ‘y’”; a
  single bootstrap or permutation result failed even with cograph
  loaded. They now draw with cograph, and without it stop with an error
  that says to install it.

## Nestimate 1.2.0

CRAN release: 2026-11-26

This version collects everything since 0.9.24, the last release on CRAN.
Some results are refined and some functions now ask you to say what your
columns are; see “Refined results” and “What works differently”.

### New

- **Latency networks.** `build_network(method = "latency")` builds a
  reply network in which faster replies carry more weight (Templeton et
  al. 2022).
- **Stability landscapes.**
  [`stability_landscape()`](https://pak.dynasite.org/Nestimate/reference/stability_landscape.md)
  draws each state as a cup whose depth shows how long people stay in
  it.
  [`landscape_trend()`](https://pak.dynasite.org/Nestimate/reference/landscape_trend.md)
  follows the depths over time or along a covariate, and
  [`landscape_surface()`](https://pak.dynasite.org/Nestimate/reference/landscape_surface.md)
  draws them along a measure of stability.
- **Sequence patterns and indices.**
  [`sequence_patterns()`](https://pak.dynasite.org/Nestimate/reference/sequence_patterns.md)
  finds the patterns in sequences and tests them between groups.
  [`sequence_metrics()`](https://pak.dynasite.org/Nestimate/reference/sequence_metrics.md)
  computes 23 indices for each sequence (entropy, turbulence,
  complexity, spells and others) and compares them between groups.
  [`pattern_outcome()`](https://pak.dynasite.org/Nestimate/reference/pattern_outcome.md)
  relates patterns to an outcome, and
  [`extract_sequences()`](https://pak.dynasite.org/Nestimate/reference/extract_sequences.md)
  returns the sequences behind any input.
- **Phases.**
  [`mark_phases()`](https://pak.dynasite.org/Nestimate/reference/mark_phases.md)
  splits each person’s events into phases, so
  `build_network(group = "phase")` gives one network per phase.
- **Nested data.**
  [`mosaic_test()`](https://pak.dynasite.org/Nestimate/reference/mosaic_test.md)
  tests counts nested in people or teams, and
  [`mosaic_plot()`](https://pak.dynasite.org/Nestimate/reference/mosaic_plot.md)
  and
  [`mosaic_analysis()`](https://pak.dynasite.org/Nestimate/reference/mosaic_analysis.md)
  take `nested` and `actor`.
  [`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md),
  [`centrality_stability()`](https://pak.dynasite.org/Nestimate/reference/centrality_stability.md)
  and
  [`casedrop_reliability()`](https://pak.dynasite.org/Nestimate/reference/casedrop_reliability.md)
  take `actor` to resample whole people.
- **Entropy over time.**
  [`entropy_trajectory()`](https://pak.dynasite.org/Nestimate/reference/entropy_trajectory.md)
  reads sequences as well as event logs, and its plot shows a bootstrap
  band around each trend.
- **Sequence plots by period.**
  [`sequence_plot()`](https://pak.dynasite.org/Nestimate/reference/sequence_plot.md)
  can show actions per day, week or month (`periods`), and both
  [`sequence_plot()`](https://pak.dynasite.org/Nestimate/reference/sequence_plot.md)
  and
  [`distribution_plot()`](https://pak.dynasite.org/Nestimate/reference/distribution_plot.md)
  can drop rare columns (`trim`).
- **tna models** can be passed wherever a network or sequences are
  accepted.
- **New dataset** `daily_actions`: the learning actions of 30 students
  over seven days (simulated).
- Smaller additions:
  [`node_clusters()`](https://pak.dynasite.org/Nestimate/reference/hypergraph_cluster.md),
  [`label_predictions()`](https://pak.dynasite.org/Nestimate/reference/hypergraph_transduction.md)
  and
  [`label_scores()`](https://pak.dynasite.org/Nestimate/reference/hypergraph_transduction.md);
  [`nct()`](https://pak.dynasite.org/Nestimate/reference/nct.md) handles
  missing values and constant variables;
  [`extract_edges()`](https://pak.dynasite.org/Nestimate/reference/extract_edges.md)
  and
  [`extract_initial_probs()`](https://pak.dynasite.org/Nestimate/reference/extract_initial_probs.md)
  read a group of networks; the `build_*()` shortcuts take `group`,
  `scaling`, `threshold` and `params`;
  [`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
  reads edge lists;
  [`cooccurrence()`](https://pak.dynasite.org/Nestimate/reference/cooccurrence.md)
  and
  [`association_rules()`](https://pak.dynasite.org/Nestimate/reference/association_rules.md)
  read 0/1 tables (`format = "binary"`);
  [`compare_networks()`](https://pak.dynasite.org/Nestimate/reference/compare_networks.md)
  marks significant differences in its difference plot; `window_size` in
  `build_network(params = )` now works as in tna.

### Refined results

These functions give refined results since 0.9.24.

- [`nct()`](https://pak.dynasite.org/Nestimate/reference/nct.md)
  reported the structure test as the strength test and the other way
  round, and [`summary()`](https://rdrr.io/r/base/summary.html) swapped
  the in- and out-strength spreads.
- [`build_mlvar()`](https://pak.dynasite.org/Nestimate/reference/build_mlvar.md)
  drew temporal edges in the wrong direction (from outcome to
  predictor).
- [`sequence_compare()`](https://pak.dynasite.org/Nestimate/reference/sequence_compare.md)
  effect sizes changed with `min_freq`.
- [`build_hypa()`](https://pak.dynasite.org/Nestimate/reference/build_hypa.md)
  flagged anomalies in first-order data, which has none; it now uses a
  strength-preserving null. `build_hon(method = "hon")` now matches
  pyHON, and `method = "hon+"` missed some rules.
- [`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
  and `compare_networks(test = "permutation")` accepted two networks
  estimated in different ways (say Pearson and Spearman) and reported
  the difference as a difference between the groups. They now refuse.
- [`boot_glasso()`](https://pak.dynasite.org/Nestimate/reference/boot_glasso.md),
  [`build_mcml_pc()`](https://pak.dynasite.org/Nestimate/reference/build_mcml_pc.md)
  and
  [`loading_stability()`](https://pak.dynasite.org/Nestimate/reference/loading_stability.md)
  ignored the network’s own estimator settings.
- Numbers were corrected in centrality (`BetweennessRSP`, betweenness
  ties, min-max normalisation),
  [`net_prune()`](https://pak.dynasite.org/Nestimate/reference/net_prune.md),
  [`build_mmm()`](https://pak.dynasite.org/Nestimate/reference/build_mmm.md),
  [`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md),
  [`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md),
  [`passage_time()`](https://pak.dynasite.org/Nestimate/reference/passage_time.md),
  [`chain_structure()`](https://pak.dynasite.org/Nestimate/reference/chain_structure.md),
  [`markov_stability()`](https://pak.dynasite.org/Nestimate/reference/markov_stability.md),
  [`entropy_bayes()`](https://pak.dynasite.org/Nestimate/reference/entropy_bayes.md),
  [`hypergraph_centrality()`](https://pak.dynasite.org/Nestimate/reference/hypergraph_centrality.md),
  [`q_analysis()`](https://pak.dynasite.org/Nestimate/reference/q_analysis.md),
  [`persistent_homology()`](https://pak.dynasite.org/Nestimate/reference/persistent_homology.md),
  [`betti_numbers()`](https://pak.dynasite.org/Nestimate/reference/betti_numbers.md),
  [`bottleneck_distance()`](https://pak.dynasite.org/Nestimate/reference/bottleneck_distance.md),
  [`pathways()`](https://pak.dynasite.org/Nestimate/reference/pathways.md),
  [`mogen_transitions()`](https://pak.dynasite.org/Nestimate/reference/mogen_transitions.md),
  [`extract_initial_probs()`](https://pak.dynasite.org/Nestimate/reference/extract_initial_probs.md),
  [`mosaic_analysis()`](https://pak.dynasite.org/Nestimate/reference/mosaic_analysis.md),
  [`predict_links()`](https://pak.dynasite.org/Nestimate/reference/predict_links.md)
  (ties),
  [`evaluate_links()`](https://pak.dynasite.org/Nestimate/reference/evaluate_links.md),
  and the smoothing of
  [`landscape_surface()`](https://pak.dynasite.org/Nestimate/reference/landscape_surface.md)
  and
  [`landscape_trend()`](https://pak.dynasite.org/Nestimate/reference/landscape_trend.md).

### What works differently

- **Say which column is which.** Nestimate no longer guesses a column’s
  role from its name. Give `action`, `actor` and `time` for an event
  log, or `state_cols` for wide data, and `format = "onehot"` for 0/1
  code columns. Extra columns in wide data (metadata, `actor`, `time`,
  `order`) are no longer read as states. Times must include a four-digit
  year.
- **Results are tables.** These used to return lists or wide tables and
  now return one data frame, one row per item, with a `group` column
  when groups are compared: `sequence_metrics(group = )`,
  `sequence_patterns(group = )`,
  [`net_centrality()`](https://pak.dynasite.org/Nestimate/reference/net_centrality.md)
  on several networks, and
  [`summary()`](https://rdrr.io/r/base/summary.html) of a grouped
  network,
  [`passage_time()`](https://pak.dynasite.org/Nestimate/reference/passage_time.md),
  [`transition_entropy()`](https://pak.dynasite.org/Nestimate/reference/transition_entropy.md),
  [`chain_structure()`](https://pak.dynasite.org/Nestimate/reference/chain_structure.md),
  [`markov_stability()`](https://pak.dynasite.org/Nestimate/reference/markov_stability.md)
  and [`nct()`](https://pak.dynasite.org/Nestimate/reference/nct.md).
  `format = "wide"` gives the old layout; `table =` picks the second
  table where there is one. Printing shows the first rows,
  [`summary()`](https://rdrr.io/r/base/summary.html) all of them.
- **Printing a network** lists its strongest edges instead of the whole
  weight matrix.
- **New defaults.**
  [`build_mogen()`](https://pak.dynasite.org/Nestimate/reference/build_mogen.md)
  and
  [`markov_order_test()`](https://pak.dynasite.org/Nestimate/reference/markov_order_test.md)
  use `dof = "paths"` (`dof = "observed"` gives the old values).
  [`casedrop_reliability()`](https://pak.dynasite.org/Nestimate/reference/casedrop_reliability.md)
  compares only the edges a transition network has (`target = "all"`
  gives the old values), and it and
  [`centrality_stability()`](https://pak.dynasite.org/Nestimate/reference/centrality_stability.md)
  count a subset that fails as below the threshold.
- **Renamed.**
  [`vertex_compare()`](https://pak.dynasite.org/Nestimate/reference/vertex_compare.md)
  columns are `observed_x` and `observed_y`;
  `plot_state_frequencies(colors = )` is `state_colors =` (the old name
  still works, with a warning).
- **Refused inputs.** Functions that read sequences refuse one-hot
  networks and association networks (correlation, partial correlation,
  glasso, Ising, mixed graphical models); resampling functions refuse a
  single sequence and networks built with `level`; latency networks can
  only be bootstrapped; Markov measures refuse correlation networks;
  [`entropy_trajectory()`](https://pak.dynasite.org/Nestimate/reference/entropy_trajectory.md)
  refuses missing times.
- `scaling = "normalize"` on an undirected network returns a directed
  network when the rows no longer match the columns.
- Arguments of
  [`sequence_plot()`](https://pak.dynasite.org/Nestimate/reference/sequence_plot.md)
  after `group` must be named.
- `prepare_onehot()` and `plot_mosaic()` are no longer exported.
- `seed =` no longer changes your session’s random numbers.

### Documentation

- “Comparing sequences between groups” is now an article on the package
  website instead of a vignette installed with the package; its address,
  PDF and DOI are unchanged.
- Examples use 20 resamples (200 posterior draws) so they run quickly; a
  real analysis uses 1,000 or more.

### Colours

Every figure colours states the same way: with no colours set, states
get colour-blind-safe Okabe-Ito colours in alphabetical order, and
anything derived from a network keeps its colours. Plots that used
rainbow, viridis or red-green now use these colours, with shapes or line
types where colour alone separated groups.

### Other fixes

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of
  [`entropy_trajectory()`](https://pak.dynasite.org/Nestimate/reference/entropy_trajectory.md)
  dropped groups with few windows.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of
  [`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md)
  failed on a group of networks.
- `landscape_trend(along = )` failed on averaged metadata.
- Colours set with
  [`set_state_colors()`](https://pak.dynasite.org/Nestimate/reference/set_state_colors.md)
  were lost after clustering.
- [`subset()`](https://rdrr.io/r/base/subset.html) of
  [`compare_networks()`](https://pak.dynasite.org/Nestimate/reference/compare_networks.md)
  tables printed only two decimals.
- Data with a single state failed in
  [`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md),
  [`path_dependence()`](https://pak.dynasite.org/Nestimate/reference/path_dependence.md)
  and
  [`predict_links()`](https://pak.dynasite.org/Nestimate/reference/predict_links.md).
- `labels =` did not relabel the stored data.
- [`sequence_plot()`](https://pak.dynasite.org/Nestimate/reference/sequence_plot.md)
  and
  [`distribution_plot()`](https://pak.dynasite.org/Nestimate/reference/distribution_plot.md)
  refused a data.table or tibble.
- [`cluster_network()`](https://pak.dynasite.org/Nestimate/reference/cluster_network.md)
  ignored its arguments.
- The pyramid plot of
  [`sequence_compare()`](https://pak.dynasite.org/Nestimate/reference/sequence_compare.md)
  cut off its counts, and its printout now shows one row per pattern and
  group.

## Nestimate 0.9.24

CRAN release: 2026-10-07

### Documentation

- Fixes to the 0.9.23 help-page merge, found in review:
  - Pages are named after their function again: `build_mcml` and
    `plot_state_frequencies` had been named after a
    [`print()`](https://rdrr.io/r/base/print.html) method, and their
    usage now lists the function before its methods.
  - The descriptions of 51 methods (what a plot draws, what a print
    shows) are restored, as a “Methods” section on each function’s page.
  - Each page’s `...` entry states what each method does with extra
    arguments: methods that reject them say so,
    [`plot.net_bayes()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md)
    names
    [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html),
    and the rest say they are ignored.
  - `compare_networks`: the `...` and `labels` entries no longer repeat;
    `net_edge_betweenness` and `net_pruning_details` no longer list a
    non-existent class.
  - Every S3 method has a documented return value.

### Behaviour notes

- The `mgm` estimator rejects `scale = FALSE` with a classed error
  (`nestimate_mgm_unscaled`); this started in 0.9.23 and was not listed
  there. Missing values are handled pairwise, now passed explicitly.

### Tests

- Two more reference-implementation tests (a hand-written linear solve
  for
  [`passage_time()`](https://pak.dynasite.org/Nestimate/reference/passage_time.md),
  a manual `multinom` re-computation) and unused reference helpers moved
  to the local suite; section headers that claimed equivalence tests are
  renamed. New tests: mgm on data with missing values, and the
  `scale = FALSE` error.

## Nestimate 0.3.0

CRAN release: 2026-04-08

- First release on CRAN.
