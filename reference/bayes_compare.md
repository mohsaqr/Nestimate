# Compare two transition networks with Bayesian models

`bayes_compare()` compares two transition networks edge by edge and
returns, for every transition, a posterior estimate of the difference
between the groups, a credible interval, and the probability that the
difference lies on its side of no difference. The model follows the
network type:

- Relative networks (`"relative"`, TNA):

  The transitions out of each state are a multinomial draw with a
  Dirichlet prior (the Dirichlet-Multinomial, DM). Groups are compared
  on the difference in transition probabilities, `prob_x - prob_y`.

- Frequency networks (`"frequency"`, FTNA):

  The count of each transition is Poisson given its rate per unit of
  `exposure`, with a Gamma prior (Gamma-Poisson). Groups are compared on
  the rate ratio. Every rate is the product of the rate of leaving the
  source state (its *volume*) and the share of those moves going to the
  target (the *choice*), so every rate ratio splits exactly into a
  volume ratio and a choice ratio. The choice part is the DM.

Without `actor`, every transition counts as an independent draw from one
network per group. With `actor`, the comparison allows for sequences
nested in actors (students, teams, projects): each actor has its own
network, scattered around the group network, and the groups are compared
on the average actor. How alike the actors are is estimated from the
data and reported as an intraclass correlation (ICC); when they are
alike the nested and independent results coincide, and when they are not
the nested intervals widen to reflect it and heavy users no longer
dominate the group network. (Statistically, the nested models are
hierarchical and the independent ones pooled.)

## Usage

``` r
bayes_compare(
  x,
  y = NULL,
  actor = NULL,
  exposure = "sequences",
  prior = 0.5,
  draws = 10000L,
  ci = 0.95,
  mean_threshold = 0.01,
  bound_threshold = 0.001,
  ratio_threshold = 1.1,
  ratio_bound = 1.02,
  min_count = 5L,
  min_actors = 3L,
  seed = NULL,
  prior_icc = 0.05,
  prior_spread = 2.5
)

# S3 method for class 'net_bayes'
print(x, ...)

# S3 method for class 'net_bayes'
summary(object, what = c("edges", "volume", "icc"), ...)

# S3 method for class 'net_bayes'
plot(
  x,
  type = c("network", "split"),
  significant_only = TRUE,
  title = NULL,
  state_colors = NULL,
  ...
)

# S3 method for class 'net_bayes_group'
print(x, ...)

# S3 method for class 'net_bayes_group'
plot(x, significant_only = TRUE, title = NULL, ...)

# S3 method for class 'net_bayes_group'
summary(object, ...)
```

## Arguments

- x:

  The first network: a `netobject` estimated with `"relative"` or
  `"frequency"` or one of their aliases, a `netobject_group`, or a
  `net_edge_betweenness` object. A bare `cograph_network` is recounted
  from the sequences it carries, and used only when they reproduce its
  weights; otherwise, and for an `mcml`, an error of class
  `nestimate_bad_input` is raised. Both networks must use the same
  method and hold the same nodes; any other method raises an error,
  because the model needs transition counts. A `tna` model or a
  `group_tna` (package tna) is first rebuilt as a network from its own
  sequences (see
  [`as_netobject()`](https://pak.dynasite.org/Nestimate/reference/as_netobject.md)).
  For the [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods: a
  `net_bayes` or a `net_bayes_group`.

- y:

  The second network, of the same kind as `x`. Default `NULL`: with a
  `netobject_group` as `x`, every pair of its groups is compared.

- actor:

  The column identifying the actor each sequence belongs to (for example
  `"Actor"`, `"student"` or `"project"`), looked up in the networks'
  metadata and then in their sequence data, as in
  [`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md).
  Default `NULL`: every transition treated as independent. With `actor`,
  the sequences are treated as nested in actors. The same actor may
  appear in both networks. A hierarchical fit that does not converge
  warns with class `nestimate_no_converge`, naming the states and the
  network.

- exposure:

  Frequency networks only: what the counts are a rate of. `"sequences"`
  (default) gives moves per sequence; `"transitions"` moves per move
  observed (each edge's share of all moves); `"actors"` moves per actor
  (needs `actor`); or a numeric vector `c(x, y)` of two positive
  exposures, which cannot be combined with `actor`. With `actor`, the
  per-actor exposure is the actor's number of sequences (or moves, or
  1). The rate ratios depend on this choice: it decides the question
  being asked.

- prior:

  The Dirichlet concentration (relative) or Gamma shape (frequency)
  added to every count. Default `0.5`, the Jeffreys prior.

- draws:

  The number of posterior draws behind the credible intervals, at
  least 2. Default `10000`.

- ci:

  The mass of the equal-tailed credible interval. Default `0.95`.

- mean_threshold:

  Relative networks: the absolute mean difference an edge must exceed to
  be flagged. Default `0.01`.

- bound_threshold:

  Relative networks: the absolute value the interval bound nearest zero
  must exceed. Default `0.001`.

- ratio_threshold:

  Frequency networks: the rate ratio an edge must be beyond (above it,
  or below its inverse) to be flagged. Default `1.1`.

- ratio_bound:

  Frequency networks: the value the interval bound nearest 1 must be
  beyond. Default `1.02`.

- min_count:

  Frequency networks: the fewest moves on an edge in *each* group for it
  to be flagged. With very few moves in one group the ratio is set
  mostly by the prior; such edges are reported with `rare = TRUE` and
  not flagged. Default `5`.

- min_actors:

  With `actor`: the fewest actors leaving a state, in each group, for
  that state to be fitted as nested; a state with fewer is fitted as
  independent. Default `3`.

- seed:

  An integer that makes the draws reproducible; the session's own random
  stream is left as it was. Default `NULL`.

- prior_icc, prior_spread:

  With `actor`: the prior on how much the actors differ. `prior_icc` is
  the ICC the prior is centred on (a number between 0 and 1, default
  `0.05`); `prior_spread` is the standard deviation of the log
  concentration around it (default `2.5`). In a simulation study with
  ICCs from 0.002 to 0.67 and 10 to 40 actors per group, the default's
  intervals at level 0.95 covered the true ICC with probability 0.91 to
  0.99 and the transition-probability differences with 0.93 to 0.97; a
  spread of 1.5 (the value before Nestimate 1.3.12) covered the ICC with
  0.37 to 0.99, missing where actors differ much more or much less than
  the centre. A smaller spread suits data where the size of the actor
  differences is known;
  [`bayes_sensitivity()`](https://pak.dynasite.org/Nestimate/reference/bayes_sensitivity.md)
  shows whether the flagged edges depend on it, for example
  `bayes_sensitivity(fit, prior_spread = c(1.5, 2.5, 4))`.

- ...:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html) with
  `type = "network"`: further arguments for
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
  when cograph is installed. Otherwise ignored.

- object:

  For [`summary()`](https://rdrr.io/r/base/summary.html): a `net_bayes`
  or `net_bayes_group`.

- what:

  For [`summary()`](https://rdrr.io/r/base/summary.html): `"edges"`
  (default), `"volume"` (frequency networks: one row per state) or
  `"icc"` (with `actor`: one row per state).

- type:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html):
  `"network"` (default) draws the difference network with
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html);
  `"split"` (frequency networks) draws it as three networks side by
  side: volume on the nodes, choice on the edges, and the rate ratio,
  their product.

- significant_only:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html): whether
  to draw only the flagged edges. Default `TRUE`.

- title:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html): the plot
  title. Default `NULL`, a title naming the comparison.

- state_colors:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html): colours
  for the states, a named vector as in
  [`set_state_colors()`](https://pak.dynasite.org/Nestimate/reference/set_state_colors.md).
  Default `NULL`: the colours of the network `x`, so each state is drawn
  as in every other figure. Changes this figure only.

## Value

A `net_bayes` object (class
`c("net_bayes", "netdifference", "net_permutation")`; for frequency
networks also `"net_bayes_rate"`), or a `net_bayes_group` for a group
input. It carries the fields of a
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
result, so it is accepted wherever a `net_permutation` is. Its fields:

- x, y:

  The two input networks.

- diff:

  Relative: posterior mean difference in transition probability.
  Frequency: posterior median log rate ratio (so the difference verbs
  and plots read positive as higher in `x`).

- difference_matrix, diff_sig:

  `diff`, and `diff` where flagged.

- ci_lower, ci_upper:

  Interval bounds on the scale of `diff` (for frequency networks, of the
  log rate ratio), so every consumer of a `net_permutation` reads `diff`
  and its interval on one scale.

- ratio, ratio_lower, ratio_upper:

  Frequency only: the posterior median rate ratio and its interval.

- p_difference:

  The probability of direction \\p_d\\: the posterior share of the
  difference on its more probable side of no difference (of 0 for
  relative networks, of 1 for the rate ratio), so it lies between 0.5
  and 1.

- p_values, p_bayes:

  The same matrix: the two-sided Bayesian p-equivalent \\2(1 - p_d)\\.
  It is not a p-value.

- effect_size:

  The posterior mean of the difference (frequency: of the log rate
  ratio) over its posterior SD; 0 where that SD is 0.

- prob_x, prob_y:

  Relative: posterior mean transition probabilities (with `actor`, of
  the average actor). Frequency: posterior mean rates.

- rare:

  Frequency only: logical matrix, `TRUE` where either group has fewer
  than `min_count` moves on the edge.

- exposure:

  Frequency only: a list of `type` (`"sequences"`, `"transitions"`,
  `"actors"` or `"numeric"`) and the exposures `x` and `y` the rates are
  per.

- volume:

  Frequency only: one row per state, with `moves_x` and `moves_y`
  (observed moves out of the state), `rate_x` and `rate_y` (posterior
  mean rates of leaving it), `ratio`, `ratio_lower` and `ratio_upper`
  (posterior median volume ratio `x / y` and its interval),
  `p_difference` and `sig` (flagged by the rules of the edges, without
  `min_count`). With `actor` it adds `kappa_x` and `kappa_y` (the
  posterior mode of the shape of the actors' rates around the group
  rate; `NA` for a state fitted as independent) and `dispersion_x` and
  `dispersion_y` (the Pearson dispersion ratio of the actors' moves out
  of the state against their exposures; near 1 when every actor moves at
  the group rate, above 1 when the actors differ).

- sig:

  Logical matrix of flagged edges.

- summary:

  One row per edge with at least one move in either network. Relative
  networks: `from`, `to`, `weight_x` and `weight_y` (observed transition
  probabilities), `mean_x` and `mean_y` (posterior means, `prob_x`,
  `prob_y`), `count_x` and `count_y` (observed moves), `diff` (the
  posterior mean of the difference, that is `mean_x - mean_y` and not
  `weight_x - weight_y`), `effect_size`, `ci_lower`, `ci_upper`,
  `ci_width`, `p_difference`, `p_value` (the p-equivalent \\2(1 -
  p_d)\\, not a p-value) and `sig`. Frequency networks: `from`, `to`,
  `weight_x` and `weight_y` (observed moves per unit of exposure),
  `mean_x` and `mean_y` (posterior mean rates), `count_x`, `count_y`,
  `ratio`, `ratio_lower` and `ratio_upper` (rate ratio), `rate_diff`,
  `rate_diff_lower` and `rate_diff_upper` (posterior median of rate `x`
  minus rate `y`, with its interval), `volume_ratio` (the source state's
  volume ratio), `choice_ratio`, `choice_lower`, `choice_upper` and
  `choice_p_value` (the choice part of the rate ratio), `diff`,
  `ci_lower` and `ci_upper` (log rate ratio), `effect_size`,
  `p_difference`, `p_value`, `rare` and `sig`.

- nested, actor, n_actors, fallback, independent:

  `nested` is `TRUE` with `actor`, `FALSE` without. With `actor`: the
  actor column, the numbers of actors in `x` and `y`, the states fitted
  as independent instead (fewer than `min_actors` actors), and the
  independent comparison of the same networks, for reference.

- icc:

  With `actor`: one row per state. Relative networks: `state`,
  `actors_x` and `actors_y` (actors leaving the state), `icc_x`,
  `icc_x_lower`, `icc_x_upper` (posterior median ICC of `x` and its
  interval), the same for `y`, and `nested_x`, `nested_y` (`FALSE` where
  the state was fitted as independent, its ICC then `NA`). Frequency
  networks: `state`, `icc_x` and `icc_y`, the posterior median ICC of
  the choice part.

- actor_networks:

  With `actor`, relative: each actor's own transition probabilities
  (posterior means, partially pooled), as a list with `x` and `y`, each
  an actors x states x states array.

- method, iter, alpha, paired, adjust, prior, draws, ci, ...:

  The settings.

For the [`print()`](https://rdrr.io/r/base/print.html) methods: the
input, invisibly. For
[`summary()`](https://rdrr.io/r/base/summary.html): the per-edge data
frame described under the `summary` field (with `what = "volume"` or
`"icc"`, those tables); for a `net_bayes_group`, the tables of every
comparison stacked, with a `comparison` column first. For
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) with
`type = "network"` (the default) or `"split"`: with cograph installed,
it draws the difference network with
[`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html),
each edge labelled with its estimate and credible interval, blue
(`#4A6FE3`) where `x` is higher and red (`#D33F6A`) where `y` is
(`edge_positive_color` and `edge_negative_color` change them), with the
nodes in the states' own colours
([`state_colors()`](https://pak.dynasite.org/Nestimate/reference/state_colors.md)).
For frequency networks, a state whose volume ratio is flagged shows its
volume ratio (`x / y`) under its name. It returns the `cograph_network`
invisibly; without cograph, it returns a `ggplot` chord diagram in which
colour gives the direction of the difference and width its size. For a
`net_bayes_group`,
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws every
comparison in turn, each titled with its name, and returns their results
in a list named by comparison, invisibly; a group of one comparison
returns that comparison's result.

## Details

**Pooled relative (DM).** The posterior for the transitions out of state
\\i\\ is \\\mathrm{Dirichlet}(c_i + \alpha)\\, where \\c_i\\ are the
observed outgoing counts and \\\alpha\\ is `prior`. Each edge
probability is marginally Beta; the interval comes from Monte Carlo
draws. An edge is flagged when its interval excludes zero and its mean
and nearest bound pass `mean_threshold` and `bound_threshold`.

**Pooled frequency (Gamma-Poisson).** The rate of \\i \to j\\ has
posterior \\\mathrm{Gamma}(n\_{ij} + \alpha, E)\\, with \\E\\ the
group's exposure and \\\alpha\\ = `prior` (0.5 gives the Jeffreys prior
for a Poisson rate). Transitions seen in neither network are left out.
An edge is flagged when its interval excludes 1, its ratio is beyond
`ratio_threshold` (or below its inverse), its nearest bound is beyond
`ratio_bound`, and each group has at least `min_count` moves on it.

**Hierarchical relative (with `actor`).** Actor \\a\\'s moves out of
state \\r\\ are multinomial with the actor's own probabilities, which
are Dirichlet around the group probabilities \\\mu_r\\ with
concentration \\\alpha_r\\; the ICC is \\1 / (1 + \alpha_r)\\. Priors:
\\\mu_r\\ Dirichlet(`prior`), and \\\log \alpha_r \sim N(\log((1 - c) /
c), s^2)\\, with \\c\\ = `prior_icc` (default 0.05) and \\s\\ =
`prior_spread` (default 2.5): centred on an ICC of 0.05, and wide enough
to reach an ICC near 0.5 or near 0.0004 within two spreads.

**Hierarchical frequency (with `actor`).** Actor \\a\\'s moves out of
\\r\\ are Poisson with the actor's own rate, which is Gamma around the
group rate \\\Lambda_r\\ with shape \\\kappa_r\\ (a negative binomial
once the actor rates are integrated out). Edges combine this volume with
the hierarchical DM's choice. Priors: \\\log \Lambda_r \sim N(0, 5^2)\\,
\\\log \kappa_r \sim N(\log 10, 2^2)\\.

Both hierarchical models are fitted state by state, with the actors' own
networks integrated out. The posterior is sampled by
sampling-importance-resampling: draws from a multivariate t centred on
the posterior mode with the scale of its normal (Laplace) approximation
(Tierney & Kadane, 1986) are reweighted to the exact posterior; the t is
then moved to the weighted draws' mean and spread, a second set is drawn
and reweighted (population Monte Carlo, Cappé et al., 2004), and the
draws are resampled by weight (Rubin, 1988). The normal approximation
alone is symmetric and misses the skewed posteriors of the ICC and of
rarely chosen destinations. A state whose fit did not converge, or whose
weighted draws are too few (effective sample size below `draws / 10`, or
below 10), is named in a `nestimate_no_converge` warning. A state with
fewer than `min_actors` actors that leave it in a group is fitted as
independent; `$fallback` lists them.

For a `netobject_group`, every pair of groups is compared. For two
`net_edge_betweenness` objects (source method `"relative"` only), full
transition matrices are drawn from each network's Dirichlet posterior
and edge betweenness is recomputed on every draw; `actor` is not
available there.

## References

Johnston, L. & Jendoubi, T. (2026). How Delivery Mode Reshapes Resource
Engagement: A Bayesian Differential Network Analysis. TNA Workshop 2026.

Cappé, O., Guillin, A., Marin, J.-M., & Robert, C. P. (2004). Population
Monte Carlo. *Journal of Computational and Graphical Statistics*, 13(4),
907-929.

Gelman, A., Carlin, J. B., Stern, H. S., Dunson, D. B., Vehtari, A., &
Rubin, D. B. (2013). *Bayesian Data Analysis* (3rd ed.). CRC Press.

Jeffreys, H. (1946). An invariant form for the prior probability in
estimation problems. *Proceedings of the Royal Society of London A*,
186(1007), 453-461.

Rubin, D. B. (1988). Using the SIR algorithm to simulate posterior
distributions. In J. M. Bernardo, M. H. DeGroot, D. V. Lindley, & A. F.
M. Smith (Eds.), *Bayesian Statistics 3* (pp. 395-402). Oxford
University Press.

Tierney, L., & Kadane, J. B. (1986). Accurate approximations for
posterior moments and marginal densities. *Journal of the American
Statistical Association*, 81(393), 82-86.

## See also

[`permutation`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
for the frequentist complement;
[`bayes_cooccurrence`](https://pak.dynasite.org/Nestimate/reference/bayes_cooccurrence.md)
for co-occurrence networks;
[`bayes_certainty`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md)
for single-network posterior edge intervals;
[`build_network`](https://pak.dynasite.org/Nestimate/reference/build_network.md)

## Examples

``` r
s1 <- data.frame(V1 = c("A","B","C"), V2 = c("B","C","A"))
s2 <- data.frame(V1 = c("A","C","B"), V2 = c("C","B","A"))
n1 <- build_network(s1, method = "relative")
n2 <- build_network(s2, method = "relative")
bayes_compare(n1, n2, draws = 200, seed = 1)
#> Bayesian Dirichlet-Multinomial Comparison: Transition Network (relative probabilities)
#>   Prior: Dirichlet(0.50)  |  Draws: 200  |  CI: 95%
#>   Thresholds: |mean diff| > 0.010, nearest CI bound > 0.001
#>   Nodes: 3  |  Edges compared: 6  |  Flagged: 0

# \donttest{
nets <- build_network(group_regulation_long, method = "tna",
                      action = "Action", actor = "Actor", time = "Time",
                      group = "Achiever")
bayes_compare(nets, seed = 1)                    # independent
#> Grouped Bayesian Dirichlet-Multinomial Comparison 
#> Comparisons: High vs Low 
#>   High vs Low: 38 of 78 edges flagged
#> Use summary() for combined edge-level results.
bayes_compare(nets, actor = "Group", seed = 1)   # nested in teams
#> Grouped Bayesian Dirichlet-Multinomial Comparison, nested in Group 
#> Comparisons: High vs Low 
#>   High vs Low: 38 of 78 edges flagged
#> Use summary() for combined edge-level results.
# }
```
