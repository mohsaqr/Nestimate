# Compare two transition networks with Bayesian models

`bayes_compare()` compares two transition networks edge by edge. For
every transition, it returns a posterior estimate of the difference
between the groups, a credible interval, and the probability that the
difference lies on its side of no difference.

For relative networks, the model treats transitions from each state as a
multinomial draw with a Dirichlet prior. Groups are compared on the
difference in transition probabilities, `prob_x - prob_y`.

For frequency networks, the model treats each transition count as
Poisson given its rate per unit of exposure, with a Gamma prior. Groups
are compared on the rate ratio. Each rate equals the product of the rate
of leaving the source state (its volume) and the share of those moves
going to the target (its choice). Every rate ratio therefore splits into
a volume ratio and a choice ratio, and the choice part uses the
Dirichlet-Multinomial model.

Without `actor`, every transition counts as an independent draw from one
network per group. With `actor`, the comparison allows sequences nested
in actors such as students, teams, or projects. Each actor has its own
network scattered around the group network, and the groups are compared
on the average actor. The intraclass correlation (ICC) measures how
strongly the actors differ, and it is estimated from the data. When
actors behave alike, nested and independent results agree. When they
differ, nested intervals widen and heavy users no longer dominate the
group network. The nested models are hierarchical, and the independent
ones are pooled.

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

  The first network for comparison, or a fitted comparison object for
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). For
  comparison, pass a relative or frequency network, a grouped network,
  or an edge-betweenness network from
  [`net_edge_betweenness()`](https://pak.dynasite.org/Nestimate/reference/net_edge_betweenness.md).
  A bare cograph network is recounted from its sequences and used only
  when those reproduce its weights. A model or group model from the tna
  package is first rebuilt from its sequences (see
  [`as_netobject()`](https://pak.dynasite.org/Nestimate/reference/as_netobject.md)).
  Both inputs must share the same method and node labels.

- y:

  The second network of the same kind as `x`. The default is `NULL`.
  When `x` is a grouped network and `y` is `NULL`, every pair of groups
  is compared. When both are grouped networks, the groups with the same
  names are compared.

- actor:

  The column name identifying the actor of each sequence, such as
  `"Actor"`, `"student"`, or `"project"`. The function checks metadata
  first and then sequence data. The default is `NULL`, which treats
  transitions as independent. The same actor may appear in both
  networks.

- exposure:

  For frequency networks only, the denominator of the transition rates.
  `"sequences"` (the default) gives moves per sequence. `"transitions"`
  gives moves per observed move. `"actors"` gives moves per actor and
  requires `actor`. A numeric vector `c(x, y)` gives two positive
  exposures and cannot be combined with `actor`. With `actor`, the
  per-actor exposure is the actor's sequence count, move count, or `1`.
  The rate ratios depend on this choice, because it decides the question
  being asked.

- prior:

  The positive concentration added to each count in the prior. It acts
  as a Dirichlet concentration for relative networks and a Gamma shape
  for frequency networks. The default is `0.5`, the Jeffreys prior.

- draws:

  The number of posterior draws used for credible intervals and
  summaries. It must be at least `2`, and the default is `10000L`.

- ci:

  The probability mass of the equal-tailed credible interval. It must
  lie strictly between `0` and `1`, and the default is `0.95`.

- mean_threshold:

  For relative networks, the minimum absolute posterior mean difference
  required to flag an edge. The default is `0.01`.

- bound_threshold:

  For relative networks, the minimum absolute value required of the
  credible-interval bound closest to zero. The default is `0.001`.

- ratio_threshold:

  For frequency networks, the rate-ratio cutoff for flagging an edge. An
  edge must lie above this value or below its inverse, and the default
  is `1.1`.

- ratio_bound:

  For frequency networks, the value that the interval bound closest to
  `1` must be beyond, that is, above it or below its inverse. The
  default is `1.02`.

- min_count:

  For frequency networks, the fewest observed moves required in each
  group for an edge to be flagged. Edges below this count in either
  group are marked rare and left unflagged, because the prior then sets
  most of the ratio. The default is `5L`.

- min_actors:

  With `actor`, the fewest actors leaving a state in each group for
  nested estimation, at least `2`. States below this count fall back to
  independent estimation, and the default is `3L`.

- seed:

  An optional integer seed that makes the posterior draws reproducible.
  The session random stream is restored afterward, and the default is
  `NULL`.

- prior_icc:

  With `actor`, the prior centre for the intraclass correlation on
  `(0, 1)`. The default is `0.05`.

- prior_spread:

  With `actor`, the positive standard deviation of the log concentration
  around `prior_icc`. The default is `2.5`. In a simulation study with
  ICCs from `0.002` to `0.67` and `10` to `40` actors per group, the
  default `0.95` intervals covered true ICCs at rates from `0.91` to
  `0.99` and transition-probability differences at `0.93` to `0.97`. A
  spread of `1.5` (the value before Nestimate 1.3.12) covered ICCs at
  `0.37` to `0.99`, missing where actors differ much more or much less
  than the centre. A smaller spread suits data where the size of the
  actor differences is known.
  [`bayes_sensitivity()`](https://pak.dynasite.org/Nestimate/reference/bayes_sensitivity.md)
  shows whether the flagged edges depend on it, for example
  `bayes_sensitivity(fit, prior_spread = c(1.5, 2.5, 4))`.

- ...:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), extra
  arguments forwarded to
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
  when installed; otherwise ignored.

- object:

  A comparison result passed to
  [`summary()`](https://rdrr.io/r/base/summary.html).

- what:

  For [`summary()`](https://rdrr.io/r/base/summary.html), which table to
  return: `"edges"` (the default), `"volume"` for frequency networks, or
  `"icc"` when `actor` is used.

- type:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  `"network"` (the default) draws the difference network. `"split"`
  draws frequency results as three panels: volume on nodes, choice on
  edges, and their product, the rate ratio. It needs the cograph
  package.

- significant_only:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), whether
  to draw only flagged edges. The default is `TRUE`.

- title:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), an
  optional plot title. When `NULL`, the plot uses the comparison name or
  a default label.

- state_colors:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), a named
  vector of state colours applied to this figure only. When `NULL`, the
  figure uses the colours of `x`.

## Value

The function returns a comparison object for a pair of networks or a
list of comparisons for grouped inputs. For
[`print()`](https://rdrr.io/r/base/print.html), the input is returned
invisibly. For [`summary()`](https://rdrr.io/r/base/summary.html), the
function returns the edge table, or the volume or ICC table when
requested; grouped inputs stack those tables with a `comparison` column
first. For [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
with `cograph` installed, each edge is labelled with its estimate and
interval, blue (`#4A6FE3`) where `x` is higher and red (`#D33F6A`) where
`y` is higher. `edge_positive_color` and `edge_negative_color` change
these colours. For frequency networks, a state whose volume ratio is
flagged shows that ratio under its name. The drawn network is returned
invisibly, or the input for `type = "split"`. Without `cograph`,
`type = "network"` returns a `ggplot` chord diagram in which colour
gives the direction of the difference and width its size. Grouped plots
draw each comparison in turn and return their results invisibly, or one
result for a single comparison.

A pairwise result carries the fields of a
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
result, so it is accepted wherever such a result is. Its key fields
include:

- `x`, `y`: The two input networks.

- `diff`: Posterior mean difference in transition probability for
  relative networks, or posterior median log rate ratio for frequency
  networks.

- `difference_matrix`, `diff_sig`: Matrices of `diff` for all edges and
  for flagged edges only.

- `ci_lower`, `ci_upper`: Credible-interval bounds on the scale of
  `diff`.

- `ratio`, `ratio_lower`, `ratio_upper`: For frequency networks, the
  posterior median rate ratio and its credible interval.

- `p_difference`: Posterior probability that the difference lies on its
  more likely side of no difference, in `[0.5, 1]`.

- `p_values`, `p_bayes`: Two-sided Bayesian equivalent
  `2 * (1 - p_difference)`, not a frequentist p-value.

- `effect_size`: Posterior mean of the difference (of the log rate ratio
  for frequency networks) divided by its posterior SD, or `0` when the
  SD is `0`.

- `prob_x`, `prob_y`: Posterior mean transition probabilities (average
  actor with `actor`) for relative networks, or posterior mean rates for
  frequency networks.

- `rare`: For frequency networks, a logical matrix marking edges below
  `min_count` in either group.

- `exposure`: For frequency networks, a list containing `type` and the
  exposures `x` and `y`.

- `volume`: For frequency networks, one row per state, with the columns
  below.

  - `state`, `moves_x`, `moves_y`: The state and its observed moves out.

  - `rate_x`, `rate_y`: The posterior mean rates of leaving it.

  - `ratio`, `ratio_lower`, `ratio_upper`: The posterior median volume
    ratio `x / y` and its interval.

  - `p_difference`, `sig`: The probability of direction, and whether the
    state is flagged by the rules of the edges, without `min_count`.

  - `kappa_x`, `kappa_y`: With `actor`, the posterior mode of the shape
    of the actors' rates around the group rate, `NA` for a state fitted
    as independent.

  - `dispersion_x`, `dispersion_y`: With `actor`, the Pearson dispersion
    ratio of the actors' moves against their exposures. It is near `1`
    when every actor moves at the group rate and above `1` when the
    actors differ.

- `sig`: Logical matrix of flagged edges.

- `summary`: One row per edge with at least one move in either network,
  with the columns below.

  - `from`, `to`: The edge.

  - `weight_x`, `weight_y`: The observed transition probabilities, or
    the observed moves per unit of exposure for frequency networks.

  - `mean_x`, `mean_y`: The posterior means, as in `prob_x` and
    `prob_y`.

  - `count_x`, `count_y`: The observed moves.

  - `diff`, `ci_lower`, `ci_upper`: The difference and its interval. For
    relative networks `diff` is `mean_x - mean_y`, not
    `weight_x - weight_y`. For frequency networks it is the log rate
    ratio.

  - `effect_size`, `p_difference`, `p_value`, `sig`: As in the fields
    above, with `p_value` equal to `2 * (1 - p_difference)`.

  - `ci_width`: For relative networks only, the width of the interval.

  - `ratio`, `ratio_lower`, `ratio_upper`: For frequency networks, the
    rate ratio.

  - `rate_diff`, `rate_diff_lower`, `rate_diff_upper`: For frequency
    networks, the posterior median of rate `x` minus rate `y`, with its
    interval.

  - `volume_ratio`: For frequency networks, the volume ratio of the
    source state.

  - `choice_ratio`, `choice_lower`, `choice_upper`, `choice_p_value`:
    For frequency networks, the choice part of the rate ratio.

  - `rare`: For frequency networks, as in the field above.

- `nested`, `actor`, `n_actors`, `fallback`, `independent`: Nesting
  flag, actor column, actor counts, fallback states, and reference
  independent comparison.

- `icc`: With `actor`, one row per state. For relative networks, the
  columns are `state`, `actors_x` and `actors_y` (the actors leaving the
  state), `icc_x`, `icc_x_lower` and `icc_x_upper` (the posterior median
  ICC and its interval), the same for `y`, and `nested_x` and `nested_y`
  (`FALSE` where the state was fitted as independent, its ICC then
  `NA`). For frequency networks, they are `state`, `icc_x` and `icc_y`,
  the posterior median ICC of the choice part.

- `actor_networks`: For hierarchical relative networks, each actor's own
  transition probabilities (posterior means, partially pooled), as a
  list with `x` and `y`, each an array of actors by states by states.

- `method`, `iter`, `alpha`, `paired`, `adjust`, `prior`, `draws`, `ci`:
  Recorded model settings and compatibility fields.

## Details

### Pooled models

For a pooled relative network, the probabilities of the transitions out
of state `i` have a Dirichlet posterior with parameters `count + prior`.
Each edge probability has a Beta marginal distribution, and credible
intervals come from Monte Carlo draws. An edge is flagged when its
interval excludes `0`, its absolute mean exceeds `mean_threshold`, and
its nearest bound exceeds `bound_threshold`.

For a pooled frequency network, the rate of `i -> j` has a Gamma
posterior with shape `count + prior` and rate equal to the group
exposure. Transitions absent from both networks are omitted. An edge is
flagged when its interval excludes `1`, its ratio clears
`ratio_threshold` or its inverse, its nearest bound clears
`ratio_bound`, and both groups have at least `min_count` moves.

### Hierarchical models with actors

For a hierarchical relative network, each actor's moves from state `r`
are multinomial with the actor's own probabilities. Those probabilities
are Dirichlet around group mean `mu_r` with concentration `alpha_r`,
giving intraclass correlation `1 / (1 + alpha_r)`. Priors are
Dirichlet(`prior`) for `mu_r` and normal on `log(alpha_r)` centred at
`log((1 - c) / c)` with standard deviation `s`, where `c` is `prior_icc`
and `s` is `prior_spread`. With the defaults, the prior is centred on an
ICC of `0.05`, and two spreads reach from about `0.0004` to about
`0.89`.

For a hierarchical frequency network, each actor's moves from `r` are
Poisson around an actor rate drawn from a Gamma distribution with shape
`kappa_r` around the group rate `Lambda_r`. This is a negative binomial
once the actor rates are integrated out. Edge rates combine this volume
model with the hierarchical choice model. Priors are `log(Lambda_r)`
normal with mean `0` and SD `5`, and `log(kappa_r)` normal with mean
`log(10)` and SD `2`.

### Grouped and edge-betweenness inputs

A grouped network input compares every pair of groups. Two grouped
inputs compare groups with matching names. For two edge-betweenness
objects from relative networks, full transition matrices are drawn from
each Dirichlet posterior and edge betweenness is recomputed on each
draw; `actor` is not supported.

### Sampling and convergence

Both hierarchical models fit states one by one with actor networks
integrated out. Draws start from a multivariate `t` distribution centred
on the posterior mode, with the scale of its normal (Laplace)
approximation (Tierney & Kadane, 1986). They are reweighted to the exact
posterior, refined with a second population Monte Carlo pass (Cappé et
al., 2004), and resampled by weight (Rubin, 1988). The normal
approximation alone is symmetric and misses the skewed posteriors of the
ICC and of rarely chosen destinations. States with fewer than
`min_actors` departing actors in a group fall back to independent
estimation and appear in `fallback`. A warning names the states and the
network whose fit did not converge, or whose effective sample size is
below `draws / 10` or below `10`.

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

`permutation` for the frequentist complement; `bayes_cooccurrence` for
co-occurrence networks; `bayes_certainty` for single-network posterior
edge intervals; `build_network`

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
