# Estimate the Bayesian certainty of transition network edges

`bayes_certainty()` gives each edge of a transition-probability network
a posterior mean, standard deviation, credible interval and a decision
on whether the edge is certain, all in closed form, and returns them in
the layout of
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md).
It models the outgoing transitions of each state as a
Dirichlet-Multinomial process: with a Dirichlet prior of concentration
`prior`, the posterior for state \\i\\ is \\\mathrm{Dirichlet}(c_i +
\mathrm{prior})\\, where \\c_i\\ are its transition counts, so each edge
probability is marginally Beta. It reads a `netobject` built with
`method = "relative"`, or a `netobject_group` of them.

With `inference = "stability"`, an edge is certain when the posterior
mass outside a band around its weight (`consistency_range`) is below
`ci_level`; with `"threshold"`, when the mass below `edge_threshold` is.
Certainty says how precisely the observed counts pin an edge down, not
whether the edge survives resampling the sequences
([`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md))
or holds across split halves
([`network_reliability()`](https://pak.dynasite.org/Nestimate/reference/network_reliability.md)).
Certainty and bootstrap stability agree on homogeneous data. Without
`actor`, certainty treats every transition as independent, so it is
over-confident when the actors differ (a mixture of latent classes), the
more so the more transitions each contributes. With `actor`, each
state's counts are divided by their design effect, estimated by moments
from the Pearson chi-square of the actors x destinations table of
departures (Brier, 1980; Koehler & Wilson, 1986): the intraclass
correlation \\\rho\\ solves \\X^2 = (K - 1) \sum_u (1 - n_u / N)(1 +
(n_u - 1)\rho)\\, truncated to \\\[0, 1\]\\, and the design effect is
\\\sum_u n_u (1 + (n_u - 1)\rho) / N\\, where \\n_u\\ are the actors'
departures from the state, \\N\\ their sum and \\K\\ the number of
destinations reached from the state; actors that never leave the state
and destinations never reached from it are left out of the table
(\\X^2\\ over its degrees of freedom when the actors are of equal size).
When the actors are alike the estimate is 1 or close to it, and nothing
changes. The scaled counts keep the observed proportions but carry less
evidence, so the intervals reflect the effective number of transitions.
Against the smaller counts the prior weighs more: with a large design
effect and many states the posterior mean moves toward \\1/k\\ and an
interval can even narrow. Two approximations: \\\rho\\ is a point
estimate, so its own uncertainty is not carried into the intervals; and
the formula takes each actor's number of departures as fixed, while in a
Markov chain an actor's habits also change how often it returns to a
state, which can make the design effect too large or too small. A state
left by fewer than `min_actors` actors is not nested: its intervals
treat every transition as independent, as without `actor`, and its edges
are marked `nested = FALSE` in
[`summary()`](https://rdrr.io/r/base/summary.html).

`certainty()` is the same function under its earlier name.

## Usage

``` r
bayes_certainty(
  x,
  prior = 0.5,
  ci_level = 0.05,
  inference = c("stability", "threshold"),
  consistency_range = c(0.75, 1.25),
  edge_threshold = NULL,
  actor = NULL,
  min_actors = 3L
)

certainty(
  x,
  prior = 0.5,
  ci_level = 0.05,
  inference = c("stability", "threshold"),
  consistency_range = c(0.75, 1.25),
  edge_threshold = NULL,
  actor = NULL,
  min_actors = 3L
)

# S3 method for class 'net_certainty'
print(x, ...)

# S3 method for class 'net_certainty'
summary(object, table = c("edges", "states"), ...)

# S3 method for class 'net_certainty_group'
summary(object, table = c("edges", "states"), ...)
```

## Arguments

- x:

  The network: a `netobject` built with
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
  using `method = "relative"` (or its aliases `"tna"`, `"transition"`),
  without `scaling`, or a `netobject_group` of such networks, each
  handled on its own. A bare `cograph_network` is recounted from the
  sequences it carries, and used only when they reproduce its weights;
  otherwise, and for an `mcml`, an error of class `nestimate_bad_input`
  is raised. A `tna` model or a `group_tna` (package tna) is first
  rebuilt as a network from its own sequences (see
  [`as_netobject()`](https://pak.dynasite.org/Nestimate/reference/as_netobject.md)).
  Another method or a scaled network raises an error. For the
  [`print()`](https://rdrr.io/r/base/print.html) method: a
  `net_certainty` object.

- prior:

  The Dirichlet concentration added to every cell of the count matrix,
  zero cells and self-loops included; a positive number. Default `0.5`,
  the Jeffreys prior.

- ci_level:

  The tail level, in (0, 1), of the equal-tailed credible intervals and
  of the decision: an edge is certain when its posterior mass (the
  `p_value` column) is below it. Default `0.05`, a 95% interval. Named
  to match
  [`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md).

- inference:

  The decision rule. `"stability"` (default) takes the posterior mass
  outside the band `consistency_range` times the edge's weight;
  `"threshold"` takes the posterior mass below `edge_threshold`.

- consistency_range:

  For `inference = "stability"`: the two multiplicative bounds of the
  band around each weight, positive numbers in either order. Default
  `c(0.75, 1.25)`. `"adaptive"` sets the band from the data, as in
  [`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md).

- edge_threshold:

  For `inference = "threshold"`: the weight an edge must exceed. Default
  `NULL`: the 10th percentile of the non-zero weights. Ignored for
  `"stability"`.

- actor:

  The column identifying the actor each sequence belongs to (for example
  `"Actor"` or `"Group"`), looked up in the network's metadata and then
  in its sequence data. One column only; nested levels (several columns)
  are not accepted. Default `NULL`: every transition treated as
  independent. Naming the column that identifies the sequences nests the
  transitions in sequences.

- min_actors:

  With `actor`: the fewest actors leaving a state for its design effect
  to be estimated; a state with fewer keeps design effect 1. Default
  `3`.

- ...:

  For the [`print()`](https://rdrr.io/r/base/print.html) method:
  ignored.

- object:

  For the [`summary()`](https://rdrr.io/r/base/summary.html) method: a
  `net_certainty` object.

- table:

  For the [`summary()`](https://rdrr.io/r/base/summary.html) method:
  `"edges"` (default), one row per non-zero edge as described under
  Value; `"states"`, with `actor`, one row per state: `state`,
  `transitions`, `units` (actors leaving the state), `icc` (the moment
  estimate of the intraclass correlation; 0 when the actors are alike,
  `NA` for a state that is not nested), `design_effect` (1 for a state
  that is not nested), `effective_transitions`
  (`transitions / design_effect`) and `nested` (`FALSE` where fewer than
  `min_actors` actors leave the state, which is then treated as
  independent).

## Value

For a `netobject`: a `net_certainty` object (class
`c("net_certainty", "net_bootstrap")`), so the `net_bootstrap` methods
work on it. [`print()`](https://rdrr.io/r/base/print.html) lists up to
five certain edges with the largest absolute posterior means (with their
intervals), then the prior, the count of certain edges and the settings;
[`summary()`](https://rdrr.io/r/base/summary.html) returns one row per
non-zero edge with columns `from`, `to`, `weight`, `mean`, `sd`,
`p_value`, `sig`, `ci_lower` and `ci_upper`, plus `cr_lower` and
`cr_upper` (the band) for `inference = "stability"`, and with `actor` a
column `nested` (`FALSE` for the edges of a state left by fewer than
`min_actors` actors);
[`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
draws it. The object has the fields of a
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
result: `original` (the input network), `mean`, `sd`, `p_values`,
`significant` (the weights of the certain edges, zero elsewhere),
`ci_lower`, `ci_upper`, `cr_lower`, `cr_upper` (matrices), `summary`,
`model` (the network of certain edges only), `method`, `params`,
`ci_level`, `inference`, `consistency_range` and `edge_threshold`, plus
`prior`, `ci_method = "analytic"`, `iter = NA` (no iterations), `actor`,
`min_actors` and `design_effect` (`NULL` without `actor`; read it with
`summary(x, table = "states")`).

For a `netobject_group`: a named list of those objects, one per network,
a `net_certainty_group`, printed as a `net_bootstrap_group`;
[`summary()`](https://rdrr.io/r/base/summary.html) stacks the
per-network tables, edges or (with `table = "states"`) states, with a
`group` column first.

The [`print()`](https://rdrr.io/r/base/print.html) method returns its
input invisibly.

The [`summary()`](https://rdrr.io/r/base/summary.html) method returns a
data frame: the edge table described above, or with `table = "states"`
the state table. For a grouped result the per-network tables are stacked
with a `group` column first.

## Details

Nothing is resampled: the posterior quantities are Beta means, variances
and quantiles ([`stats::qbeta()`](https://rdrr.io/r/stats/Beta.html),
[`stats::pbeta()`](https://rdrr.io/r/stats/Beta.html)), so a call takes
milliseconds.

## References

Brier, S. S. (1980). Analysis of contingency tables under cluster
sampling. *Biometrika*, 67(3), 591–596.

Koehler, K. J. & Wilson, J. R. (1986). Chi-square tests for comparing
vectors of proportions for several cluster samples. *Communications in
Statistics - Theory and Methods*, 15(10), 2977–2990.

Johnston, L. & Jendoubi, T. (2026). How Delivery Mode Reshapes Resource
Engagement: A Bayesian Differential Network Analysis. TNA Workshop 2026.

## See also

[`bootstrap_network`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md),
[`bayes_compare`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md),
[`network_reliability`](https://pak.dynasite.org/Nestimate/reference/network_reliability.md)

## Examples

``` r
seqs <- data.frame(V1 = c("A","B","A","C","B"), V2 = c("B","C","B","A","C"),
                   V3 = c("C","A","C","B","A"))
net <- build_network(seqs, method = "relative")
cert <- bayes_certainty(net)
cert
#> Certainty (Dirichlet)  [Transition Network (relative) | directed]
#>   Prior      : Dirichlet(0.50)  |  Nodes : 3
#>   Edges      : 0 certain / 3 total
#>   CI         : 95%  |  Inference: stability  |  CR [0.75, 1.25]
summary(cert)
#>   from to weight      mean        sd   p_value   sig  ci_lower  ci_upper
#> 1    A  B      1 0.7777778 0.1772720 0.3653545 FALSE 0.3485528 0.9927924
#> 2    B  C      1 0.8181818 0.1512819 0.2740159 FALSE 0.4405413 0.9943896
#> 3    C  A      1 0.7777778 0.1772720 0.3653545 FALSE 0.3485528 0.9927924
#>   cr_lower cr_upper
#> 1     0.75     1.25
#> 2     0.75     1.25
#> 3     0.75     1.25

# students nested in teams: intervals widen with how much teams differ
teams <- build_network(group_regulation_long, method = "relative",
                       action = "Action", actor = "Actor", time = "Time")
nested <- bayes_certainty(teams, actor = "Group")
nested
#>   Edge                    Mean     95% CI          p
#>   ------------------------------------------------
#>   cohesion → consensus    0.497  [0.473, 0.521]  ***
#>   adapt → consensus       0.474  [0.430, 0.518]  ***
#>   synthesis → consensus   0.464  [0.425, 0.502]  ***
#>   consensus → plan        0.396  [0.383, 0.408]  ***
#>   monitor → discuss       0.375  [0.350, 0.400]  ***
#>   ... and 46 more certain edges
#> 
#> Certainty (Dirichlet)  [Transition Network (relative) | directed]
#>   Prior      : Dirichlet(0.50)  |  Nodes : 9
#>   Nested in  : Group  |  Design effect 1.00 to 1.23  |  9 of 9 states nested
#>   Edges      : 51 certain / 78 total
#>   CI         : 95%  |  Inference: stability  |  CR [0.75, 1.25]
summary(nested, table = "states")
#>        state transitions units         icc design_effect effective_transitions
#> 1      adapt         509   173 0.011931357      1.036052              491.2881
#> 2   cohesion        1695   200 0.000000000      1.000000             1695.0000
#> 3  consensus        6329   200 0.001213356      1.039271             6089.8478
#> 4 coregulate        1970   199 0.000000000      1.000000             1970.0000
#> 5    discuss        3951   200 0.011487425      1.234639             3200.1261
#> 6    emotion        2837   200 0.001213240      1.017948             2786.9781
#> 7    monitor        1433   200 0.000000000      1.000000             1433.0000
#> 8       plan        6157   200 0.004064765      1.129727             5449.9915
#> 9  synthesis         652   196 0.007662764      1.026373              635.2466
#>   nested
#> 1   TRUE
#> 2   TRUE
#> 3   TRUE
#> 4   TRUE
#> 5   TRUE
#> 6   TRUE
#> 7   TRUE
#> 8   TRUE
#> 9   TRUE
```
