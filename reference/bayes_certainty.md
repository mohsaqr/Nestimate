# Estimate the Bayesian certainty of transition network edges

`bayes_certainty()` estimates the Bayesian certainty of each edge in a
transition-probability network in closed form. It returns each edge's
posterior mean, standard deviation, credible interval, and certainty
decision in the layout of
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md).
The function solves the problem of gauging how tightly observed
transition counts pin down an edge without resampling sequences.

The model treats the outgoing transitions from each state as a
Dirichlet-Multinomial process. With a Dirichlet prior of concentration
`prior`, the posterior for state `i` is `Dirichlet(c_i + prior)`, where
`c_i` holds its transition counts, so each edge probability is
marginally Beta. The input is a network built with
`method = "relative"`, or a group of such networks.

With `inference = "stability"`, an edge is certain when the posterior
mass outside a band around its weight (`consistency_range`) is below
`ci_level`. With `inference = "threshold"`, an edge is certain when the
posterior mass below `edge_threshold` is below `ci_level`. Certainty
describes how precisely the observed counts pin down an edge, not
whether the edge survives resampling sequences
([`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md))
or holds across split halves
([`network_reliability()`](https://pak.dynasite.org/Nestimate/reference/network_reliability.md)).
Certainty and bootstrap stability agree on homogeneous data.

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

  The input network for `bayes_certainty()` or the result object for
  [`print()`](https://rdrr.io/r/base/print.html). For
  `bayes_certainty()`, pass a network built with
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
  using `method = "relative"` (or its aliases `"tna"` or `"transition"`)
  and no scaling, or a group of such networks handled one by one. A bare
  network carrying sequences is recounted from those sequences and used
  only if they reproduce its weights; otherwise, and for a multi-cluster
  multi-level model from
  [`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md),
  the function stops. A `tna` model or `group_tna` (package `tna`) is
  rebuilt as a network from its own sequences first; another method or a
  scaled network is not accepted.

- prior:

  The Dirichlet concentration added to every cell of the count matrix,
  including zero cells and self-loops. It must be a positive number, and
  it defaults to `0.5` (the Jeffreys prior). Larger values pull
  posterior probabilities more strongly toward equal shares across
  states.

- ci_level:

  The tail level in `(0, 1)` for equal-tailed credible intervals and for
  the certainty decision. The default is `0.05`, which gives a 95%
  interval and marks an edge certain when its posterior mass (`p_value`)
  is below `ci_level`. It uses this name to match
  [`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md).

- inference:

  The decision rule for edge certainty. `"stability"` (the default) uses
  the posterior mass outside the band `consistency_range` times the edge
  weight, whereas `"threshold"` uses the posterior mass below
  `edge_threshold`.

- consistency_range:

  For `inference = "stability"`, the two positive multiplicative bounds
  of the band around each edge weight, in either order. The default is
  `c(0.75, 1.25)`, and `"adaptive"` sets the band from the data as in
  [`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md).

- edge_threshold:

  For `inference = "threshold"`, the weight an edge must exceed. The
  default is `NULL`, which uses the 10th percentile of non-zero weights
  (or `0` when there are none), and the argument is ignored for
  `"stability"`.

- actor:

  The name of one column identifying the actor each sequence belongs to,
  such as `"Actor"` or `"Group"`, looked up in metadata and then in
  sequence data. The default is `NULL`, which treats every transition as
  independent; naming the sequence-identifier column nests transitions
  within sequences.

- min_actors:

  When `actor` is supplied, the smallest number of actors leaving a
  state needed to estimate its design effect, at least `2`. States with
  fewer actors keep a design effect of `1`, and the default is `3`.

- ...:

  Additional arguments for
  [`print()`](https://rdrr.io/r/base/print.html), which are ignored.

- object:

  A certainty result object passed to
  [`summary()`](https://rdrr.io/r/base/summary.html).

- table:

  Which table [`summary()`](https://rdrr.io/r/base/summary.html)
  returns: `"edges"` (the default) gives one row per non-zero edge, and
  `"states"` gives one row per state when `actor` was supplied.

## Value

For a single network, the function returns a certainty result object
that also supports
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
methods. Plotting with
[`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
draws it, [`print()`](https://rdrr.io/r/base/print.html) lists up to
five certain edges with the largest absolute posterior means and
intervals plus settings (returning its input invisibly), and
[`summary()`](https://rdrr.io/r/base/summary.html) returns a data frame.

For `table = "edges"`,
[`summary()`](https://rdrr.io/r/base/summary.html) returns one row per
non-zero edge with columns `from`, `to`, `weight`, `mean`, `sd`,
`p_value`, `sig`, `ci_lower`, and `ci_upper`, plus `cr_lower` and
`cr_upper` for `inference = "stability"` and `nested` when `actor` is
supplied. For `table = "states"`, it returns the state table described
above.

The result object contains these fields:

- `original`: The input network.

- `mean`, `sd`, `p_values`, `ci_lower`, `ci_upper`, `cr_lower`,
  `cr_upper`: Matrices of posterior summaries and band bounds.

- `significant`: Matrix holding weights of certain edges and `0`
  elsewhere.

- `summary`: The edge summary data frame.

- `model`: A network containing only the certain edges.

- `method`, `params`, `ci_level`, `inference`, `consistency_range`,
  `edge_threshold`: Method and inference settings from the call.

- `prior`: The Dirichlet concentration used.

- `ci_method`: Always `"analytic"`.

- `iter`: Always `NA` because no resampling iterations are run.

- `actor`, `min_actors`, `design_effect`: Actor nesting inputs and
  results (`NULL` for `design_effect` without `actor`; read with
  `summary(x, table = "states")`).

For a grouped network input, the result is a named list of per-network
objects printed like a grouped bootstrap result. Its
[`summary()`](https://rdrr.io/r/base/summary.html) stacks the
per-network edge or state tables with a `group` column first.

## Details

Nothing is resampled. Posterior means, variances, and quantiles come
from closed-form Beta formulas
([`stats::qbeta()`](https://rdrr.io/r/stats/Beta.html) and
[`stats::pbeta()`](https://rdrr.io/r/stats/Beta.html)), so a call
finishes in milliseconds.

### Accounting for actors

Without `actor`, every transition is treated as an independent
observation. When learners or groups differ in their transition habits
(a mixture of latent classes), pooling them overstates precision, and
the over-confidence grows with the number of transitions each actor
contributes.

When `actor` is supplied, each state's outgoing counts are divided by a
**design effect** before adding `prior` (Brier, 1980; Koehler & Wilson,
1986). For a given state, form the contingency table of actors by
destination states, omitting actors who never leave the state and
destinations never reached from it. Let `n_u` be actor `u`'s departures
from the state, `N` be the sum of `n_u`, `K` be the number of reached
destinations, and `X^2` be the Pearson chi-square statistic of the
table. The **intraclass correlation** `rho` (how strongly transitions
cluster within actors) solves

`X^2 = (K - 1) * sum_u((1 - n_u / N) * (1 + (n_u - 1) * rho))`

and is truncated to `[0, 1]`. The design effect is then

`sum_u(n_u * (1 + (n_u - 1) * rho)) / N`

which reduces to `X^2` divided by its degrees of freedom when actors
have equal `n_u`. When actors behave alike, `rho` is `0` (or near it),
the design effect is `1` (or near it), and the results stay unchanged.

Dividing the counts by the design effect keeps the observed proportions
intact while reducing the counts to the effective number of independent
transitions. Because smaller counts give `prior` more relative pull, a
large design effect with many states pulls the posterior mean toward
`1 / k`, where `k` is the number of states, and can even narrow an
interval. States left by fewer than `min_actors` actors are not nested:
their design effect remains `1` and their edges carry `nested = FALSE`.

Two approximations apply to this adjustment. First, `rho` is plugged in
as a point estimate, so uncertainty in `rho` itself is not propagated
into the credible intervals. Second, the formula treats each actor's
departure count `n_u` as fixed, whereas in a Markov chain an actor's
transition habits also affect how often that actor visits the state,
which can make the estimated design effect too large or too small.

## State table columns

When `table = "states"` is requested with `actor`, the returned table
contains these columns:

- `state`: The state label.

- `transitions`: The observed transition count out of the state.

- `units`: The number of actors leaving the state.

- `icc`: The moment estimate of the intraclass correlation (`0` when
  actors behave alike, `NA` when the state is not nested).

- `design_effect`: The factor that divides the state's counts (`1` when
  the state is not nested).

- `effective_transitions`: The adjusted count, equal to
  `transitions / design_effect`.

- `nested`: Whether the state was adjusted for actors (`FALSE` when
  fewer than `min_actors` actors leave the state).

## References

Brier, S. S. (1980). Analysis of contingency tables under cluster
sampling. *Biometrika*, 67(3), 591-596.

Koehler, K. J. & Wilson, J. R. (1986). Chi-square tests for comparing
vectors of proportions for several cluster samples. *Communications in
Statistics - Theory and Methods*, 15(10), 2977-2990.

Johnston, L. & Jendoubi, T. (2026). How Delivery Mode Reshapes Resource
Engagement: A Bayesian Differential Network Analysis. TNA Workshop 2026.

## See also

`bootstrap_network`, `bayes_compare`, `network_reliability`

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
