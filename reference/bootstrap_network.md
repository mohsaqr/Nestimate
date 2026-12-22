# Bootstrap a network estimate

`bootstrap_network()` resamples the cases a network was estimated from,
re-estimates the network on every resample with the same method and
settings, and reports for each edge its bootstrap mean, standard
deviation, confidence interval and a p-value, together with the network
pruned to the edges that pass. It reads any network from
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
built-in method or registered estimator, as well as a `netobject_group`
or `mcml` (every network is bootstrapped) and a `wtna_mixed` (both of
its components). The cases are the sequences of a transition network
(for one-hot data, its actors or sessions) and the rows of the data
otherwise; with `actor`, whole actors are resampled (see *Nested data
and `actor`*).

The p-value comes from one of two tests. With `inference = "stability"`
it counts the replicates that fall outside a consistency range around
the original weight (by default 75% to 125% of it), so a significant
edge is one whose weight the resamples reproduce within that range. With
`inference = "threshold"` it counts the replicates whose absolute weight
falls below `edge_threshold`, so a significant edge stays above that
threshold. In both, the p-value is that count plus one, divided by the
number of replicates plus one, so it is never 0. Edges with a p-value
below `ci_level` are kept in the pruned network.

The p-value counts replicates, so it cannot fall below `1 / (iter + 1)`:
with too few iterations no edge can pass a small `ci_level`. The
stability test asks whether a weight is reproduced within a range, not
whether it differs from zero, and because the range is a proportion of
the weight, a weak edge has to be reproduced within a narrow band; read
the interval beside the test. The bootstrap describes how the estimate
varies over resamples of one sample; to compare groups, use
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md).

## Usage

``` r
bootstrap_network(
  x,
  iter = 1000L,
  ci_level = 0.05,
  inference = "stability",
  consistency_range = c(0.75, 1.25),
  edge_threshold = NULL,
  seed = NULL,
  boundary = c("inclusive", "strict"),
  ci_method = c("percentile", "basic"),
  actor = NULL,
  equal_actors = c("none", "mean")
)

# S3 method for class 'net_bootstrap'
print(x, ...)

# S3 method for class 'net_bootstrap'
summary(object, ...)

# S3 method for class 'net_bootstrap_group'
print(x, ...)

# S3 method for class 'net_bootstrap_group'
summary(object, ...)

# S3 method for class 'wtna_boot_mixed'
print(x, ...)

# S3 method for class 'wtna_boot_mixed'
summary(object, ...)

# S3 method for class 'net_bootstrap'
plot(x, ...)

# S3 method for class 'net_bootstrap_group'
plot(x, ...)
```

## Arguments

- x:

  The network: a `netobject` that carries its data (any network from
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)),
  or a `cograph_network`, which is converted first. A `netobject_group`
  or `mcml` bootstraps every network it holds (for an `mcml`, the macro
  network and each cluster's), and a `wtna_mixed` bootstraps both of its
  components (see *Value*). A `tna` model or a `group_tna` (package tna)
  is first rebuilt as a network from its own sequences (see
  [`as_netobject()`](https://pak.dynasite.org/Nestimate/reference/as_netobject.md)).
  `actor` is read from the metadata the model keeps
  (`attr(model$data, "meta")`, kept when the model is built from
  [`tna::prepare_data()`](https://sonsoles.me/tna/reference/prepare_data.html));
  a model without it raises `nestimate_actor_missing`. A network without
  its data raises an error, and one that rests on a single sequence, or
  one-hot data with no actor or session, has nothing to resample and
  raises an error of class `nestimate_single_sequence`. A sequence
  network with no observed transition raises an error of class
  `nestimate_no_transition`, and a network built with `level` one of
  class `nestimate_multilevel_resampling`. For the
  [`print()`](https://rdrr.io/r/base/print.html) methods: the result of
  `bootstrap_network()`.

- iter:

  The number of bootstrap replicates, at least 2. Default `1000`.

- ci_level:

  The significance level, between 0 and 1: the confidence intervals
  cover `1 - ci_level`, and an edge is significant when its p-value is
  below `ci_level`. Default `0.05`.

- inference:

  The test behind the p-values. `"stability"` (default) counts the
  replicates outside the consistency range around the original weight;
  `"threshold"` counts the replicates whose absolute weight is below
  `edge_threshold`.

- consistency_range:

  For `inference = "stability"`: the two multipliers of the original
  weight that bound the consistency range. Default `c(0.75, 1.25)`. For
  a negative weight the bounds are swapped, so the range still runs from
  the lower to the upper value. Not used by `"threshold"`. `"adaptive"`
  (relative and frequency networks) sets the range from the number of
  transitions `N`: the lower multiplier is
  `0.51 + 0.44 * N / (N + 4400)` and the upper one mirrors it around 1.
  The range narrows as the data grow, quickly at first, from 0.51-1.49
  for very few transitions towards 0.95-1.05 (0.59-1.41 at 1,000,
  0.74-1.26 at 5,000, 0.87-1.13 at 20,000). When a numeric range is
  wider than the adaptive one, a message of class
  `nestimate_adaptive_recommended` recommends `"adaptive"`.

- edge_threshold:

  For `inference = "threshold"`: the absolute weight a replicate must
  reach. Default `NULL`, the 10th percentile of the non-zero absolute
  original weights. Not used by `"stability"`.

- seed:

  A number that makes the resamples reproducible. The session's own
  random stream is left as it was. For a `netobject_group` or `mcml`,
  each network is bootstrapped from the same seed; for a `wtna_mixed`,
  the seed is set once, before both components. Default `NULL`.

- boundary:

  For `inference = "stability"`: how a replicate that lands exactly on a
  bound of the consistency range counts. `"inclusive"` (default, as in
  tna) counts it as outside (\\\le\\ / \\\ge\\); `"strict"` counts only
  replicates strictly outside (\\\<\\ / \\\>\\).

- ci_method:

  The confidence interval for the edge weights. `"percentile"` (default)
  uses the empirical bootstrap quantiles (Efron). `"basic"` reflects
  those quantiles around the observed weight, \\(2\hat{\theta} -
  q\_{1-\alpha/2}, 2\hat{\theta} - q\_{\alpha/2})\\ (Davison & Hinkley
  1997, eq. 5.6), which corrects first-order bootstrap bias but can give
  bounds outside the natural weight range near its limits (for example
  below 0 for a transition probability close to 0).

- actor:

  The column identifying the actor each sequence belongs to (for example
  `"student_id"` for sessions nested in students, `"Group"` for students
  nested in teams), looked up in the network's metadata or its wide
  sequence data. With it, whole actors are resampled; see *Nested data
  and `actor`*. Several column names, outermost first (such as
  `c("Group", "Student")`), are nested levels, of which the outermost is
  resampled; the reported number of actors, ICC and design effect are
  those of the outermost level, and levels that are not nested outermost
  first raise an error of class `nestimate_bad_actor`. Default `NULL`:
  sequences are resampled one by one. It is available for sequence-based
  transition networks (`"relative"`, `"frequency"`, `"co_occurrence"`);
  a method outside the fast path (see *Details*) raises an error of
  class `nestimate_actor_unsupported`. A value that is not one or more
  distinct column names, or whose outermost column names fewer than two
  actors, raises an error of class `nestimate_bad_actor`; a column that
  is absent or has missing values, one of class
  `nestimate_actor_missing`; and ids that do not give one actor per
  sequence, one of class `nestimate_actor_misaligned`.

- equal_actors:

  Whether every group of a grouped network is resampled at the same
  number of actors. `"none"` (default) resamples each group's own
  actors. `"mean"` draws, in every replicate, as many actors as the
  smallest group has (with replacement, whole actors), so every group's
  intervals describe a network of that many actors. The actors are
  `actor`, or the column the network was built with when `actor` is
  `NULL`; under `actor_weight` they must be the weighting actors. The
  design-effect reference is not drawn. Only for grouped networks
  counted from sequences (class `nestimate_bad_input` for one network,
  `nestimate_unsupported_setting` for other methods).

- ...:

  For the [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) methods: ignored.
  For the [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  methods: passed to
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
  (a `net_bootstrap`) or
  [`cograph::plot_net_bootstrap_group()`](https://sonsoles.me/cograph/reference/plot-results.html).

- object:

  For the [`summary()`](https://rdrr.io/r/base/summary.html) methods:
  the result of `bootstrap_network()`.

## Value

A `net_bootstrap` object. [`print()`](https://rdrr.io/r/base/print.html)
lists the five strongest significant edges (by absolute bootstrap mean,
with their interval) and reports the iterations, the number of
significant edges, the interval level and the test, and with `actor` the
ICC and design effect;
[`summary()`](https://rdrr.io/r/base/summary.html) returns one row per
edge of the original network;
[`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
draws the bootstrapped network;
[`net_prune()`](https://pak.dynasite.org/Nestimate/reference/net_prune.md)
with `method = "bootstrap"` removes the non-significant edges from the
original network. The fields:

- original:

  The original `netobject`.

- mean, sd:

  The bootstrap mean and standard deviation of each weight, as matrices.

- p_values:

  The matrix of p-values.

- significant:

  The original weights where the p-value is below `ci_level`, and 0
  elsewhere, self-loops included.

- ci_lower, ci_upper:

  The matrices of interval bounds.

- cr_lower, cr_upper:

  The matrices of consistency-range bounds (used by `"stability"` only).

- summary:

  A data frame with one row per non-zero original edge (one row per
  unordered pair in an undirected network) and the columns `from`, `to`,
  `weight`, `mean`, `sd`, `p_value`, `sig`, `ci_lower` and `ci_upper`,
  plus `cr_lower` and `cr_upper` with `inference = "stability"`.

- model:

  The pruned `netobject`, whose weights are `significant`: its
  non-significant edges, self-loops included, are zero. (The network
  [`net_prune()`](https://pak.dynasite.org/Nestimate/reference/net_prune.md)
  returns keeps every self-loop.)

- method, params, iter, ci_level, inference, ci_method:

  The bootstrap settings.

- consistency_range, edge_threshold:

  The test settings.

- actor, n_actors:

  The `actor` column (or columns, outermost first) and the number of
  actors resampled (at the outermost level); `NULL` without `actor`.

- equal_actors:

  Only with `equal_actors = "mean"`: a list holding `n_actors`, the
  number of actors drawn in every replicate of every group.

- latency_cap:

  Only for a latency network: `"resolved"` when the cap was resolved
  again in every resample, `"held"` when it kept its value.

- meta:

  The drawing defaults for
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html):
  the source network's state colours and, for a latency network, its
  edge-width rule.

- clustering:

  Only with `actor`, and not with `equal_actors` (which draws no
  sequence-level reference): a one-row data frame of `n_sequences`,
  `n_actors`, `icc`, `icc_ci_lower`, `icc_ci_upper` and `deff_edges`.

- clustering_edges:

  Only with `actor`, as `clustering`: one row per edge of `summary`,
  with `from`, `to`, `icc`, `sd_actor`, `sd_sequence` and `deff`.

A `netobject_group` or `mcml` gives a `net_bootstrap_group`, a named
list of `net_bootstrap` results: its
[`print()`](https://rdrr.io/r/base/print.html) reports each network's
significant and total edges and the significant edges all networks share
(when the networks have edges in common); its
[`summary()`](https://rdrr.io/r/base/summary.html) is described with the
methods below. A `wtna_mixed` gives a `wtna_boot_mixed` holding the
`transition` and `cooccurrence` results.

The [`print()`](https://rdrr.io/r/base/print.html) methods return their
input invisibly. The [`summary()`](https://rdrr.io/r/base/summary.html)
method of a `net_bootstrap` returns its per-edge table, the `summary`
field described above. For a `net_bootstrap_group` it returns the tables
of all groups stacked into one data frame, with a first column `group`
naming the network each row comes from; the group object keeps that
table from the start (its `"summary"` attribute); for a
`wtna_boot_mixed` it returns a list of the `transition` and
`cooccurrence` tables. The
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods draw a
`net_bootstrap` or `net_bootstrap_group` with the cograph package and
return `x` invisibly; without cograph they raise an error of class
`nestimate_missing_package`.

## Details

The two tests and the inclusive boundary rule follow
[`tna::bootstrap()`](https://sonsoles.me/tna/reference/bootstrap.html).

A latency network (`method = "latency"`) is resampled by its sequences,
and every edge's weight is recomputed from the replies of the drawn
sequences. A percentile cap the network resolved from its own replies is
resolved again in every resample; a cap in seconds, or one pooled over
the groups of a grouped build, keeps its value. A resample whose
resolved cap is 0 seconds (its replies mostly instant) stops the
bootstrap with an error of class `nestimate_latency_zero_cap`; give the
cap in seconds. Per-unit caps (`latency_scope` other than `"global"`)
and `actor` raise an error of class `nestimate_latency_resampling` or
`nestimate_actor_unsupported`; to resample within groups, build the
network with `group` and bootstrap the group. With the default
`aggregate = "mean"`, the stability test is run on the speed score
`(weight - floor) / (1 - floor)`, which runs from 0 (every reply at or
past the cap) to 1 (every reply instant), because a band around a mean
weight between the floor and 1 passes almost every edge. An edge whose
replies come from fewer than 5 sequences cannot vary across resamples
and gets a p-value of 1. The summary adds each edge's `n_replies`,
`n_sequences` and `cv`, the coefficient of variation of its resampled
speed scores. These rules were checked by simulation against known reply
speeds: with a percentile cap the 95% intervals covered 0.91-0.95 of the
true weights from 30 sequences on, and an edge called stable was within
25% of its true score in 97-100% of datasets from 300 sequences on.
Bootstrapping latency networks is experimental: every call says so in a
message of class `nestimate_experimental` (once for a group of
networks).

Transition networks (`"relative"`, `"frequency"`, `"co_occurrence"`, and
`wtna` networks, which hold the same one-hot counts) take a fast path:
the count matrix of every sequence is computed once, and each replicate
sums the counts of the sequences drawn, then applies the network's
normalisation, scaling and threshold. With `params = list(concat = k)`,
the consecutive groups of up to `k` rows merged by the estimator are the
sequences resampled; joins inside each merged sequence are retained.
With `actor`, a merged sequence must belong entirely to one actor. Every
other method (the association methods, `"attention"`, `"ngram"`,
`"gap"`, `"reverse"` and registered estimators) is re-estimated in full
on resampled rows. A replicate whose estimation fails, or that loses a
node, is left out of the p-values, with a warning of class
`nestimate_resample_failed` that counts them, and the bootstrap
statistics are computed over the remaining replicates; if every
replicate fails, every p-value is 1.

A network built from an edge list (for example an `mcml` from
[`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
with `from` and `to`) has no sequences, so each transition is resampled
as an independent case, with a warning of class
`nestimate_edgelist_resampling` that points to the alternatives. An
`mcml` built with a `method` other than `"sum"` (such as `"mean"` or
`"max"`) combines the transitions of each resample by that method, so
every replicate is the `mcml` that
[`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
gives on the resampled rows; `actor` is then not supported and raises an
error of class `nestimate_actor_unsupported`.

## Nested data and `actor`

The bootstrap resamples sequences as independent units. When sequences
are nested in actors (sessions in students, students in teams), `actor`
names the column identifying the actor, and whole actors are resampled
with replacement, keeping all their sequences together: the cluster
bootstrap that resamples at the top level only (Davison & Hinkley, 1997,
section 3.8; Field & Welsh, 2007). The number of sequences per replicate
then varies with the actors drawn.

Several columns, outermost first (`actor = c("Group", "Student")`,
students within teams), name nested levels. Every column is checked, but
only the outermost level is resampled: whole teams, each with all its
students and sessions. Resampling inside the drawn clusters as well
(students within teams) adds their variation a second time and
overstates the variance (Davison & Hinkley, 1997, section 3.8). The ICC
and design effect are then those of the outermost level, and
[`print()`](https://rdrr.io/r/base/print.html) names it as the resampled
level.

With `actor`, the result also reports the nesting effect. The ICC is the
proportion of the total variance that lies between actors (Shrout &
Fleiss, 1979); an ICC close to 0 indicates little evidence of a nesting
effect. It is computed as in
[`permutation`](https://pak.dynasite.org/Nestimate/reference/permutation.md).
The design effect is the ratio of the variance under the nested design
to the variance had the sequences been sampled independently (Kish,
1965): here, the variance of the edge weights over actor-level
replicates divided by their variance over sequence-level replicates
drawn in the same run, reported as the median over edges. `actor` is
available for transition networks (`"relative"`, `"frequency"`,
`"co_occurrence"`).

When to set `actor`: resampling sequences describes the variability of
these actors' sequences; to generalise to other actors (other students,
other teams), resample actors. A drawn actor brings all of their
sequences, so a replicate can contain an actor twice or not at all. The
design effect, not the ICC alone, decides how much this matters: Kish's
approximation `1 + (m - 1) * ICC` for clusters of m equally informative
units grows with the cluster size, so a small ICC over large clusters
still widens the intervals. In one data set of sessions nested in
students, the transitions of one student correlated at about 0.01, yet
with about 59 transitions per student (size-weighted mean) the Rao-Scott
design effect of the transition table was about 1.5
([`mosaic_test()`](https://pak.dynasite.org/Nestimate/reference/mosaic_test.md)).
The printed values, which take the sequence as the unit, were an ICC of
0.05 and a design effect of 1.24; resampling students gave intervals
about a quarter wider than resampling sessions, and fewer significant
edges (18 against 22).

## References

Davison, A. C., & Hinkley, D. V. (1997). *Bootstrap Methods and Their
Application*. Cambridge University Press.

Field, C. A., & Welsh, A. H. (2007). Bootstrapping clustered data.
*Journal of the Royal Statistical Society: Series B*, 69(3), 369-390.

Kish, L. (1965). *Survey Sampling*. Wiley.

Shrout, P. E., & Fleiss, J. L. (1979). Intraclass correlations: Uses in
assessing rater reliability. *Psychological Bulletin*, 86(2), 420-428.

## See also

[`bayes_certainty`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md)
for the closed-form Bayesian counterpart (same result layout, no
resampling);
[`build_network`](https://pak.dynasite.org/Nestimate/reference/build_network.md)

## Examples

``` r
net <- build_network(data.frame(V1 = c("A","B","C"), V2 = c("B","C","A")),
  method = "relative")
boot <- bootstrap_network(net, iter = 10)
# \donttest{
set.seed(1)
seqs <- data.frame(
  V1 = sample(LETTERS[1:4], 30, TRUE), V2 = sample(LETTERS[1:4], 30, TRUE),
  V3 = sample(LETTERS[1:4], 30, TRUE), V4 = sample(LETTERS[1:4], 30, TRUE)
)
net <- build_network(seqs, method = "relative")
boot <- bootstrap_network(net, iter = 20)
print(boot)
#> Bootstrap Network  [Transition Network (relative) | directed]
#>   Iterations : 20  |  Nodes : 4
#>   Edges      : 0 significant / 16 total
#>   CI         : 95%  |  Inference: stability  |  CR [0.75, 1.25]
summary(boot)
#>    from to    weight      mean         sd   p_value   sig   ci_lower  ci_upper
#> 1     A  A 0.1304348 0.1297305 0.07133158 0.6190476 FALSE 0.01759259 0.2400000
#> 2     A  B 0.3043478 0.3259057 0.08222511 0.3333333 FALSE 0.19275000 0.4679091
#> 3     A  C 0.1304348 0.1460403 0.08825357 0.7619048 FALSE 0.00000000 0.3000000
#> 4     A  D 0.4347826 0.3983235 0.07417239 0.1904762 FALSE 0.27434615 0.5138158
#> 5     B  A 0.1724138 0.1684285 0.06061560 0.5714286 FALSE 0.09522727 0.2937353
#> 6     B  B 0.4137931 0.4099438 0.08906994 0.2380952 FALSE 0.24966667 0.5617759
#> 7     B  C 0.2068966 0.2321093 0.07205804 0.6190476 FALSE 0.11255208 0.3420833
#> 8     B  D 0.2068966 0.1895184 0.07979913 0.4761905 FALSE 0.06543040 0.3320513
#> 9     C  A 0.4000000 0.4054543 0.08641272 0.3809524 FALSE 0.27329060 0.5488095
#> 10    C  B 0.2000000 0.1645655 0.07307166 0.7142857 FALSE 0.05402047 0.2932143
#> 11    C  C 0.1500000 0.1547167 0.06311232 0.7142857 FALSE 0.05402047 0.2544414
#> 12    C  D 0.2500000 0.2752635 0.08933792 0.6190476 FALSE 0.14285714 0.4180556
#> 13    D  A 0.1666667 0.1685830 0.07063025 0.4761905 FALSE 0.07599432 0.3102163
#> 14    D  B 0.2222222 0.2256292 0.13134741 0.7619048 FALSE 0.00000000 0.4000000
#> 15    D  C 0.4444444 0.4462158 0.14844535 0.2857143 FALSE 0.19500000 0.7496528
#> 16    D  D 0.1666667 0.1595720 0.12504572 0.8095238 FALSE 0.00000000 0.3781250
#>      cr_lower  cr_upper
#> 1  0.09782609 0.1630435
#> 2  0.22826087 0.3804348
#> 3  0.09782609 0.1630435
#> 4  0.32608696 0.5434783
#> 5  0.12931034 0.2155172
#> 6  0.31034483 0.5172414
#> 7  0.15517241 0.2586207
#> 8  0.15517241 0.2586207
#> 9  0.30000000 0.5000000
#> 10 0.15000000 0.2500000
#> 11 0.11250000 0.1875000
#> 12 0.18750000 0.3125000
#> 13 0.12500000 0.2083333
#> 14 0.16666667 0.2777778
#> 15 0.33333333 0.5555556
#> 16 0.12500000 0.2083333

# Students nested in teams: resample whole teams
teams <- build_network(group_regulation_long, method = "relative",
                       actor = "Actor", action = "Action", time = "Time",
                       group = "Achiever")
bootstrap_network(teams, iter = 20, actor = "Group", seed = 1)
#> bootstrap_network(): with 12,721 transitions the adaptive consistency range is [0.84, 1.16], narrower than the range in use [0.75, 1.25]. `consistency_range = "adaptive"` is recommended for a dataset of this size.
#>   Edge                    High      Low     
#>   --------------------------------------------
#>   synthesis→consensus     0.571     0.386   
#>   cohesion→consensus      0.536     0.449   
#>   adapt→consensus         0.515     0.458   
#>   consensus→plan          0.363     0.431   
#>   discuss→consensus       0.427     0.216   
#>   ... and 30 more shared significant edges
#> 
#> Grouped Bootstrap  [2 groups | 20 iterations | 95% CI]
#>   High                  40 sig / 76 total  |  Group: 100 actors, ICC -0.003, design effect 1.14
#>   Low                   42 sig / 75 total  |  Group: 100 actors, ICC -0.001, design effect 0.99
#>   Shared (all groups)   35 edges
# }
```
