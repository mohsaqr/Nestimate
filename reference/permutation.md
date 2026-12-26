# Test whether two networks differ by permutation

`permutation()` tests whether two networks differ more than chance would
produce. The sequences (or, for association networks, the rows) behind
both networks are pooled, and the group labels are shuffled `iter`
times. Both networks are re-estimated on every shuffle, and each
observed difference is compared with the shuffled ones. The function
tests every edge, the network as a whole, and, with `measures`, the
nodes' centralities.

The test compares two networks from
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
estimated with the same method on the same nodes, for every built-in
method and for registered estimators whose result keeps the data
(`cleaned_data`, see
[`register_estimator()`](https://pak.dynasite.org/Nestimate/reference/register_estimator.md)).
Grouped networks (or an `mcml`, converted with
[`as_tna()`](https://pak.dynasite.org/Nestimate/reference/as_tna.md))
are tested pair by pair: every pair of groups when `y` is `NULL`, or the
groups of the same name in a second grouped network. Two mixed
[`wtna()`](https://pak.dynasite.org/Nestimate/reference/wtna.md) results
are tested on their transition and co-occurrence networks, and two
edge-betweenness results are tested on their edge betweenness.

A small p-value shows that the observed difference is larger than the
shuffles produce. It does not show how large or how probable the
difference is;
[`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md)
estimates that. With many edges, some fall below `alpha` by chance, so
set `adjust` to correct for multiplicity. The shuffle treats every
sequence as exchangeable; when sequences are nested in persons or teams,
set `actor` and inspect what nesting changes with
[`permutation_diagnostics()`](https://pak.dynasite.org/Nestimate/reference/permutation_diagnostics.md).

## Usage

``` r
permutation(
  x,
  y = NULL,
  iter = 1000L,
  alpha = 0.05,
  paired = FALSE,
  adjust = "none",
  measures = NULL,
  nlambda = NULL,
  seed = NULL,
  actor = NULL,
  equal_actors = c("none", "mean", "max")
)

# S3 method for class 'net_permutation'
print(x, ...)

# S3 method for class 'net_permutation'
summary(object, ...)

# S3 method for class 'net_permutation_group'
print(x, ...)

# S3 method for class 'net_permutation_group'
summary(object, ...)

# S3 method for class 'wtna_perm_mixed'
print(x, ...)

# S3 method for class 'wtna_perm_mixed'
summary(object, ...)

# S3 method for class 'net_permutation'
plot(x, ...)

# S3 method for class 'net_permutation_group'
plot(x, ...)
```

## Arguments

- x:

  The first network for the test, or a permutation result for
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). It can be a
  network from
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
  a bare network object, a grouped network, an `mcml`, a mixed
  [`wtna()`](https://pak.dynasite.org/Nestimate/reference/wtna.md)
  result, an edge-betweenness result, or a `tna` model or `group_tna`,
  rebuilt from its own sequences with
  [`as_netobject()`](https://pak.dynasite.org/Nestimate/reference/as_netobject.md).
  When `actor` is supplied and the model keeps no metadata, the test
  stops; models built with
  [`tna::prepare_data()`](https://sonsoles.me/tna/reference/prepare_data.html)
  keep metadata.

- y:

  The second network, of the same kind as `x` and using the same method
  and nodes (node order may differ); other methods or nodes stop the
  test. The default is `NULL`, which tests every pair of groups when `x`
  is grouped or an `mcml`. When both `x` and `y` are grouped networks,
  only groups with matching names are tested, and having none in common
  stops the test.

- iter:

  The number of shuffles to run, at least `2`, with default `1000`. The
  smallest attainable p-value is `1 / (iter + 1)`. Increasing `iter`
  lowers that floor and makes the null distribution more precise.

- alpha:

  The significance level strictly between `0` and `1`, defaulting to
  `0.05`. It marks significant edges and centralities and sets the
  threshold for the few-actors warning. Changing `alpha` does not change
  the p-values.

- paired:

  Whether the two networks hold paired observations, such as the same
  people measured twice (`FALSE` by default). The i-th sequence or row
  of `x` is paired with the i-th of `y`; for one-hot data, the i-th
  actor in the order the actors first appear. Each shuffle swaps the two
  members of a pair at random instead of shuffling all labels, so `x`
  and `y` must have the same number of sequences (after `concat`) or
  rows. It cannot be combined with `actor`, of which pairing is the
  special case of one actor per pair.

- adjust:

  The multiplicity correction applied to p-values via
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). The
  default is `"none"`; other choices are `"holm"`, `"hochberg"`,
  `"hommel"`, `"bonferroni"`, `"BH"`, `"BY"`, and `"fdr"`, and any other
  value stops the test before anything runs. Edge correction runs over
  edges non-zero in either network (including self-loops, counting each
  undirected pair once while keeping symmetry), and cells zero in both
  networks keep `1`; centrality p-values are adjusted separately across
  all states and measures. With `"none"` at `alpha = 0.05`, about 5% of
  null edges appear significant, so use `"BH"` when reporting many
  edges, and with three or more groups each pair is adjusted over its
  own edges, not across pairs.

- measures:

  Centrality measures to test alongside the edges, with default `NULL`
  (edges only). Accepted names are `"OutStrength"`, `"InStrength"`,
  `"ClosenessIn"` (or `"InCloseness"`), `"ClosenessOut"` (or
  `"OutCloseness"`), `"Closeness"`, `"Betweenness"`, `"BetweennessRSP"`,
  `"Diffusion"`, `"Clustering"`, or `"all"`. Each state and measure
  receives an observed difference, an effect size, and a p-value from
  the same shuffles as the edges, computed with
  [`net_centrality()`](https://pak.dynasite.org/Nestimate/reference/net_centrality.md)
  defaults (no self-loops, heavier edges as shorter steps, and
  `Diffusion` range-normalised to `0-1` per network); an unknown name
  stops the test, and edge-betweenness inputs do not accept `measures`.

- nlambda:

  Ignored and kept for compatibility, with default `NULL`. Shuffled
  glasso networks keep the `nlambda` and other settings from the
  original build, and passing a non-`NULL` value triggers a warning.

- seed:

  An optional integer seed that makes the shuffles reproducible (`NULL`
  by default). It leaves the session's random stream as it was, and with
  grouped input each pair or shared group uses the same seed.

- actor:

  Column name or names identifying the actor behind each sequence, such
  as a student or team (`NULL` by default). The function checks network
  metadata first and then wide sequence data, shuffling whole actors and
  reporting nesting diagnostics. Multiple names, outermost first (such
  as `c("Group", "Student")`), define nested levels shuffled within the
  units above them; missing, incomplete, or misaligned columns stop the
  test.

- equal_actors:

  Whether to compare groups at the same actor count, defaulting to
  `"none"`. `"mean"` and `"max"` draw the larger group down to the
  smaller group's actor count across `200` fixed priority subsets,
  testing either the mean difference or the largest-size subset
  difference (keeping its sign) against the same `200` subsets in every
  shuffle. Every subset draws whole actors, those of `actor` or of the
  column the network was built with when `actor` is `NULL`. Under
  `actor_weight` this must be the weighting actor, and every subset is
  reweighted (under `"icc"` with `rho` estimated again from the subset).
  The equal-size contrast is reported in `diff` alongside full-network
  weights in [`summary()`](https://rdrr.io/r/base/summary.html), at
  `200` times the build cost, and the test stays exact. `"max"` answers
  whether some subset of equal size differs more than chance allows, and
  its difference is a bound, not an estimate. The design effect is not
  reported. The option applies only to sequence-counted networks with
  actors in one group, without `paired = TRUE`, `measures`, or
  edge-betweenness input.

- ...:

  Unused for [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html). For
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), arguments
  pass to
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html),
  once per panel for grouped results.

- object:

  A permutation result passed to
  [`summary()`](https://rdrr.io/r/base/summary.html).

## Value

The permutation result. [`print()`](https://rdrr.io/r/base/print.html)
shows the settings, the number of edges tested and significant, the
global test and, with `actor`, the ICC and design effects, and returns
its input invisibly. [`summary()`](https://rdrr.io/r/base/summary.html)
returns the edge table.

Grouped input gives a named list of such results, one per group pair
(named `"<group i> vs <group j>"`) when `y` is `NULL` and one per shared
group name otherwise. Its
[`summary()`](https://rdrr.io/r/base/summary.html) stacks the edge
tables with a leading `group` column. Two mixed
[`wtna()`](https://pak.dynasite.org/Nestimate/reference/wtna.md) inputs
give the results for the `transition` and `cooccurrence` networks, and
[`summary()`](https://rdrr.io/r/base/summary.html) returns a list of
their two edge tables.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
difference network of a single or grouped result with
[`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
and returns `x` invisibly; it needs the cograph package.

Fields of a single result:

- `x`, `y`: The two networks compared.

- `diff`: Observed difference matrix, `x - y`.

- `diff_sig`: Observed difference where `p < alpha`, and `0` otherwise.

- `p_values`: P-value matrix, adjusted when `adjust` is not `"none"`.

- `effect_size`: Observed difference divided by the SD of shuffled
  differences.

- `summary`: Edge table returned by
  [`summary()`](https://rdrr.io/r/base/summary.html), one row per edge
  present in either network (one per unordered pair when undirected),
  with columns `from`, `to`, `weight_x`, `weight_y`, `diff`,
  `effect_size`, `p_value`, and `sig`.

- `global`: Data frame with `statistic` (`"M"` and `"S"`), `observed`,
  and `p_value` (absent for edge-betweenness input).

- `method`: Network estimation method (`"edge_betweenness"` for
  edge-betweenness input).

- `source_method`: Source network method for edge-betweenness input.

- `edge_betweenness`: `invert` setting and source method for
  edge-betweenness input.

- `iter`, `alpha`, `paired`, `adjust`: Settings used for the test.

- `actor`: `actor` column name(s), outermost first, or `NULL`.

- `n_actors`: Number of distinct actors at the innermost level, or
  `NULL`.

- `actor_levels`: Present only with multiple `actor` levels; one row per
  level with `level`, `n_actors`, `n_pure` and `n_crossed` (the units
  the shuffle met at that level, inside crossed units of the level
  above, that sit in one group or in both), and `design` (`"between"`,
  `"within"`, `"mixed"`, or `"not opened"` when no unit above was
  crossed).

- `null_sd`: Matrix of shuffled-difference SDs used as effect-size
  denominators.

- `null_sd_m`: SD of `M` across shuffles (absent for edge-betweenness
  input).

- `clustering`: Present only with `actor` and `equal_actors = "none"`;
  one-row data frame with `n_sequences`, `n_actors`, `design`, `icc`,
  `icc_ci_lower`, `icc_ci_upper`, `deff_edges` (the median design effect
  over edges), `deff_global` (the design effect for `M`), `min_p`, and
  Kish's `effective_actors` (`(sum_a T_a)^2 / sum_a T_a^2`, with `T_a`
  the transitions of actor `a` in both networks), the number of equally
  sized actors the sample is worth. `min_p` is the smallest p-value the
  exact test over the actors' arrangements can give: one over their
  number, or `1 / (iter + 1)` when larger. The reported p-values are
  Monte Carlo estimates, so with few arrangements one can fall below it
  by chance.

- `clustering_edges`: Present as `clustering`; per-edge table with
  `from`, `to`, `icc`, `null_sd_actor`, `null_sd_sequence`, and `deff`.

- `equal_actors`: Present only when `equal_actors` is not `"none"`,
  containing `contrast`, `n_actors` (the actors each group is drawn down
  to), and `subsets` (`200`).

- `centralities`: Present only with `measures`, containing `stats` (one
  row per state and measure, with `state`, `centrality`, `diff_true`,
  `effect_size` and `p_value`), `diffs_true` (the observed differences,
  one row per state and one column per measure), and `diffs_sig` (the
  same where `p < alpha`, else `0`).

## Details

### What is tested

Two questions are answered from the same shuffles. Edge tests ask
whether each edge's weight difference (`x - y`) is larger in absolute
value than the shuffles produce, reporting an effect size (observed
difference divided by the SD of shuffled differences, or `0` when that
SD is `0`) and a p-value
`(number of shuffles at least as extreme + 1) / (iter + 1)`. Global
tests ask whether the two networks differ overall using `M` (sum of
absolute differences across all matrix cells; undirected edges count
twice) and `S` (largest absolute difference), needing no multiplicity
correction.

These letters follow this function's convention rather than
[`nct()`](https://pak.dynasite.org/Nestimate/reference/nct.md), where
`M` is the largest edge difference and `S` is global strength
difference. With `iter = 1000`, the smallest p-value is
`1 / (iter + 1) = 0.000999`, meaning no shuffle matched or exceeded the
observed difference.

### Estimation and speed

For transition methods, per-sequence count matrices are computed once
and each shuffle re-sums them, applying the networks' `scaling` and
`threshold` to every shuffled network. This keeps a large `iter` fast.
Other methods re-run the estimator on every shuffle (`cor` and `pcor`
use a lighter direct path). Latency networks, alone or in a group,
cannot be permuted; use
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
instead. A network that rests on one sequence, one-hot data with no
actor or session, and a sequence network with no observed transition
also stop the test.

For `glasso`, every shuffled network uses its own lambda path and `x`'s
`params` (`nlambda`, `lambda.min.ratio`, `gamma`, `penalize.diagonal`,
`refit`) so the observed difference and null come from one estimator
(van Borkulo et al. 2023). Two association networks built with different
settings stop the test. Wide rows merged with `concat` are shuffled as
merged sequences. With `actor`, each merged sequence must lie within one
actor, and paired tests need the same number of merged sequences. Both
networks must share the same `weighted` setting. A refit that fails or
returns non-finite weights stops the test without p-values and reports
the number of failed shuffles. For edge-betweenness input, source
networks are shuffled and edge betweenness is recomputed on each shuffle
using the same source method and `invert` setting. The centrality block
matches
[`tna::permutation_test()`](https://sonsoles.me/tna/reference/permutation_test.html),
so zero-variance shuffled differences can yield `NaN` or `Inf` effect
sizes.

### Nested data and actor

Shuffling normally treats every sequence as exchangeable. When multiple
sequences belong to one actor, `actor` keeps whole actors together if
all their sequences sit in one group, or shuffles labels within the
actor if their sequences span both groups; mixed designs combine both
(Good, 2005; Anderson & ter Braak, 2003). This changes p-values and
effect sizes without changing observed differences. When the groups are
made of different actors, set `actor`: shuffling single sequences then
treats the sequences of one actor as independent, and the test is too
liberal. Too few actors can leave no p-value below `alpha` and trigger a
warning.

With multiple columns ordered outermost first (such as
`c("Group", "Student")`), units combine with their ancestors and labels
shuffle within the enclosing units. A team in both groups opens to
shuffle students within it, never with students of another team, and a
student in both groups opens down to sequences; specify nested levels
whenever groups are assigned below the top level. A level that adds no
units below the one before it stops the test. A column whose ids repeat
across the units of the next column cannot be told apart from a
correctly nested one, so the order of the columns is your statement of
the design. `actor` works for `"relative"`, `"frequency"`, and
`"co_occurrence"` networks built from sequences, not for methods without
row identifiers. For a one-hot network it must be constant within each
of the network's own actors.

In one data set of sessions nested in students, with two groups of
different students and no true difference, shuffling single sequences
gave `11.7%` significant edges at `alpha = 0.05` (`23%` of replicates
with at least one edge after Benjamini-Hochberg adjustment), versus
`4.6%` (`0.5%`) when shuffling whole students. For within-actor pre/post
designs, plain and actor shuffles were similar (`5.1%` vs `5.0%`), but
this does not establish validity for other within-actor designs, where
the shuffles must respect the assignment mechanism or exchangeability
under the null. Nesting impact depends on the design effect rather than
ICC alone: in that data, transitions correlated at about `0.01`, yet
with a size-weighted mean of about `59` transitions per student the
Rao-Scott design effect of the transition table was about `1.5`
([`mosaic_test()`](https://pak.dynasite.org/Nestimate/reference/mosaic_test.md)),
while the printed ICC (`0.05`) reflects sequence-level correlation
(`1.24` design effect for the bootstrap). Kish's approximation with the
printed ICC therefore counts sequences per actor, not transitions.

### ICC and design effect

With `actor`, [`print()`](https://rdrr.io/r/base/print.html) also
reports the intraclass correlation (ICC), the share of variance between
actors (Shrout & Fleiss, 1979), where a value close to 0 indicates
little evidence of a nesting effect. It is computed as a jackknife
bias-corrected, edge-frequency-weighted mean of one-way ANOVA ICCs on
transition shares within each group, with a 95% leave-one-actor-out
interval (Efron & Tibshirani, 1993). With multiple `actor` levels, ICC
is computed at the innermost level.

The design effect (Kish, 1965) is the ratio of clustered-shuffle
variance (the full nested scheme with multiple levels) to
single-sequence-shuffle variance from the same run, reported as the
median over edges and for `M`. For equal cluster size `m`, Kish's
approximation is `1 + (m - 1) * ICC`.

### Reading the printed output

    Permutation Test: Transition Network (relative probabilities) [directed]
      Iterations: 1000  |  Alpha: 0.05  |  Actor: Group (200 actors)
      Nodes: 9  |  Edges tested: 78  |  Significant: 42
      Global test (networks differ overall?): M = 2.612 (p = 0.000999)  |  ...
      Nesting in Group: ICC = -0.002 [95% CI -0.006, 0.002]  |  between design
      Design effect (1 = nesting does not matter): edges 1.03  |  global 1.20
      Effective actors (equal-sized actors the transitions are worth): 193.0 of 200

The second line shows settings and the `actor` column with its count (or
`Actor: Group > Student (nested)` for multiple levels). The third line
reports tested and significant edges, and the fourth line reports the
global test. With `actor`, later lines report ICC, its interval, the
design (`between`, `within`, or `mixed`), design effects and the
effective number of actors; multiple levels print one line with the
design and number of actors at every level before the innermost ICC, and
a final note appears when `min_p` exceeds `alpha`.

## References

Anderson, M. J., & ter Braak, C. J. F. (2003). Permutation tests for
multi-factorial analysis of variance. *Journal of Statistical
Computation and Simulation*, 73(2), 85-113.

Efron, B., & Tibshirani, R. J. (1993). *An Introduction to the
Bootstrap*. Chapman & Hall.

Good, P. (2005). *Permutation, Parametric, and Bootstrap Tests of
Hypotheses* (3rd ed.). Springer.

Kish, L. (1965). *Survey Sampling*. Wiley.

Shrout, P. E., & Fleiss, J. L. (1979). Intraclass correlations: Uses in
assessing rater reliability. *Psychological Bulletin*, 86(2), 420-428.

van Borkulo, C. D., van Bork, R., Boschloo, L., Kossakowski, J. J., Tio,
P., Schoevers, R. A., Borsboom, D., & Waldorp, L. J. (2023). Comparing
network structures on three aspects: A permutation test. *Psychological
Methods*, 28(6), 1273-1285.

## See also

[`permutation_diagnostics()`](https://pak.dynasite.org/Nestimate/reference/permutation_diagnostics.md)
to compare actor-level and ordinary tests side by side;
[`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md)
for the Bayesian complement, which answers how probable a difference is
and how large;
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md).

## Examples

``` r
s1 <- data.frame(V1 = c("A","B","C"), V2 = c("B","C","A"))
s2 <- data.frame(V1 = c("A","C","B"), V2 = c("C","B","A"))
n1 <- build_network(s1, method = "relative")
n2 <- build_network(s2, method = "relative")
perm <- permutation(n1, n2, iter = 10)
# \donttest{
set.seed(1)
d1 <- data.frame(V1 = sample(LETTERS[1:4], 20, TRUE),
                 V2 = sample(LETTERS[1:4], 20, TRUE),
                 V3 = sample(LETTERS[1:4], 20, TRUE))
d2 <- data.frame(V1 = sample(LETTERS[1:4], 20, TRUE),
                 V2 = sample(LETTERS[1:4], 20, TRUE),
                 V3 = sample(LETTERS[1:4], 20, TRUE))
net1 <- build_network(d1, method = "relative")
net2 <- build_network(d2, method = "relative")
perm <- permutation(net1, net2, iter = 20, seed = 42)
print(perm)
#> Permutation Test: Transition Network (relative probabilities) [directed]
#>   Iterations: 20  |  Alpha: 0.05
#>   Nodes: 4  |  Edges tested: 16  |  Significant: 2
#>   Global test (networks differ overall?): M = 3.858 (p = 0.0952)  |  S = 0.567 (p = 0.143)
summary(perm)
#>    from to   weight_x  weight_y        diff effect_size    p_value   sig
#> 1     A  A 0.33333333 0.2222222  0.11111111   0.7072043 0.52380952 FALSE
#> 2     A  B 0.06666667 0.3333333 -0.26666667  -2.0679738 0.04761905  TRUE
#> 3     A  C 0.20000000 0.2222222 -0.02222222  -0.1421124 0.90476190 FALSE
#> 4     A  D 0.40000000 0.2222222  0.17777778   1.1120847 0.23809524 FALSE
#> 5     B  A 0.30769231 0.3333333 -0.02564103  -0.1091872 1.00000000 FALSE
#> 6     B  B 0.38461538 0.0000000  0.38461538   2.0383530 0.09523810 FALSE
#> 7     B  C 0.23076923 0.2500000 -0.01923077  -0.1012939 1.00000000 FALSE
#> 8     B  D 0.07692308 0.4166667 -0.33974359  -1.7822963 0.14285714 FALSE
#> 9     C  A 0.33333333 0.1111111  0.22222222   0.8892224 0.42857143 FALSE
#> 10    C  B 0.66666667 0.3333333  0.33333333   1.2204017 0.28571429 FALSE
#> 11    C  C 0.00000000 0.2222222 -0.22222222  -1.3692569 0.23809524 FALSE
#> 12    C  D 0.00000000 0.3333333 -0.33333333  -1.6800434 0.19047619 FALSE
#> 13    D  A 0.00000000 0.5000000 -0.50000000  -1.6730600 0.14285714 FALSE
#> 14    D  B 0.00000000 0.2000000 -0.20000000  -0.8021641 0.52380952 FALSE
#> 15    D  C 0.33333333 0.2000000  0.13333333   0.4775517 0.66666667 FALSE
#> 16    D  D 0.66666667 0.1000000  0.56666667   2.8652993 0.04761905  TRUE

# Students are nested in teams, and Achiever is a team-level label:
# permute whole teams, not single students
net <- build_network(group_regulation_long, method = "relative",
                     actor = "Actor", action = "Action", time = "Time",
                     group = "Achiever")
permutation(net, iter = 20, actor = "Group", seed = 1)
#> Grouped Permutation Test
#> Groups: High vs Low 
#> 
#> -- High vs Low --
#> Permutation Test: Transition Network (relative probabilities) [directed]
#>   Iterations: 20  |  Alpha: 0.05  |  Actor: Group (200 actors)
#>   Nodes: 9  |  Edges tested: 78  |  Significant: 41
#>   Global test (networks differ overall?): M = 2.612 (p = 0.0476)  |  S = 0.210 (p = 0.0476)
#>   Nesting in Group: ICC = -0.002 [95% CI -0.006, 0.002]  |  between design
#>   Design effect (1 = nesting does not matter): edges 1.08  |  global 0.59
#>   Effective actors (equal-sized actors the transitions are worth): 193.0 of 200
# }
```
