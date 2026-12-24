# Bayesian Inference for Transition Networks

A transition network (Saqr et al., 2025) is estimated from a finite
number of transitions, so each of its edges is uncertain. Nestimate has
five functions that express that uncertainty as a posterior
distribution, following the Bayesian differential network analysis of
Johnston and Jendoubi (2026). Each starts from the counts behind the
network, places a prior on them, and reports posterior estimates with
credible intervals. The priors are conjugate, except in the nested
[`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md),
whose posterior is sampled by importance resampling.
[`bayes_certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md)
has closed forms; the others draw from the posterior. On the data below
every call takes a few seconds at most.

| Question | Function |
|----|----|
| How precisely do the observed counts determine each edge of one network? | [`bayes_certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md) |
| Which edges differ between two networks? | [`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md) |
| Which pairs of states occur together more often in one group than in another? | [`bayes_cooccurrence()`](https://pak.dynasite.org/Nestimate/reference/bayes_cooccurrence.md) |
| Do the flagged differences depend on the prior or the thresholds? | [`bayes_sensitivity()`](https://pak.dynasite.org/Nestimate/reference/bayes_sensitivity.md) |
| How unpredictable is the process, and which edges account for it? | [`entropy_bayes()`](https://pak.dynasite.org/Nestimate/reference/entropy_bayes.md) |

Every function except
[`bayes_sensitivity()`](https://pak.dynasite.org/Nestimate/reference/bayes_sensitivity.md)
takes `prior`, the pseudo-count the prior adds to the observed counts.
For transition counts the default, 0.5, is the Jeffreys prior (Jeffreys,
1946).
[`bayes_cooccurrence()`](https://pak.dynasite.org/Nestimate/reference/bayes_cooccurrence.md)
uses it as the prior count of units that contain both states. Every
function that draws from the posterior takes `seed`, which makes the
result reproducible and leaves the session’s own random stream as it
was.

## Data

`group_regulation_long` records the regulation actions of 2,000 students
working in 200 teams of 10, generated synthetically from the
`group_regulation` data of the tna package (Tikka, López-Pernas, & Saqr,
2025). Achievement (`Achiever`, High or Low) is recorded per team, so
the 100 teams of each level are nested in it.

``` r

library(Nestimate)
net <- build_network(group_regulation_long, method = "relative",
                     actor = "Actor", action = "Action", time = "Time")
achievers <- build_network(group_regulation_long, method = "relative",
                           actor = "Actor", action = "Action", time = "Time",
                           group = "Achiever")
achievers
#> Group Networks (2 groups, group_col: Achiever)
#> 
#>   Group  Nodes  Edges  Weights
#>   High   9      76     [0.001, 0.576]
#>   Low    9      75     [0.000, 0.462]
```

`net` is the transition network of all students; `achievers` holds one
network for each achievement level.

## Edge certainty in one network: `bayes_certainty()`

[`bayes_certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md)
gives each edge of a transition network a posterior distribution. The
transitions out of a state are multinomial; with a Dirichlet prior their
posterior is Dirichlet, and each edge probability is marginally Beta
(Gelman et al., 2013). The posterior mean, standard deviation and
credible interval therefore have closed forms. An edge is *certain* when
less than `ci_level` of its posterior mass lies outside a band of 0.75
to 1.25 times its weight, the consistency range (CR in the printed
result). The result has the layout of
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md),
so the same printing and plotting apply to it.
[`certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md)
is the same function under its earlier name.

``` r

edge_certainty <- bayes_certainty(net)
edge_certainty
#>   Edge                    Mean     95% CI          p
#>   ------------------------------------------------
#>   cohesion → consensus    0.497  [0.473, 0.521]  ***
#>   adapt → consensus       0.474  [0.431, 0.517]  ***
#>   synthesis → consensus   0.464  [0.426, 0.502]  ***
#>   consensus → plan        0.396  [0.384, 0.408]  ***
#>   monitor → discuss       0.375  [0.350, 0.400]  ***
#>   ... and 46 more certain edges
#> 
#> Certainty (Dirichlet)  [Transition Network (relative) | directed]
#>   Prior      : Dirichlet(0.50)  |  Nodes : 9
#>   Edges      : 51 certain / 78 total
#>   CI         : 95%  |  Inference: stability  |  CR [0.75, 1.25]
```

Of the 78 observed edges, 51 are certain. The strongest edges, such as
cohesion to consensus (0.497, interval 0.473 to 0.521), have intervals
narrow enough to fall inside the band. The 27 edges that are not certain
are rare transitions, each observed 56 times or fewer, so their
intervals are wide relative to their weight. Every certain edge is
observed at least 61 times.

``` r

head(summary(edge_certainty))
#>    from         to     weight       mean          sd      p_value   sig
#> 1 adapt   cohesion 0.27308448 0.27166504 0.019610550 4.835908e-04  TRUE
#> 2 adapt  consensus 0.47740668 0.47419669 0.022013963 4.700272e-08  TRUE
#> 3 adapt coregulate 0.02161100 0.02239533 0.006523304 3.947093e-01 FALSE
#> 4 adapt    discuss 0.05893910 0.05939630 0.010420543 1.534920e-01 FALSE
#> 5 adapt    emotion 0.11984283 0.11976631 0.014314416 3.581136e-02  TRUE
#> 6 adapt    monitor 0.03339882 0.03407984 0.007998835 2.880250e-01 FALSE
#>     ci_lower   ci_upper   cr_lower   cr_upper
#> 1 0.23409408 0.31092060 0.20481336 0.34135560
#> 2 0.43116315 0.51742063 0.35805501 0.59675835
#> 3 0.01145573 0.03683779 0.01620825 0.02701375
#> 4 0.04065122 0.08138609 0.04420432 0.07367387
#> 5 0.09315001 0.14918612 0.08988212 0.14980354
#> 6 0.02019097 0.05139365 0.02504912 0.04174853
```

[`summary()`](https://rdrr.io/r/base/summary.html) returns one row per
edge: the observed `weight`, the posterior `mean` and `sd`, the
posterior mass outside the band (`p_value`, a posterior probability, not
a frequentist p-value), the decision (`sig`), the credible interval
(`ci_lower`, `ci_upper`) and the band itself (`cr_lower`, `cr_upper`).

Without `actor`, every transition counts as independent. When the
sequences come from students nested in teams, transitions from the same
team may be more alike than transitions from different teams. With
`actor`, the counts of each state are divided by their design effect,
estimated by moments from the Pearson chi-square of the actors by
destinations table (Brier, 1980; Koehler & Wilson, 1986), so the
intervals follow the effective number of transitions.

``` r

nested_certainty <- bayes_certainty(net, actor = "Group")
summary(nested_certainty, table = "states")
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

The intraclass correlations are below 0.012 and the design effects lie
between 1.00 and 1.23: the teams leave each state in much the same way.
The nested result marks the same 51 edges as certain.

``` r

cograph::splot(edge_certainty)
```

![](bayesian-inference_files/figure-html/certainty-plot-1.png)

[`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
draws the network from the certainty result.

`bayes_certainty(x, prior = 0.5, ci_level = 0.05, inference = c("stability", "threshold"), consistency_range = c(0.75, 1.25), edge_threshold = NULL, actor = NULL, min_actors = 3L)`

| Argument | Default | Meaning |
|----|----|----|
| `x` |  | A network built with `method = "relative"` (or `"tna"`), without `scaling`, or a grouped network, each group handled on its own. A `tna` model or `group_tna` is rebuilt from its sequences. |
| `prior` | `0.5` | Dirichlet concentration added to every cell of the count matrix, zero cells and self-loops included. |
| `ci_level` | `0.05` | Tail level of the equal-tailed credible intervals and of the decision: an edge is certain when its posterior mass outside the band (`p_value`) is below it. |
| `inference` | `"stability"` | `"stability"`: the mass outside the band `consistency_range` times the weight. `"threshold"`: the mass below `edge_threshold`. |
| `consistency_range` | `c(0.75, 1.25)` | The two multiplicative bounds of the band around each weight, for `"stability"`. |
| `edge_threshold` | `NULL` | The weight an edge must exceed, for `"threshold"`; `NULL` takes the 10th percentile of the non-zero weights. |
| `actor` | `NULL` | Column identifying the actor each sequence belongs to; each state’s counts are divided by their design effect. `NULL` treats every transition as independent. |
| `min_actors` | `3` | With `actor`: the fewest actors leaving a state for its design effect to be estimated; a state with fewer keeps design effect 1 and its edges are marked `nested = FALSE`. |

`summary(x, table = c("edges", "states"))` returns one row per edge, or
with `table = "states"` (needs `actor`) one row per state with its
intraclass correlation and design effect. `cograph::splot(x)` draws the
network.

## Comparing two networks: `bayes_compare()`

[`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md)
compares two networks edge by edge. For a relative network, the
transitions out of each state are Dirichlet-Multinomial in each group
(Strelioff et al., 2007), and the groups are compared on the difference
in transition probabilities. An edge is flagged when the credible
interval of the difference excludes zero, the absolute posterior mean
difference exceeds `mean_threshold` and the interval bound nearest zero
exceeds `bound_threshold`. A grouped network compares every pair of its
groups.

``` r

comparison <- bayes_compare(achievers, draws = 2000, seed = 1)
comparison
#> Grouped Bayesian Dirichlet-Multinomial Comparison 
#> Comparisons: High vs Low 
#>   High vs Low: 38 of 78 edges flagged
#> Use summary() for combined edge-level results.
head(summary(comparison))
#>    comparison  from         to   weight_x   weight_y      mean_x     mean_y
#> 1 High vs Low adapt   cohesion 0.26241135 0.27717391 0.257731959 0.27516779
#> 2 High vs Low adapt  consensus 0.51773050 0.46195652 0.505154639 0.45771812
#> 3 High vs Low adapt coregulate 0.00000000 0.02989130 0.003436426 0.03087248
#> 4 High vs Low adapt    discuss 0.03546099 0.06793478 0.037800687 0.06845638
#> 5 High vs Low adapt    emotion 0.14184397 0.11141304 0.140893471 0.11140940
#> 6 High vs Low adapt    monitor 0.02836879 0.03532609 0.030927835 0.03624161
#>   count_x count_y         diff effect_size    ci_lower    ci_upper   ci_width
#> 1      37     102 -0.017435826  -0.4144910 -0.09463310  0.06814489 0.16277799
#> 2      73     170  0.047436518   0.9678635 -0.04725360  0.14193109 0.18918469
#> 3       0      11 -0.027436057  -2.6665615 -0.04923937 -0.00724595 0.04199342
#> 4       5      25 -0.030655689  -1.5520123 -0.06704525  0.01056876 0.07761401
#> 5      20      41  0.029484075   0.9057146 -0.02937363  0.09712999 0.12650362
#> 6       4      13 -0.005313776  -0.3192637 -0.03775199  0.02837639 0.06612838
#>   p_difference p_value   sig
#> 1       0.6655   0.669 FALSE
#> 2       0.8245   0.351 FALSE
#> 3       0.9910   0.018  TRUE
#> 4       0.9385   0.123 FALSE
#> 5       0.8200   0.360 FALSE
#> 6       0.6515   0.697 FALSE
```

38 of the 78 edges are flagged as differing between high and low
achievers. `weight_x` and `weight_y` are the observed transition
probabilities in each group, and `mean_x` and `mean_y` the posterior
means. `diff` is the High minus Low difference in transition
probability, and `effect_size` is that difference divided by its
posterior standard deviation; `p_difference` is the posterior
probability that the difference lies on the side of zero its mean is on.
Adapt to coregulate is never observed among high achievers and 11 times
among low achievers, so its posterior mean among high achievers is small
but not zero (0.003). Its difference, -0.027, has an interval from
-0.049 to -0.007 and is flagged.

``` r

plot(comparison)
```

![](bayesian-inference_files/figure-html/compare-plot-1.png)

The plot draws the flagged edges of the difference network, coloured by
the sign of the difference and labelled with the posterior mean
difference and its credible interval.

### Frequency networks

For a frequency network, the count of each transition is Poisson given
its rate per unit of `exposure`, with a Gamma prior. The groups are
compared on the rate ratio, which in every posterior draw splits exactly
into a *volume* ratio (how often the source state is left) and a
*choice* ratio (where the moves go).

``` r

counts <- build_network(group_regulation_long, method = "frequency",
                        actor = "Actor", action = "Action", time = "Time",
                        group = "Achiever")
rates <- bayes_compare(counts, draws = 2000, seed = 1)
rates
#> Grouped Bayesian Rate Comparison 
#> Comparisons: High vs Low 
#>   High vs Low: 39 of 78 edges flagged
#> Use summary() for combined edge-level results.
summary(rates, what = "volume")
#>    comparison      state moves_x moves_y    rate_x    rate_y     ratio
#> 1 High vs Low      adapt     141     368 0.1441925 0.3722248 0.3873503
#> 2 High vs Low   cohesion     938     757 0.9433412 0.7617675 1.2396372
#> 3 High vs Low  consensus    3392    2937 3.3987493 2.9406082 1.1561169
#> 4 High vs Low coregulate     894    1076 0.8989603 1.0813281 0.8306261
#> 5 High vs Low    discuss    2003    1948 2.0068891 1.9529609 1.0287432
#> 6 High vs Low    emotion    1550    1287 1.5541887 1.2912670 1.2044356
#> 7 High vs Low    monitor     633     800 0.6379444 0.8051043 0.7921016
#> 8 High vs Low       plan    2892    3265 2.8964416 3.2664776 0.8872584
#> 9 High vs Low  synthesis     278     374 0.2820192 0.3778231 0.7466368
#>   ratio_lower ratio_upper p_difference   sig
#> 1   0.3185254   0.4667699        1.000  TRUE
#> 2   1.1267929   1.3623988        1.000  TRUE
#> 3   1.0996155   1.2146449        1.000  TRUE
#> 4   0.7643732   0.9066173        1.000  TRUE
#> 5   0.9628006   1.0939960        0.799 FALSE
#> 6   1.1204613   1.2948397        1.000  TRUE
#> 7   0.7123195   0.8802108        1.000  TRUE
#> 8   0.8424208   0.9328414        1.000  TRUE
#> 9   0.6363128   0.8736384        1.000  TRUE
subset(summary(rates), from == "adapt" & to == "cohesion",
       c(ratio, volume_ratio, choice_ratio, choice_lower, choice_upper))
#>       ratio volume_ratio choice_ratio choice_lower choice_upper
#> 1 0.3651068    0.3873503    0.9474742    0.6680116     1.267375
```

39 edges are flagged. The volume table shows how often each state is
left per sequence: high achievers leave adapt at 0.39 times the rate of
low achievers, and every edge out of adapt carries that ratio before the
choice of destination is considered. Adapt to cohesion is flagged with a
rate ratio of 0.37, which is the volume ratio, 0.39, times a choice
ratio of 0.95 (all three are posterior medians). The choice ratio’s
interval, 0.67 to 1.27, includes 1. High achievers move from adapt to
cohesion less often because they leave adapt less often, not because
they choose cohesion less often once they do.

### Sequences nested in actors

With `actor`, each actor has its own network, scattered around the group
network, and the groups are compared on the average actor. How alike the
actors are is estimated from the data and reported as an intraclass
correlation (ICC). The posterior of each state is sampled by importance
resampling (Rubin, 1988): draws from a multivariate t centred on the
posterior mode (Tierney & Kadane, 1986) are weighted by the exact
posterior, the t is moved to where the weighted draws lie, and a second
set is drawn and weighted (Cappé et al., 2004).

``` r

nested <- bayes_compare(achievers, actor = "Group", draws = 2000, seed = 1)
nested
#> Grouped Bayesian Dirichlet-Multinomial Comparison, nested in Group 
#> Comparisons: High vs Low 
#>   High vs Low: 38 of 78 edges flagged
#> Use summary() for combined edge-level results.
summary(nested, what = "icc")
#>    comparison      state actors_x actors_y        icc_x  icc_x_lower
#> 1 High vs Low      adapt       76       97 0.0065798294 1.253428e-04
#> 2 High vs Low   cohesion      100      100 0.0014886932 7.015734e-05
#> 3 High vs Low  consensus      100      100 0.0004584355 2.772130e-05
#> 4 High vs Low coregulate       99      100 0.0013958538 5.561016e-05
#> 5 High vs Low    discuss      100      100 0.0013408533 6.181674e-05
#> 6 High vs Low    emotion      100      100 0.0025477313 1.409245e-04
#> 7 High vs Low    monitor      100      100 0.0031565840 1.034761e-04
#> 8 High vs Low       plan      100      100 0.0006829724 3.645585e-05
#> 9 High vs Low  synthesis       98       98 0.0076198774 1.610638e-04
#>   icc_x_upper        icc_y  icc_y_lower icc_y_upper nested_x nested_y
#> 1 0.066064296 0.0075403278 1.998393e-04 0.043352386     TRUE     TRUE
#> 2 0.009722317 0.0019035108 7.529614e-05 0.011238354     TRUE     TRUE
#> 3 0.002417290 0.0006089040 3.181476e-05 0.003223001     TRUE     TRUE
#> 4 0.009013509 0.0026778144 9.380368e-05 0.011677918     TRUE     TRUE
#> 5 0.005913081 0.0013648526 7.160985e-05 0.005937196     TRUE     TRUE
#> 6 0.009580514 0.0016526417 6.866434e-05 0.008186972     TRUE     TRUE
#> 7 0.017319689 0.0013712013 5.504464e-05 0.008600883     TRUE     TRUE
#> 8 0.003206851 0.0006049855 2.721974e-05 0.002968244     TRUE     TRUE
#> 9 0.056866827 0.0173443460 8.194327e-04 0.061586412     TRUE     TRUE
```

The ICCs lie between 0.0005 and 0.02 in both groups: teams differ little
in how they leave each state, and the nested comparison flags the same
38 edges as the independent one. `nested_x` and `nested_y` are `FALSE`
for a state left by fewer than `min_actors` actors in that group, which
is then fitted as independent. A state whose posterior is represented by
too few effective draws, or whose fit did not converge, is named in a
warning, and its intervals are not reliable.

`bayes_compare(x, y = NULL, actor = NULL, exposure = "sequences", prior = 0.5, draws = 10000L, ci = 0.95, mean_threshold = 0.01, bound_threshold = 0.001, ratio_threshold = 1.1, ratio_bound = 1.02, min_count = 5L, min_actors = 3L, seed = NULL, prior_icc = 0.05, prior_spread = 2.5)`

| Argument | Default | Meaning |
|----|----|----|
| `x` |  | The first network, built with `"relative"` or `"frequency"`, or a grouped network whose groups are compared pairwise. A `tna` model or `group_tna` is rebuilt from its sequences. |
| `y` | `NULL` | The second network, of the same method and states as `x`. `NULL` with a grouped `x` compares every pair of its groups. |
| `actor` | `NULL` | Column identifying the actor each sequence belongs to; the sequences are treated as nested in actors. `NULL` treats every transition as independent. |
| `exposure` | `"sequences"` | Frequency networks: what the counts are a rate of. `"sequences"`: moves per sequence; `"transitions"`: each edge’s share of all moves; `"actors"`: moves per actor (needs `actor`); or a numeric vector `c(x, y)`. |
| `prior` | `0.5` | Dirichlet concentration (relative) or Gamma shape (frequency) added to every count. |
| `draws` | `10000` | Number of posterior draws behind the credible intervals. |
| `ci` | `0.95` | Mass of the equal-tailed credible interval. |
| `mean_threshold` | `0.01` | Relative networks: the absolute mean difference an edge must exceed to be flagged. |
| `bound_threshold` | `0.001` | Relative networks: the absolute value the interval bound nearest zero must exceed. |
| `ratio_threshold` | `1.1` | Frequency networks: the rate ratio an edge must be beyond (above it, or below its inverse). |
| `ratio_bound` | `1.02` | Frequency networks: the value the interval bound nearest 1 must be beyond. |
| `min_count` | `5` | Frequency networks: the fewest moves on an edge in each group for it to be flagged; rarer edges are marked `rare = TRUE`. |
| `min_actors` | `3` | With `actor`: the fewest actors leaving a state, in each group, for the state to be fitted as nested; a state with fewer is fitted as independent. |
| `seed` | `NULL` | An integer that makes the draws reproducible. |
| `prior_icc` | `0.05` | With `actor`: the ICC the prior on the actors’ concentration is centred on. |
| `prior_spread` | `2.5` | With `actor`: the standard deviation of the log concentration around that centre. |

`summary(x, what = c("edges", "volume", "icc"))` returns one row per
edge, per state with its volume ratio (frequency networks), or per state
with its ICC in each group (with `actor`).
`plot(x, type = c("network", "split"), significant_only = TRUE, title = NULL, state_colors = NULL)`
draws the difference network; `type = "split"` draws volume, choice and
rate ratio side by side for a frequency network.

## Comparing co-occurrence: `bayes_cooccurrence()`

[`bayes_cooccurrence()`](https://pak.dynasite.org/Nestimate/reference/bayes_cooccurrence.md)
compares how often two states appear in the same unit, beyond what their
prevalence predicts. For each pair it returns the lift in each group (1:
the pair occurs together as often as chance predicts), the ratio of the
two lifts with a credible interval, and a decision. A pair is flagged
when the interval of its lift ratio excludes 1, the ratio is beyond
`ratio_threshold`, and at least `min_pair` units in each group contain
both states. A state’s prevalence ratio is flagged by the same interval
and threshold. A unit with more events holds more states, so chance is
judged among units of the same size and the sizes are combined with the
same weights in both groups (Fienberg & Holland, 1973; DuMouchel, 1999).
Here the unit is a student’s sequence.

``` r

together <- bayes_cooccurrence(group_regulation_long, field = "Action",
                               by = "Actor", group = "Achiever",
                               draws = 2000, seed = 1)
together
#> Bayesian Co-occurrence Comparison: High (x) vs Low (y)
#>   Units: 1000 vs 1000 (size >= 2; 0 and 0 smaller units excluded)  |  Unit size: events, 2 to 26 (23 size groups)
#>   Pairs: 36  |  Rare (fewer than 20 units with both): 0  |  Flagged: 0 (consistent across sizes: 0)
#>   States flagged for prevalence: 4 of 9
summary(together, what = "prevalence")
#>                 state share_x share_y     ratio ratio_lower ratio_upper   sig
#> adapt           adapt   0.145   0.330 0.4415458   0.3675385   0.5176628  TRUE
#> cohesion     cohesion   0.608   0.541 1.1233192   1.0399583   1.2088074  TRUE
#> consensus   consensus   0.924   0.901 1.0250314   0.9986167   1.0535145 FALSE
#> coregulate coregulate   0.584   0.629 0.9291587   0.8657209   0.9976865 FALSE
#> discuss       discuss   0.805   0.772 1.0429183   0.9959893   1.0936685 FALSE
#> emotion       emotion   0.771   0.711 1.0841697   1.0284162   1.1401344 FALSE
#> monitor       monitor   0.470   0.566 0.8304615   0.7650998   0.9015777  TRUE
#> plan             plan   0.847   0.871 0.9724598   0.9371393   1.0076140 FALSE
#> synthesis   synthesis   0.276   0.327 0.8444755   0.7379982   0.9669592  TRUE
```

No pair of states is flagged: the lift ratios lie between 0.91 and 1.14.
Four pairs have intervals that exclude 1, such as adapt and discuss
(0.93, interval 0.89 to 0.98), but none of the four is beyond 1.1. The
groups differ instead in which states occur at all. Adapt appears in
14.5% of high achievers’ sequences and 33% of low achievers’ (ratio
0.44), and monitor and synthesis are also less common among high
achievers, while cohesion is more common.

``` r

head(summary(together))
#>       a          b both_x both_y share_x share_y    lift_x    lift_y     ratio
#> 1 adapt   cohesion     96    226   0.096   0.226 0.9489514 1.0399480 0.9123655
#> 2 adapt  consensus    142    317   0.142   0.317 1.0000428 0.9897898 1.0103082
#> 3 adapt coregulate     98    245   0.098   0.245 0.9732920 0.9925238 0.9788459
#> 4 adapt    discuss    131    318   0.131   0.318 1.0149006 1.0852202 0.9349956
#> 5 adapt    emotion    115    243   0.115   0.243 0.9326320 0.9201324 1.0139355
#> 6 adapt    monitor     76    211   0.076   0.211 0.9759095 0.9769608 0.9968609
#>   ratio_lower ratio_upper p_difference n_sizes consistent  rare   sig
#> 1   0.8273297   1.0058920       0.9670      11      FALSE FALSE FALSE
#> 2   0.9865034   1.0309055       0.8145      14      FALSE FALSE FALSE
#> 3   0.8973721   1.0652566       0.6705      10      FALSE FALSE FALSE
#> 4   0.8894767   0.9766797       0.9990      14      FALSE FALSE FALSE
#> 5   0.9424056   1.0840356       0.6480      13      FALSE FALSE FALSE
#> 6   0.8709552   1.1181631       0.5190      10      FALSE FALSE FALSE
```

[`summary()`](https://rdrr.io/r/base/summary.html) returns one row per
pair: the units containing both states in each group (`both_x`,
`both_y`), the lifts, their ratio and interval, the number of unit sizes
compared (`n_sizes`) and whether the difference has the same sign in
every size (`consistent`). `cooccurrence_pair(x, a, b)` prints the 2 x 2
table of one pair for every unit size.

`bayes_cooccurrence(data, field, by = NULL, group, actor = NULL, size = NULL, prior = 0.5, min_size = 2L, min_units = 30L, ratio_threshold = 1.1, min_pair = 20L, draws = 4000L, ci = 0.95, seed = NULL)`

| Argument | Default | Meaning |
|----|----|----|
| `data` |  | A long data frame with one row per event, or a 0/1 data frame with one row per unit. |
| `field` |  | The column holding the states (long data), or the state columns (0/1 data). |
| `by` | `NULL` | Long data: the column identifying the unit. `NULL` for 0/1 data. |
| `group` |  | The column giving each unit’s group (two values, constant within a unit), or for 0/1 data a vector with one value per row. |
| `actor` | `NULL` | The column giving the actor each unit belongs to, when units are nested in actors; the interval then comes from a Bayesian bootstrap over actors (Rubin, 1981). |
| `size` | `NULL` | The size of a unit: `"events"` (default for long data), `"states"` (distinct states; default for 0/1 data), or a numeric column. |
| `prior` | `0.5` | Expected co-occurrences added to the “both” cell of every size; the other cells are set so that the prior is centred on independence. |
| `min_size` | `2` | Units smaller than this are left out. |
| `min_units` | `30` | Sizes with fewer units than this, in either group, are combined with neighbouring sizes. |
| `ratio_threshold` | `1.1` | The lift ratio a pair must be beyond to be flagged. |
| `min_pair` | `20` | The fewest units containing the pair, in each group, for it to be flagged; rarer pairs are marked `rare = TRUE`. |
| `draws` | `4000` | Posterior draws (bootstrap draws with `actor`). |
| `ci` | `0.95` | Mass of the credible interval. |
| `seed` | `NULL` | An integer that makes the draws reproducible. |

`summary(x, what = c("pairs", "prevalence"))` returns one row per pair
or per state.
`plot(x, significant_only = TRUE, title = NULL, state_colors = NULL)`
draws the pairs as a network, with each state’s prevalence ratio under
its name when it is flagged.

## Sensitivity to the settings: `bayes_sensitivity()`

The prior and the thresholds of a comparison are choices.
[`bayes_sensitivity()`](https://pak.dynasite.org/Nestimate/reference/bayes_sensitivity.md)
reruns a comparison once for every value of every setting given,
changing one setting at a time, with the same random draws in every run,
and reports which flagged edges survive.

``` r

sensitivity <- bayes_sensitivity(comparison, prior = c(0.1, 1, 2),
                                 mean_threshold = c(0.005, 0.02))
sensitivity
#> Sensitivity Analysis, Bayesian relative comparison: 6 runs, one setting changed per run
#>   Flagged edges, original settings: 38  |  In every run: 30  |  In some runs only: 10
#> 
#>                     run original flagged retained removed added
#>             prior = 0.1      0.5      38       38       0     0
#>               prior = 1      0.5      38       38       0     0
#>               prior = 2      0.5      37       37       1     0
#>  mean_threshold = 0.005     0.01      40       38       0     2
#>   mean_threshold = 0.02     0.01      31       31       7     0
#> 
#>   Edges not flagged in every run:
#>     adapt -> coregulate (5 of 6 runs)
#>     consensus -> cohesion (5 of 6 runs)
#>     consensus -> emotion (5 of 6 runs)
#>     coregulate -> coregulate (5 of 6 runs)
#>     discuss -> monitor (5 of 6 runs)
#>     plan -> cohesion (5 of 6 runs)
#>     plan -> coregulate (5 of 6 runs)
#>     plan -> discuss (5 of 6 runs)
#>     cohesion -> synthesis (1 of 6 runs)
#>     emotion -> synthesis (1 of 6 runs) 
#> 
#>   Each run's comparison: summary(x, run = ) and plot(x, run = ).
```

The prior hardly matters: from 0.1 to 2 the flagged set loses at most
one edge. The edge lost at prior 2 is adapt to coregulate, which is
never observed among high achievers. The threshold on the mean
difference matters more. Raising it to 0.02 removes seven edges whose
difference lies between 0.01 and 0.02, and lowering it to 0.005 adds
two, cohesion to synthesis and emotion to synthesis. Thirty edges are
flagged in every run.

``` r

plot(sensitivity)
```

![](bayesian-inference_files/figure-html/sensitivity-plot-1.png)

Each bar counts, for one run, the edges flagged only under the original
settings (left) and only under the changed setting (right).

`bayes_sensitivity(x, ..., seed = 1L)`

| Argument | Default | Meaning |
|----|----|----|
| `x` |  | A result of [`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md) holding one comparison (two networks, or a grouped network with two groups), or of [`bayes_cooccurrence()`](https://pak.dynasite.org/Nestimate/reference/bayes_cooccurrence.md). |
| `...` |  | The settings to vary, each a vector of values, for example `prior = c(0.1, 1, 2)` or `prior_spread = c(1.5, 4)`. |
| `seed` | `1` | An integer: every run uses the same random draws. |

`summary(x, what = c("runs", "edges"), run = NULL)` returns one row per
run or per edge; with `run` it returns that run’s own edge table, with
`sig_original` beside `sig`.
`plot(x, type = c("summary", "edges"), title = NULL, run = NULL)` draws
the overview or the grid of edges by runs.

## Entropy of the process: `entropy_bayes()`

The entropy rate of a Markov chain is the average uncertainty of the
next state, in bits (Cover & Thomas, 2006). Each edge contributes how
often it is taken times its surprisal, -log2 of its transition
probability.
[`entropy_bayes()`](https://pak.dynasite.org/Nestimate/reference/entropy_bayes.md)
draws transition matrices from their Dirichlet posterior and computes
the entropy rate, the stationary entropy and the redundancy for every
draw, and each edge’s share of the entropy rate.

``` r

entropy <- entropy_bayes(net, draws = 1000, seed = 1)
entropy
#> Bayesian Transition Entropy (9 states, bits; Dirichlet prior 0.5, 1000 draws)
#> 
#>   entropy_rate:       2.411 [2.396, 2.425]
#>   stationary_entropy: 2.783 [2.771, 2.796]
#>   redundancy:         0.373 [0.361, 0.384]
#> 
#> Edges: 78 observed; 31 credible (share of h(P) credibly > 1%).
#> Use summary() for the edge table and plot() for the posterior.
summary(entropy, table = "chain")
#>             quantity      mean          sd  ci_lower  ci_upper
#> 1       entropy_rate 2.4108709 0.007427739 2.3963405 2.4249719
#> 2 stationary_entropy 2.7834385 0.006601259 2.7709574 2.7957468
#> 3         redundancy 0.3725676 0.006006281 0.3611661 0.3844682
head(summary(entropy))
#>        from         to count contribution          sd   ci_lower  ci_upper
#> 1 consensus       plan  2505   0.13198876 0.001103803 0.12973349 0.1340718
#> 2      plan       plan  2304   0.12981038 0.001690604 0.12676060 0.1330046
#> 3      plan  consensus  1788   0.12672370 0.001680722 0.12360807 0.1300134
#> 4 consensus    discuss  1190   0.11304962 0.001489069 0.10987345 0.1158017
#> 5 consensus coregulate  1188   0.11296926 0.001376541 0.11035813 0.1155832
#> 6      plan    emotion   904   0.09930534 0.001738252 0.09585995 0.1026729
#>        share share_lower share_upper credible
#> 1 0.05474819  0.05370204  0.05571685     TRUE
#> 2 0.05384542  0.05234794  0.05536471     TRUE
#> 3 0.05256517  0.05107437  0.05409607     TRUE
#> 4 0.04689221  0.04555954  0.04810491     TRUE
#> 5 0.04685907  0.04567096  0.04808791     TRUE
#> 6 0.04119170  0.03969723  0.04268917     TRUE
```

The entropy rate is 2.41 bits per transition, out of a maximum of
log2(9) = 3.17 for nine equally likely states, with an interval of width
0.03. The redundancy, 0.37 bits, is how much knowing the current state
reduces the uncertainty of the next one, the stationary entropy minus
the entropy rate. Consensus to plan contributes the most, 5.5% of the
entropy rate; 31 of the 78 edges credibly account for more than 1% of
it.

``` r

plot(entropy)
```

![](bayesian-inference_files/figure-html/entropy-plot-1.png)

The plot shows the contribution of the 25 largest edges with their
intervals; the dashed line marks 1% of the entropy rate.

`entropy_bayes(x, prior = 0.5, draws = 4000, ci = 0.95, min_share = 0.01, base = 2, seed = NULL)`

| Argument | Default | Meaning |
|----|----|----|
| `x` |  | The transition counts: a network with its sequences (recounted with its own settings), a frequency network, a `tna` model, a count matrix, or wide sequence data. A grouped network gives one result per group. |
| `prior` | `0.5` | Dirichlet concentration added to every cell of the count matrix. |
| `draws` | `4000` | Number of posterior draws, at least 100. |
| `ci` | `0.95` | Mass of the credible intervals. |
| `min_share` | `0.01` | An edge is credible when the lower limit of the interval of its share of the entropy rate exceeds this. |
| `base` | `2` | Logarithm base, which sets the unit: 2 for bits. |
| `seed` | `NULL` | An integer that makes the draws reproducible. |

`summary(x, table = c("edges", "chain"))` returns one row per edge, or
one row per chain-level quantity. `plot(x, top = 25, title)` draws the
contributions of the `top` edges.

## When to use which

[`bayes_certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md)
describes one network: how precisely each edge is known.
[`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md)
answers whether two networks differ, edge by edge, in transition
probability (relative networks) or in rate (frequency networks).
[`bayes_cooccurrence()`](https://pak.dynasite.org/Nestimate/reference/bayes_cooccurrence.md)
answers a different question, whether states appear together in the same
unit, and it separates that from how common each state is.
[`bayes_sensitivity()`](https://pak.dynasite.org/Nestimate/reference/bayes_sensitivity.md)
follows either comparison and shows whether its conclusions depend on
the prior or the thresholds.
[`entropy_bayes()`](https://pak.dynasite.org/Nestimate/reference/entropy_bayes.md)
summarises the whole process in one number with an interval and
attributes it to the edges.

When the sequences are nested in actors (students, teams, sessions),
pass `actor` to
[`bayes_certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md),
[`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md)
and
[`bayes_cooccurrence()`](https://pak.dynasite.org/Nestimate/reference/bayes_cooccurrence.md):
the intervals then follow the effective number of independent
observations. When the actors are alike, as in these data, the nested
and independent results agree; when they differ, the independent
intervals are too narrow.

The resampling counterparts are
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
for one network and
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
for two. They resample the sequences instead of assuming a distribution
for the counts, and take longer. On these data, with `seed = 1`,
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
marks the same 51 edges as stable, and
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
flags 42 edges, including all 38 flagged by
[`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md).
Another seed changes either count by an edge or two. Of the other four,
three differ by less than `mean_threshold` and one has an interval that
includes 0.

## How to cite this article

Johnston, L. J., Jendoubi, T., López-Pernas, S., & Saqr, M. (2026).
*Bayesian inference for transition networks*. Nestimate.
<https://doi.org/10.5281/zenodo.25537089> ·
[HTML](https://pak.dynasite.org/Nestimate/articles/bayesian-inference.html)
· [PDF](https://pak.dynasite.org/Nestimate/pdf/bayesian-inference.pdf)

## References

Brier, S. S. (1980). Analysis of contingency tables under cluster
sampling. *Biometrika, 67*(3), 591–596.

Cappé, O., Guillin, A., Marin, J.-M., & Robert, C. P. (2004). Population
Monte Carlo. *Journal of Computational and Graphical Statistics, 13*(4),
907–929.

Cover, T. M., & Thomas, J. A. (2006). *Elements of information theory*
(2nd ed.). Wiley.

DuMouchel, W. (1999). Bayesian data mining in large frequency tables,
with an application to the FDA spontaneous reporting system. *The
American Statistician, 53*(3), 177–190.

Fienberg, S. E., & Holland, P. W. (1973). Simultaneous estimation of
multinomial cell probabilities. *Journal of the American Statistical
Association, 68*(343), 683–691.

Gelman, A., Carlin, J. B., Stern, H. S., Dunson, D. B., Vehtari, A., &
Rubin, D. B. (2013). *Bayesian data analysis* (3rd ed.). CRC Press.

Jeffreys, H. (1946). An invariant form for the prior probability in
estimation problems. *Proceedings of the Royal Society of London A,
186*(1007), 453–461.

Johnston, L., & Jendoubi, T. (2026). How delivery mode reshapes resource
engagement: A Bayesian differential network analysis. TNA Workshop 2026.

Koehler, K. J., & Wilson, J. R. (1986). Chi-square tests for comparing
vectors of proportions for several cluster samples. *Communications in
Statistics – Theory and Methods, 15*(10), 2977–2990.

Rubin, D. B. (1981). The Bayesian bootstrap. *The Annals of Statistics,
9*(1), 130–134.

Rubin, D. B. (1988). Using the SIR algorithm to simulate posterior
distributions. In J. M. Bernardo, M. H. DeGroot, D. V. Lindley, & A. F.
M. Smith (Eds.), *Bayesian statistics 3* (pp. 395–402). Oxford
University Press.

Saqr, M., López-Pernas, S., Törmänen, T., Kaliisa, R., Misiejuk, K., &
Tikka, S. (2025). Transition network analysis: A novel framework for
modeling, visualizing, and identifying the temporal patterns of learners
and learning processes. In *Proceedings of the 15th International
Learning Analytics and Knowledge Conference* (pp. 351–361). ACM.
<https://doi.org/10.1145/3706468.3706513>

Strelioff, C. C., Crutchfield, J. P., & Hübler, A. W. (2007). Inferring
Markov chains: Bayesian estimation, model comparison, entropy rate, and
out-of-class modeling. *Physical Review E, 76*(1), 011106.
<https://doi.org/10.1103/PhysRevE.76.011106>

Tierney, L., & Kadane, J. B. (1986). Accurate approximations for
posterior moments and marginal densities. *Journal of the American
Statistical Association, 81*(393), 82–86.

Tikka, S., López-Pernas, S., & Saqr, M. (2025). tna: An R package for
transition network analysis. *Applied Psychological Measurement, 49*(6),
326–328. <https://doi.org/10.1177/01466216251348840>
