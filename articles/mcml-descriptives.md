# Plotting MCML descriptives

A network with many states is easier to read when related states are
grouped. A multi-cluster multi-level (MCML) model does this at two
levels: one network per cluster, with the transitions among its own
states, and a macro network, with the transitions between clusters. This
article describes such a model with three plots of Nestimate (Saqr,
López-Pernas, & Misiejuk, 2026): state frequencies, mosaics of
transitions, and the sequences over time.

## Data

`group_regulation_long` holds 27,533 regulation actions of 2,000
students. The clusters are a named list of the states that belong
together.

``` r

library(Nestimate)
clusters <- list(
  Cognitive  = c("discuss", "synthesis", "consensus", "cohesion"),
  Regulation = c("plan", "monitor", "adapt", "coregulate"),
  Affective  = "emotion"
)

fit <- build_mcml(group_regulation_long, clusters = clusters,
                  actor = "Actor", action = "Action", time = "Time")
fit
```

    MCML Network
    ============
    Type: tna  | Method: sum 
    Nodes: 9  | Clusters: 3 
    Transitions: 25533 
      Macro: 15246  | Per-cluster: 10287 

    Clusters:
      Affective (1): emotion
      Cognitive (4): discuss, synthesis, consensus, cohesion
      Regulation (4): plan, monitor, adapt, coregulate

    Macro (cluster-level) weights:
               Affective Cognitive Regulation
    Affective     0.0768    0.7504     0.1727
    Cognitive     0.0887    0.4751     0.4362
    Regulation    0.1424    0.4534     0.4042

Of the 25,533 transitions, 10,287 are between two states of the same
cluster and make up the cluster networks. The other 15,246 go from one
cluster to another.

## What is each cluster made of?

``` r

plot(plot_state_frequencies(fit, style = "stacked"))
```

![](mcml-descriptives_files/figure-html/stacked-1.png)

Half of the Cognitive actions are `consensus` (49.9%), and `plan` makes
up 61.2% of Regulation. Affective has one state. The shares are within
clusters: overall the two states are almost equally frequent (6,797 and
6,623 actions).
[`state_distribution()`](https://pak.dynasite.org/Nestimate/reference/state_distribution.md)
returns the numbers:

``` r

state_distribution(fit)
```

           group      state count proportion
    1  Affective    emotion  3075 1.00000000
    2  Cognitive  consensus  6797 0.49860622
    3  Cognitive    discuss  4267 0.31301350
    4  Cognitive   cohesion  1839 0.13490317
    5  Cognitive  synthesis   729 0.05347711
    6 Regulation       plan  6623 0.61176797
    7 Regulation coregulate  2133 0.19702568
    8 Regulation    monitor  1516 0.14003325
    9 Regulation      adapt   554 0.05117310

`style = "bars"` gives each state its own bar, and
`style = "marimekko"`, the default for an MCML, draws the shares as
areas.

## How do the states of a cluster follow one another?

A mosaic compares the observed transitions with those expected if the
next state did not depend on the current one. The columns are the states
moved to, and the tiles within a column are the states they came from.
Blue transitions occur more often than expected and red ones less often.

``` r

mosaic_plot(fit, level = "clusters", seed = 1)
```

![](mcml-descriptives_files/figure-html/mosaic-clusters-1.png)

In the Cognitive cluster, three transitions stand out: from `consensus`
to `discuss`, from `cohesion` to `consensus`, and from `discuss` to
`synthesis`. A consensus tends to reopen the discussion and not to be
followed by another consensus, which is red. Affective has a single
state and therefore no mosaic.

## How do students move between clusters?

``` r

mosaic_plot(fit, level = "macro", seed = 1)
```

![](mcml-descriptives_files/figure-html/mosaic-macro-1.png)

The strongest cell is from Affective to Cognitive: 75% of the actions
after an emotion are cognitive. Emotion follows Regulation more often
than expected, and Regulation follows emotion less often. Cognitive and
Affective actions are followed by their own cluster less often than
expected. Students alternate between clusters more than they stay in
one.

## How do the clusters unfold over time?

``` r

sequence_plot(fit, type = "distribution", trim = 0.95)
```

![](mcml-descriptives_files/figure-html/sequence-distribution-1.png)

The top channel shows the share of students in each cluster at each
step. Each channel below shows the states of one cluster in full colour
and the other clusters faded. The grey area is the sequences that have
ended: of 2,000 students, 1,328 have a tenth action and 497 a
twenty-first.

`trim` removes the steps at which few students are left. With
`trim = 0.95` the plot keeps the busiest steps that together hold 95% of
the actions, here the first 21 of 26.

Among the students still active, the mix of clusters hardly changes: at
every step shown, Cognitive actions make up 47% to 52%, Regulation 37%
to 42% and emotion 9% to 15%, the 15% at the first step.
`type = "index"` draws one row per student instead of shares.

## When to use which

| Question | Function |
|----|----|
| What does each cluster contain? | [`plot_state_frequencies()`](https://pak.dynasite.org/Nestimate/reference/plot_state_frequencies.md), [`state_distribution()`](https://pak.dynasite.org/Nestimate/reference/state_distribution.md) |
| Which transitions within a cluster are more frequent than expected? | `mosaic_plot(level = "clusters")` |
| How do the clusters follow one another? | `mosaic_plot(level = "macro")` |
| When is each cluster active? | [`sequence_plot()`](https://pak.dynasite.org/Nestimate/reference/sequence_plot.md) |

## References

Saqr, M., López-Pernas, S., & Misiejuk, K. (2026). Nestimate: An R
package for dynamic, probabilistic, and high order network analysis.
*Applied Psychological Measurement*.
<https://doi.org/10.1177/01466216261472019>
