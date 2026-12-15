# Centrality analysis with Nestimate

Which states does a process lead to, and which connect the others?
[`net_centrality()`](https://pak.dynasite.org/Nestimate/reference/net_centrality.md)
in Nestimate (Saqr, López-Pernas, & Misiejuk, 2026) scores each state of
a network on up to nine measures, and
[`net_edge_betweenness()`](https://pak.dynasite.org/Nestimate/reference/net_edge_betweenness.md)
scores the transitions.

## Data

`group_regulation_long` holds 27,533 regulation actions of 2,000
students who work in groups. Each row is one action (`Action`) of one
student (`Actor`) at one time (`Time`), and `Achiever` is the student’s
achievement level.

``` r

library(Nestimate)
net <- build_network(group_regulation_long, method = "relative",
                     actor = "Actor", action = "Action", time = "Time")
```

The network has nine states. An edge is the probability that one action
follows another.

## Which states are central?

``` r

cent <- net_centrality(net)
cent
```

     state      InStrength Betweenness Diffusion
     adapt      0.34        1          1.00     
     cohesion   0.81        0          0.82     
     consensus  2.67       30          0.56     
     coregulate 0.57        0          0.79     
     discuss    1.19       16          0.54     
     emotion    0.89        5          0.75     
     monitor    0.35        0          0.80     
     plan       1.19        9          0.00     
     synthesis  0.19        7          1.00     

The three default measures answer different questions.

- **In-strength** sums the probabilities of moving into a state from the
  others.
- **Betweenness** counts the shortest paths between other states that
  pass through a state (Freeman, 1978). A more probable transition is a
  shorter step (Opsahl et al., 2010).
- **Diffusion** sums the walks that start at a state (Banerjee et al.,
  2013), rescaled so that the lowest state is 0 and the highest is 1.

Staying in a state is left out of all measures; `loops = TRUE` includes
it.

`consensus` is the centre of this process. Its in-strength is 2.67, more
than twice that of the next states, `plan` and `discuss` (1.19 each),
and 30 of the 56 paths between other states pass through it. Diffusion
ranks the states roughly in reverse: `adapt` and `synthesis` are highest
and `plan` is lowest. The 0 of `plan` is the bottom of the scale, not an
absence of outgoing transitions.

## Do the measures agree?

`measures = "all"` computes all nine, and the heatmap shows them
together.

``` r

cent_all <- net_centrality(net, measures = "all")
plot(cent_all, type = "heatmap")
```

![](centrality_files/figure-html/heatmap-1.png)

The colour is scaled within each measure and the number is the value
itself. `consensus` leads on in-strength, incoming closeness, closeness
and both betweenness measures, and is lowest on clustering. `adapt` and
`synthesis` show the opposite profile: high out-strength, outgoing
closeness and diffusion, and little coming in. They are rare states that
are left at once.

In a transition network the out-strength carries little information. The
outgoing probabilities of a state sum to 1, so without loops it is 1
minus the probability of staying. `plan` is lowest (0.63) because
students repeat it most.

`type = "bar"` ranks the states within each measure:

``` r

plot(cent, type = "bar")
```

![](centrality_files/figure-html/bar-1.png)

## Do groups differ?

With `group`, one network is estimated per group and each is scored.

``` r

by_achiever <- build_network(group_regulation_long, method = "relative",
                             actor = "Actor", action = "Action",
                             time = "Time", group = "Achiever")
cent_groups <- net_centrality(by_achiever)
plot(cent_groups, type = "bar")
```

![](centrality_files/figure-html/groups-1.png)

The `"delta"` view draws the second group minus the first, here Low
minus High:

``` r

plot(cent_groups, type = "delta", labels = TRUE)
```

![](centrality_files/figure-html/delta-1.png)

`consensus` is the most central state in both groups, and more so among
high achievers: their in-strength is 2.95 against 2.42, and 30 paths
against 25 pass through it. `synthesis` lies on seven paths of the high
achievers and on none of the low achievers. `adapt` and `coregulate`
receive more from the other states among low achievers.

These are differences between two estimated networks.
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
with `measures` tests them; see [Comparing networks with
compare_networks()](https://pak.dynasite.org/Nestimate/articles/compare-networks.md).

## Which transitions link the others?

Betweenness can be computed for transitions as well (Girvan & Newman,
2002).
[`net_edge_betweenness()`](https://pak.dynasite.org/Nestimate/reference/net_edge_betweenness.md)
returns the network with each weight replaced by the number of shortest
paths that use that transition.

``` r

between <- net_edge_betweenness(net)
plot(between, top_n = 10)
```

![](centrality_files/figure-html/edges-1.png)

Three transitions carry 15 of the 72 paths each: `consensus` to
`discuss`, `consensus` to `plan`, and `discuss` to `synthesis`. The last
is the way into `synthesis`: it has a low in-strength, but the paths to
it run through `discuss`.

The result is a network and can be drawn as one with cograph:

``` r

cograph::splot(between, label_size = 0.8)
```

![](centrality_files/figure-html/draw-1.png)

## Before reporting

A ranking built on a few weak edges changes from sample to sample.
[`centrality_stability()`](https://pak.dynasite.org/Nestimate/reference/centrality_stability.md)
drops increasing shares of the sequences and checks whether the order of
the states holds; see [Model Assessment for Transition
Networks](https://pak.dynasite.org/Nestimate/articles/tutorial_model_assessment.md).

## When to use which

| Question | Function |
|----|----|
| Which states does the process lead to? | [`net_centrality()`](https://pak.dynasite.org/Nestimate/reference/net_centrality.md), `InStrength` |
| Which states connect the others? | [`net_centrality()`](https://pak.dynasite.org/Nestimate/reference/net_centrality.md), `Betweenness` |
| Do the measures agree on a state? | `plot(type = "heatmap")` |
| Where do two groups differ? | `plot(type = "delta")`, then `permutation(measures = )` |
| Which transitions connect the states? | [`net_edge_betweenness()`](https://pak.dynasite.org/Nestimate/reference/net_edge_betweenness.md) |
| Is the ranking stable? | [`centrality_stability()`](https://pak.dynasite.org/Nestimate/reference/centrality_stability.md) |

## References

Banerjee, A., Chandrasekhar, A. G., Duflo, E., & Jackson, M. O. (2013).
The diffusion of microfinance. *Science*, 341(6144), 1236498.
<https://doi.org/10.1126/science.1236498>

Freeman, L. C. (1978). Centrality in social networks: Conceptual
clarification. *Social Networks*, 1(3), 215–239.
<https://doi.org/10.1016/0378-8733(78)90021-7>

Girvan, M., & Newman, M. E. J. (2002). Community structure in social and
biological networks. *Proceedings of the National Academy of Sciences*,
99(12), 7821–7826. <https://doi.org/10.1073/pnas.122653799>

Opsahl, T., Agneessens, F., & Skvoretz, J. (2010). Node centrality in
weighted networks: Generalizing degree and shortest paths. *Social
Networks*, 32(3), 245–251.
<https://doi.org/10.1016/j.socnet.2010.03.006>

Saqr, M., López-Pernas, S., & Misiejuk, K. (2026). Nestimate: An R
package for dynamic, probabilistic, and high order network analysis.
*Applied Psychological Measurement*.
<https://doi.org/10.1177/01466216261472019>
