# Decompose the entropy rate into a network of transitions

`entropy_network()` splits a Markov chain's entropy rate into one term
per transition and returns those terms as a network. The entropy rate
`h(P) = -sum_ij(pi_i * P_ij * log_b(P_ij))` (see
[`transition_entropy()`](https://pak.dynasite.org/Nestimate/reference/transition_entropy.md);
Krejtz et al., 2015, 2025) is a sum over transitions, so each directed
edge from state `i` to state `j` carries the exact term
`pi_i * P_ij * log_b(1 / P_ij)` of the chain-level uncertainty. The
function estimates no new quantity; instead, it places the terms of the
entropy-rate equation on the transition graph so you can see where
uncertainty sits in the process.

Two alternative edge weights are available: each transition's surprisal
and its contribution to the entropy production rate (irreversibility).
Under the default weight, a heavy edge is a transition that is both
frequent and unpredictable; under `"surprisal"`, a heavy edge is a rare
one, a transition seldom taken from its state, however often that state
is visited. Because the weights come from a single estimated transition
matrix, an edge supported by few observations can appear heavy by
chance. Use
[`entropy_bayes()`](https://pak.dynasite.org/Nestimate/reference/entropy_bayes.md)
for credible intervals on each contribution and to keep only edges that
credibly hold a share of the entropy rate.

## Usage

``` r
entropy_network(
  x,
  base = 2,
  weight = c("contribution", "surprisal", "production"),
  scaling = c("none", "share", "chance"),
  normalize = TRUE
)
```

## Arguments

- x:

  Supplies the chain to decompose. It accepts a network object with
  non-negative transition weights, a `tna` model, a numeric transition
  matrix, or wide sequence data (a data frame or a character or logical
  matrix with one row per sequence). A data frame or matrix is converted
  into a relative transition network; a data frame must hold a numbered
  run of positions (`T1`, `T2`, ...), and its other columns are set
  aside with a message. For a frame without such a run, build the
  network first with
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
  (`state_cols` or `action`). Association networks (`cor`, `pcor`,
  `glasso`, `ising`, `mgm`) and matrices with negative entries are
  rejected, and group network objects are not accepted.

- base:

  Sets the logarithm base and therefore the measurement unit of the
  entropy quantities. The default is `2` (bits); `exp(1)` gives nats and
  `10` gives hartleys. Any finite number greater than `1` is accepted.

- weight:

  Chooses what each edge's weight measures. The default is
  `"contribution"`, which computes `pi_i * P_ij * log_b(1 / P_ij)` so
  edge weights sum to `h(P)` and highlight transitions that are both
  frequent and unpredictable.

  - `"contribution"`: Computes `pi_i * P_ij * log_b(1 / P_ij)`, the
    additive share of the entropy rate.

  - `"surprisal"`: Computes `log_b(1 / P_ij)`, the information content
    of observing the transition without weighting by frequency; low
    values mark expected transitions.

  - `"production"`: Computes `F_ij * log_b(F_ij / F_ji)` with
    `F_ij = pi_i * P_ij`, measuring each edge's contribution to the
    entropy production rate (irreversibility). It is positive on the
    dominant direction of a pair and negative on the reverse, and the
    two sum to `(F_ij - F_ji) * log_b(F_ij / F_ji) >= 0`. One-way pairs
    have infinite production and receive weight `0`; their count is
    stored in the network parameters. The sum over included pairs gives
    the production rate, which is `0` for a reversible chain (detailed
    balance), though a total of `0` after omitting one-way pairs does
    not show reversibility, because such pairs mean that the chain is
    not reversible.

- scaling:

  Controls how edge weights are expressed. The default is `"none"`,
  which leaves weights in the units set by `base`.

  - `"none"`: Keeps weights in `base` units.

  - `"share"`: Allowed only with `weight = "contribution"`; expresses
    each edge as a percentage of the entropy rate so weights sum to
    `100` and compare across networks regardless of state count or
    `base`.

  - `"chance"`: Allowed only with `weight = "surprisal"`; divides by
    `log_b(n)` for `n` states so `1` marks chance level, values below
    `1` mark expected transitions, and values above `1` mark transitions
    rarer than chance.

- normalize:

  Controls whether rows that do not sum to `1` are divided by their row
  sums. The default is `TRUE`, which rescales non-unit rows (such as
  frequency networks or count matrices) and warns; `FALSE` rejects them.
  A state with no outgoing transitions (a row summing to `0`) is
  rejected under either setting.

## Value

Returns a network object with method `"entropy"` whose edge weights hold
the selected entropy quantities. Printing it gives an overview,
[`summary()`](https://rdrr.io/r/base/summary.html) (see
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md))
reports network metrics,
[`extract_edges()`](https://pak.dynasite.org/Nestimate/reference/extract_edges.md)
returns one row per edge, and
[`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
draws it. When `x` is a network or sequence data, the returned object
keeps the source network's initial probabilities, metadata, node groups,
and node coordinates so it plots with the same styling and layout. When
`x` is a network made by the `cograph` package, conversion to a network
object keeps nodes, data, metadata, node groups, and parameters, while
dropping other fields such as initial probabilities.

Stored parameters include:

- `base`: The logarithm base used.

- `weight`: The selected edge-weight definition.

- `scaling`: The selected scaling rule.

- `entropy_rate`: The chain's entropy rate, regardless of `weight`.

- `stationary`: The stationary distribution vector.

- `production_rate`: Included when `weight = "production"`, equal to the
  sum of the edge weights.

- `n_oneway_pairs`: Included when `weight = "production"`, counting
  directed pairs with flow in only one direction.

The object also declares a plotting contract in `meta$splot` (honoured
by `cograph` version `2.4.4` or later). It turns off minimum-weight
pruning, formats edge labels to `2` decimal places (`1` for `"share"`),
uses vermilion edges for non-production weights, draws node rings from
the stationary distribution, and requests `tna` styling rather than
psychometric styling. Production weights keep signed positive and
negative edge colours. For `weight = "surprisal"` and
`scaling = "chance"`, edges are drawn and sized by transition
probabilities, with transitions more likely than chance in blues (darker
for higher probability) and transitions at or below chance as dashed
grey. Calling `cograph::splot(ent)` without extra arguments uses this
contract, and explicit arguments override it.

## Details

An impossible transition (`P_ij = 0`) receives weight `0` under every
option (using `0 * log(0) = 0`), so no new edges appear beyond the
transition network. Self-loops remain in the network like other edges
and always have production weight `0`. A deterministic transition
(`P_ij = 1`) receives contribution and surprisal `0` because an
inevitable outcome carries no information.

## References

Cover, T.M. & Thomas, J.A. (2006). *Elements of Information Theory*, 2nd
ed., chapter 4. Wiley.

Krejtz, K., Duchowski, A., Szmidt, T., Krejtz, I., Gonzalez Perilli, F.,
Pires, A., Vilaro, A., & Villalobos, N. (2015). Gaze transition entropy.
*ACM Transactions on Applied Perception*, 13(1), 4:1-4:20.
[doi:10.1145/2834121](https://doi.org/10.1145/2834121)

Krejtz, K., Hughes, C.J., Stasiak, I., Duchowski, A., & Krejtz, I.
(2025). Real-time mobile transition matrix entropy based on eye and head
movements. *Proceedings of ETRA '25*.
[doi:10.1145/3715669.3723128](https://doi.org/10.1145/3715669.3723128)

## See also

`transition_entropy` for the chain- and state-level summary,
`entropy_bayes` for credible intervals on the decomposition,
`build_network`.

## Examples

``` r
net <- build_network(group_regulation_long,
                     method = "relative",
                     actor = "Actor", action = "Action", time = "Time")
ent <- entropy_network(net)
ent
#> Network (method: entropy) [directed]
#>   Weights: [0.002, 0.132]  |  mean: 0.031
#> 
#>   Strongest edges (10 of 78):
#>    from      to         weight
#>    consensus plan       0.132 
#>    plan      plan       0.130 
#>    plan      consensus  0.127 
#>    consensus discuss    0.113 
#>    consensus coregulate 0.113 
#>    plan      emotion    0.100 
#>    discuss   consensus  0.080 
#>    consensus consensus  0.074 
#>    discuss   discuss    0.070 
#>    plan      monitor    0.069  
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix;
#>   extract_initial_probs() the initial probabilities.
# \donttest{
if (requireNamespace("cograph", quietly = TRUE)) {
  cograph::splot(ent)
}

# }
```
