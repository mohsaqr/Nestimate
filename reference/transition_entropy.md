# Compute the transition entropy of a Markov chain

`transition_entropy()` measures how uncertain the next step of a Markov
chain is. It reports three levels: the branching entropy of each state
(how evenly its outgoing transitions spread), the entropy of the
stationary distribution, and the chain's entropy rate (the average
uncertainty per step).

The function accepts a transition network, a `tna` model, a transition
matrix, or wide sequence data. A grouped network returns one result per
group. The entropy rate is
`h(P) = -sum_i pi_i * sum_j P_{ij} * log_b(P_{ij})`, where `pi` is the
stationary distribution (Cover & Thomas, 2006, ch. 4). Behavioural
research introduced this measure as gaze transition entropy (Krejtz et
al., 2015) and later tracked it in real time as mobile transition matrix
entropy (Krejtz et al., 2025). Normalised values divide by `log_b(n)`,
the entropy of uniform branching among `n` states, matching the
scale-free measures in those studies.

An entropy rate near `0` means the current state almost fixes the next
one. A value near `log_b(n)` (normalised `1`) means every next state is
about equally likely. Redundancy, `H(pi) - h(P)`, measures the
uncertainty that knowing the current state removes; it is `0` when
successive states are independent. All outputs are point estimates from
one transition matrix. For credible intervals, use
[`entropy_bayes()`](https://pak.dynasite.org/Nestimate/reference/entropy_bayes.md).
For edge-level decomposition, use
[`entropy_network()`](https://pak.dynasite.org/Nestimate/reference/entropy_network.md).
For changes over time, use
[`entropy_trajectory()`](https://pak.dynasite.org/Nestimate/reference/entropy_trajectory.md).
A chain with more than one closed class has more than one stationary
distribution; check classes with
[`chain_structure()`](https://pak.dynasite.org/Nestimate/reference/chain_structure.md).

## Usage

``` r
transition_entropy(x, base = 2, normalize = TRUE)

# S3 method for class 'net_transition_entropy'
print(x, digits = 3, ...)

# S3 method for class 'net_transition_entropy_group'
print(x, ...)

# S3 method for class 'net_transition_entropy_group'
summary(object, table = c("states", "chain"), ...)

# S3 method for class 'net_transition_entropy_group'
plot(x, title = "Transition Entropy", fill = "#0072B2", ...)

# S3 method for class 'net_transition_entropy'
summary(object, table = c("states", "chain"), ...)

# S3 method for class 'net_transition_entropy'
plot(x, title = "Transition Entropy", fill = "#0072B2", ...)
```

## Arguments

- x:

  Supply the chain to `transition_entropy()` as a transition network or
  a cograph network with non-negative weights, a `tna` model, a numeric
  transition matrix, or wide sequence data (a data frame or character
  matrix with one row per sequence and numbered position columns `T1`,
  `T2`, ...). For wide sequence data, a relative transition network is
  built and other columns are set aside with a message; if the data have
  no such numbered run, build the network first with
  `build_network(state_cols = )` or `build_network(action = )`. A
  grouped network or a `group_tna` model returns one result per group.
  Association networks (`cor`, `pcor`, `glasso`, `ising`, `mgm`) and
  matrices with negative entries are rejected. For
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), pass a
  `transition_entropy()` result, and for
  [`print()`](https://rdrr.io/r/base/print.html) you may also pass a
  grouped result.

- base:

  Sets the logarithm base and measurement unit. The default is `2`
  (bits); `exp(1)` gives nats and `10` gives hartleys. Any finite number
  greater than `1` is accepted.

- normalize:

  Controls whether rows that do not sum to `1` (such as frequency
  networks or count matrices) are divided by their row sums. The default
  is `TRUE`, which rescales rows with a warning; setting `FALSE` rejects
  unnormalised rows. A row summing to `0` is rejected either way.

- digits:

  Sets the number of decimal places shown by
  [`print()`](https://rdrr.io/r/base/print.html) for raw values. The
  default is `3`. Normalised values are always printed with three
  decimal places. The print of a grouped result ignores `digits` and
  shows the entropy rates with four.

- ...:

  Additional arguments passed to
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html), or
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) are ignored.

- object:

  Supply a `transition_entropy()` result to
  [`summary()`](https://rdrr.io/r/base/summary.html).

- table:

  Chooses which table [`summary()`](https://rdrr.io/r/base/summary.html)
  returns. The default is `"states"` for the per-state table, or
  `"chain"` for chain-level quantities.

- title:

  Sets the title of the plot drawn by
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). The default
  is `"Transition Entropy"`.

- fill:

  Sets the bar fill colour in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). The default
  is `"#0072B2"` (Okabe-Ito blue).

## Value

`transition_entropy()` returns a result object for a single chain, or a
named list of results for a grouped input.
[`print()`](https://rdrr.io/r/base/print.html) prints the entropy rate,
stationary entropy, and redundancy (raw and normalised), or only the
entropy rate of each group for a grouped input, and returns its input
invisibly. [`summary()`](https://rdrr.io/r/base/summary.html) returns a
data frame:

- With `table = "states"` (ungrouped): one row per state, sorted by
  `contribution_pct` descending, with columns `state`, `stationary`,
  `row_entropy`, `row_entropy_norm`, `contribution`, and
  `contribution_pct` (summing to `100`, or `0` throughout when the
  entropy rate is `0`). The `contribution` is
  `stationary * row_entropy`, the additive share of the state in the
  entropy rate, in `base` units. The `contribution_pct` is the same
  share as a percentage of the entropy rate.

- With `table = "states"` (grouped): the same columns with `group`
  first.

- With `table = "chain"` (ungrouped): four rows (`entropy_rate h(P)`,
  `stationary H(pi)`, `redundancy H(pi)-h(P)`, and `ceiling log_b(n)`)
  with columns `quantity`, `raw`, `normalised`, and `unit`. The
  `normalised` value is the raw value divided by the ceiling. For
  `redundancy`, it is `redundancy_norm` instead; for the ceiling, it is
  `1`.

- With `table = "chain"` (grouped): one row per group with columns
  `group`, `n_states`, `entropy_rate`, `entropy_rate_norm`,
  `stationary_entropy`, `stationary_entropy_norm`, `redundancy`, and
  `unit`.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
`ggplot` bar chart of each state's branching entropy. Bar widths are
proportional to stationary probability, so the area of a bar is
proportional to the contribution of the state, with a dashed line at
`h(P)` and a dotted line at `log_b(n)`. Grouped inputs facet by group.

Object fields:

- `row_entropy`: Named numeric vector of per-state branching entropies
  `H(P_{i.}) = -sum_j P_{ij} * log_b(P_{ij})`.

- `row_entropy_norm`: `row_entropy` divided by `log_b(n)` in `[0, 1]`,
  or `0` for all states when `n = 1`.

- `stationary`: Named numeric vector giving the stationary distribution
  `pi`.

- `stationary_entropy`: `H(pi) = -sum_i pi_i * log_b(pi_i)`, the entropy
  of `pi` read as an independent draw at each step, and an upper bound
  on the entropy rate.

- `stationary_entropy_norm`: `stationary_entropy` divided by `log_b(n)`.

- `entropy_rate`: `h(P) = sum_i pi_i * row_entropy`, the per-step
  entropy rate.

- `entropy_rate_norm`: `entropy_rate` divided by `log_b(n)`.

- `redundancy`: `H(pi) - h(P)`, the entropy deficit from serial
  dependence. It is `0` for an independent chain, in which every row of
  `P` equals `pi`.

- `redundancy_norm`: `(H(pi) - h(P)) / H(pi)` when `H(pi) > 0`,
  otherwise `0` (not divided by `log_b(n)`). It is the share of the
  stationary entropy that first-order memory removes.

- `max_entropy`: The ceiling `log_b(n)`.

- `base`: The logarithm base used.

- `states`: Character vector of state names.

## Details

### Zero weights and stationarity

The convention `0 * log(0) = 0` is used, so an absorbing or
deterministic row has zero branching entropy. The chain does not need to
be irreducible. The stationary distribution `pi` is computed from the
eigenvector of the transposed matrix closest to eigenvalue `1`. When a
chain has more than one closed class, this yields one stationary
distribution among several. If any entry of `pi` is zero, a warning is
issued, those entries are set to machine epsilon, and `pi` is
renormalised before computing entropies.

### Memory and redundancy

The inequality `h(P) <= H(pi)` always holds, with equality if and only
if successive states are independent. The difference `H(pi) - h(P)` is
reported as `redundancy`, which reflects first-order serial dependence.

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

Shannon, C.E. (1948). A mathematical theory of communication. *Bell
System Technical Journal*, 27, 379-423.

## See also

`entropy_network` for the edge-level decomposition, `entropy_trajectory`
for the sliding-window version, `entropy_bayes` for credible intervals;
`markov_stability`, `passage_time`, `markov_order_test`,
`chain_structure`

## Examples

``` r
net <- build_network(as.data.frame(trajectories), method = "relative")
te  <- transition_entropy(net)
print(te)
#> Transition Entropy (3 states, bits; ceiling = 1.585)
#> 
#>                           raw            normalised
#>   Entropy rate    h(P)  = 1.247 bits    0.787
#>   Stationary    H(pi)  = 1.501 bits    0.947
#>   Redundancy   H(pi)-h = 0.255 bits    0.170
#> 
#> Normalised: h(P) and H(pi) are raw / log_2(n_states) (0 = deterministic, 1 = uniform);
#>   redundancy is the relative redundancy (H(pi) - h(P)) / H(pi), not raw / log_2(n_states).
summary(te)
#>        state stationary row_entropy row_entropy_norm contribution
#> 1    Average  0.4431398    1.354486        0.8545857    0.6002268
#> 2     Active  0.3719025    1.040453        0.6564530    0.3869472
#> 3 Disengaged  0.1849577    1.403267        0.8853628    0.2595450
#>   contribution_pct
#> 1         48.14451
#> 2         31.03724
#> 3         20.81825
plot(te)

```
