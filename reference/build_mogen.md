# Fit a multi-order generative model to sequences

`build_mogen()` fits Markov chains of every order from `0` to
`max_order` to a set of sequences and selects the order that best
balances fit against parameter count, by AIC, BIC, or likelihood-ratio
tests. It is the multi-order model of Scholtes (2017). Order `0` is the
marginal distribution of the states. At order `k`, the chain is a De
Bruijn graph: each node is a `k`-tuple of consecutive observed states,
and each edge joins two tuples that overlap in `k - 1` states to form an
observed path of `k + 1` states.

The selected order tells you how many earlier states the next state
depends on, as far as the sample supports. Because parameter counts grow
quickly with order, short or small samples favour low orders, and AIC
and BIC can disagree. Before interpreting a higher-order transition,
inspect context counts with
[`mogen_transitions()`](https://pak.dynasite.org/Nestimate/reference/mogen_transitions.md),
test the order against a permutation null with
[`markov_order_test()`](https://pak.dynasite.org/Nestimate/reference/markov_order_test.md),
and check which contexts carry extra information with
[`path_dependence()`](https://pak.dynasite.org/Nestimate/reference/path_dependence.md).

## Usage

``` r
build_mogen(
  data,
  max_order = 5L,
  criterion = c("aic", "bic", "lrt"),
  lrt_alpha = 0.01,
  dof = c("paths", "observed")
)

# S3 method for class 'net_mogen'
print(x, ...)

# S3 method for class 'net_mogen'
summary(object, ...)

# S3 method for class 'net_mogen'
plot(x, type = c("ic", "likelihood"), ...)
```

## Arguments

- data:

  Sequence input for the model. It accepts a data frame with one row per
  trajectory and one column per time point, a character matrix with the
  same layout, a list of state vectors, a `tna` model (its integer
  states are decoded to their labels), or a network built from sequences
  (its states are read as stored). Data frames must use numbered
  position columns (`T1`, `T2`, ...), and one-hot, association, group,
  or binary 0/1 inputs are rejected. A missing value ends a run of
  observed states and starts a new trajectory, trajectories shorter than
  two states are dropped (with none left, the function stops), and empty
  strings are rejected rather than treated as missing.

- max_order:

  Highest Markov order to fit, passed as a whole number of at least `1`;
  a value such as `2.7` is an error. The default is `5`. Values at or
  above the longest trajectory length are lowered to that length minus
  `1` with a message.

- criterion:

  Rule for picking the optimal order. The default `"aic"` and `"bic"`
  choose the lowest score, while `"lrt"` uses sequential
  likelihood-ratio tests and always selects an order of at least `1`.

- lrt_alpha:

  Significance threshold for sequential likelihood-ratio tests, strictly
  between `0` and `1`. The default is `0.01`. It affects selection only
  when `criterion = "lrt"`, although p-values are computed under every
  criterion.

- dof:

  Rule for counting free transition probabilities in each layer: for
  each context, the number of possible next states minus one. The
  default `"paths"` counts next states allowed by the observed
  first-order transitions after every `k`-state context those
  transitions allow, as Scholtes (2017, Eq. 7) and pathpy do, whereas
  `"observed"` counts only next states seen after each observed context
  (the rule before Nestimate 0.9.28). The observed count can fall as the
  order rises, and it under-penalises high orders on sparse data. Order
  `0` always has `states - 1` degrees of freedom, and three states that
  can each be followed by all three, itself included, have
  `3 * (3 - 1) = 6` at order `1`.

- x:

  Fitted model object passed to
  [`print()`](https://rdrr.io/r/base/print.html) or
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- ...:

  Extra arguments passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html) in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html); ignored by
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html).

- object:

  Fitted model object passed to
  [`summary()`](https://rdrr.io/r/base/summary.html).

- type:

  Plot mode for
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). `"ic"`
  (default) plots AIC and BIC across orders, and `"likelihood"` plots
  log-likelihood across orders, with a dashed line at the selected
  order.

## Value

A fitted model object whose
[`print()`](https://rdrr.io/r/base/print.html) output shows the selected
order and the AIC and BIC of every order, with each minimum starred.
[`summary()`](https://rdrr.io/r/base/summary.html) prints states and
selection details and visibly returns a data frame with one row per
order and columns `order`, `layer_dof`, `cum_dof`, `loglik`, `aic`,
`bic`, `best` (`"AIC"`, `"BIC"`, or `"AIC+BIC"` on the order each
criterion picks), and `selected` (`"<--"` on the chosen order).
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
[`print()`](https://rdrr.io/r/base/print.html) return their input
invisibly, while
[`mogen_transitions()`](https://pak.dynasite.org/Nestimate/reference/mogen_transitions.md)
and
[`pathways()`](https://pak.dynasite.org/Nestimate/reference/pathways.md)
extract per-path transitions and string paths.

- `optimal_order`: Selected Markov order.

- `criterion`: Selection criterion used.

- `orders`: Fitted orders from `0` to `max_order` after any capping.

- `aic`: Named numeric vector of AIC values by order.

- `bic`: Named numeric vector of BIC values by order.

- `log_likelihood`: Named numeric vector of log-likelihoods by order.

- `dof`: Named numeric vector of cumulative degrees of freedom by order.

- `layer_dof`: Named numeric vector of per-layer degrees of freedom.

- `dof_method`: Degrees-of-freedom rule used (`"paths"` or
  `"observed"`).

- `lrt_p`: Named numeric vector of likelihood-ratio p-values (`NA` for
  orders `0` and `1`).

- `transition_matrices`: List of row-stochastic transition matrices (a
  context never followed by another state keeps a zero row), with the
  order-`0` marginal vector first.

- `count_matrices`: List of count matrices matching
  `transition_matrices`, with order-`0` state counts first.

- `states`: Distinct first-order state labels.

- `n_paths`: Number of trajectories fitted.

- `n_observations`: Total number of state observations across
  trajectories.

- `weights`: Transition matrix of the selected order as a weight matrix
  (zeros for order `0`), using internal tuple keys rather than arrows.

- `nodes`: Node data frame (`id`, `label`, `name`) for the selected
  order, with tuple labels joined by `"\x01"` at order `1` and above.

- `edges`: Edge data frame with integer `from` and `to` indices and
  numeric `weight`.

- `directed`: Logical flag that is always `TRUE`.

- `n_nodes`: Number of nodes in the selected-order graph.

- `n_edges`: Number of edges in the selected-order graph.

- `meta`: Metadata list for the graph object.

- `node_groups`: Always `NULL`.

## Details

### Likelihood and order selection

For an order-`k` model, the log-likelihood scores each trajectory's
first state from the marginal distribution. State `j` is scored from
order `j - 1` while `j <= k`, and later states are scored from order
`k`.

The likelihood-ratio test compares order `k` against order `k - 1` by
referring twice the gain in log-likelihood to a chi-square distribution
with the degrees of freedom of the order-`k` layer. Testing starts from
order `1` as the null because a first-order model restricted to observed
transitions does not nest order `0` (Scholtes 2017; pathpy 2). P-values
are therefore `NA` for orders `0` and `1`, and also when the statistic
or degrees of freedom are not positive.

Under `criterion = "lrt"`, the selected order is the largest `k >= 2`
that rejects at `lrt_alpha`, or `1` if none does; only AIC and BIC can
pick order `0`. All p-values are retained so non-monotone test runs
remain visible.

### Model scope

This implementation follows the `MultiOrderModel` formulation in pathpy
2 rather than the multi-order model of Gote et al. (2023), which adds
start and end states and selects only by AIC. The function name is
retained for compatibility.

## References

Scholtes, I. (2017). When is a Network a Network? Multi-Order Graphical
Model Selection in Pathways and Temporal Networks. *KDD 2017*.

Gote, C., Casiraghi, G., Schweitzer, F., & Scholtes, I. (2023).
Predicting variable-length paths in networked systems using multi-order
generative models. *Applied Network Science*, 8, 68.

## See also

[`mogen_transitions()`](https://pak.dynasite.org/Nestimate/reference/mogen_transitions.md),
[`pathways()`](https://pak.dynasite.org/Nestimate/reference/pathways.md),
[`markov_order_test()`](https://pak.dynasite.org/Nestimate/reference/markov_order_test.md),
[`path_dependence()`](https://pak.dynasite.org/Nestimate/reference/path_dependence.md)

## Examples

``` r
seqs <- list(c("A","B","C","D"), c("A","B","C","A"), c("B","C","D","A"))
mg <- build_mogen(seqs, max_order = 2)

# \donttest{
trajs <- list(c("A","B","C","D"), c("A","B","D","C"),
              c("B","C","D","A"), c("C","D","A","B"))
m <- build_mogen(trajs, max_order = 3)
print(m)
#> Multi-Order Generative Model (MOGen)
#>   Optimal order:  1 (by aic)
#>   Orders tested:  0 to 3
#>   States:         4
#>   Paths:          4 (16 observations)
#>   AIC:            50.4 | 28.7* | 30.7 | 38.7
#>   BIC:            52.7 | 32.6* | 36.9 | 47.9
#>   (* = minimum;  AIC and BIC agree on order 1)
plot(m)

# }
```
