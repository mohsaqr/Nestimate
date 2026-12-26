# Compute the mean first passage times of a Markov chain

`passage_time()` computes the mean first passage times of a Markov chain
and returns the stationary distribution alongside them. In the output
matrix, the entry in row `i` and column `j` is the expected number of
steps a chain that starts in state `i` takes to reach state `j` for the
first time. A diagonal entry is the mean recurrence time, which is the
expected number of steps to return to state `i`. On an irreducible
chain, that return time equals `1 / pi_i`.

The function reads a transition network, a `tna` model, a transition
matrix, or wide sequences. For a grouped network, it analyses one
network at a time. The times describe the estimated chain, where any
transition that never appeared in the data counts as impossible.

In an irreducible chain, every state can reach every other state and
every time is finite. In any other chain, a time into a state that is
not reached with certainty is `Inf`, so check the structure with
[`chain_structure()`](https://pak.dynasite.org/Nestimate/reference/chain_structure.md)
first.
[`markov_stability()`](https://pak.dynasite.org/Nestimate/reference/markov_stability.md)
condenses the matrix into per-state summaries next to each state's
persistence and sojourn time.

## Usage

``` r
passage_time(x, states = NULL, normalize = TRUE)

# S3 method for class 'net_mpt'
print(x, digits = 1, ...)

# S3 method for class 'net_mpt_group'
print(x, ...)

# S3 method for class 'net_mpt'
summary(object, table = c("states", "pairs"), ...)

# S3 method for class 'net_mpt_group'
summary(object, table = c("states", "pairs"), ...)

# S3 method for class 'net_mpt'
plot(
  x,
  log_scale = TRUE,
  digits = 1,
  title = "Mean First Passage Times",
  low = "#004d00",
  high = "#ccffcc",
  ...
)

# S3 method for class 'net_mpt_group'
plot(
  x,
  log_scale = TRUE,
  digits = 1,
  title = "Mean First Passage Times",
  low = "#004d00",
  high = "#ccffcc",
  ...
)
```

## Arguments

- x:

  Supplies the Markov chain or result to display. For `passage_time()`,
  it accepts a network object, a bare network object, or a `tna` model
  with non-negative transition weights, usually from `"relative"` or
  `"frequency"` estimation (a co-occurrence network is read as its
  random walk). It also accepts a non-negative numeric transition matrix
  (named `S1`, `S2`, and so on when unnamed) or a wide sequence data
  frame or character matrix, from which a `"relative"` network is
  estimated. A data frame must have its position columns named as a
  numbered run, as in
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md);
  build the network first for any other layout. A grouped network
  returns one result per group. Association networks (`cor`, `pcor`,
  `glasso`, `ising`, `mgm`) or negative weights stop with an error. For
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), `x` is a
  single-chain result or a grouped result.

- states:

  Selects which states to keep in the result, defaulting to `NULL` (all
  states). Passage times are computed on the full chain first and then
  subset, so paths through omitted states still count. Unknown state
  names stop with an error.

- normalize:

  Controls whether rows that do not sum to `1` are rescaled to sum to
  `1` with a warning, as for a `"frequency"` network. The default is
  `TRUE`. Setting `FALSE` stops with an error on such rows, and a state
  with no outgoing transitions (a zero row) stops with an error under
  either setting.

- digits:

  Sets the number of decimal places for the printed matrix in
  [`print()`](https://rdrr.io/r/base/print.html) and the tile labels in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), defaulting
  to `1`. The stationary distribution is always printed with `4` decimal
  places.

- ...:

  For grouped [`print()`](https://rdrr.io/r/base/print.html), passes
  extra arguments such as `digits` to
  [`print()`](https://rdrr.io/r/base/print.html) for each group's
  result. It is not used otherwise.

- object:

  Provides the result object to
  [`summary()`](https://rdrr.io/r/base/summary.html), either a
  single-chain result or a grouped result.

- table:

  Chooses which table [`summary()`](https://rdrr.io/r/base/summary.html)
  returns. The default is `"states"`, giving one row per state:

  - `state`

  - `return_time`

  - `stationary`

  - `mean_out`

  - `mean_in` The option `"pairs"` gives one row per ordered pair of
    states:

  - `from`

  - `to`

  - `passage_time` (the mean steps from `from` to first reach `to`, or
    the mean return time when `from` equals `to`)

- log_scale:

  Controls whether
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) colours tiles
  by the logarithm of the passage time so short and long times remain
  distinguishable. The default is `TRUE`, and the legend and tile labels
  still show steps.

- title:

  Sets the plot title in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), defaulting
  to `"Mean First Passage Times"`.

- low, high:

  Set the fill colours for the shortest and longest passage times in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). The defaults
  are `"#004d00"` (dark green) and `"#ccffcc"` (pale green).

## Value

For a single chain, the function returns an object holding:

- `matrix`: The `n` by `n` matrix of mean first passage times, with row
  `i` and column `j` giving the expected steps from `i` to `j` and the
  diagonal giving the mean recurrence time (`1 / pi_i` on an irreducible
  chain).

- `stationary`: The stationary distribution `pi` as a named numeric
  vector, which is `0` outside the closed class when there is one closed
  class and `NA` when there are several.

- `return_times`: The mean recurrence time of each state as a named
  numeric vector (the diagonal of `matrix`, equal to `1 / pi_i` on an
  irreducible chain and `Inf` for a transient state).

- `states`: The state names.

For a grouped network, the function returns a named list holding one
single-chain result per group.

[`print()`](https://rdrr.io/r/base/print.html) displays the passage-time
matrix and the stationary distribution, and returns its input invisibly.
[`summary()`](https://rdrr.io/r/base/summary.html) returns a data frame.
With `table = "states"`, it has one row per state with `return_time`,
`mean_out`, and `mean_in` rounded to `2` decimals and `stationary`
rounded to `4` decimals; `mean_out` is the unweighted mean of passage
times from the state to the other kept states, and `mean_in` is the
unweighted mean from the other kept states to the state, with either
becoming `Inf` if any included time is `Inf`. With `table = "pairs"`, it
has one row per ordered pair of states, including the diagonal, with
unrounded `passage_time`. For a grouped result,
[`summary()`](https://rdrr.io/r/base/summary.html) adds a leading
`group` column. [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
returns a `ggplot` heatmap with starting states in rows, target states
in columns, and `Inf` drawn as a grey tile labelled `Inf`; grouped
results place one panel per group on a shared colour scale.

## Details

### Irreducible chains and the fundamental matrix

An **irreducible** chain is one in which every state can reach every
other state, including periodic chains. On such a chain, passage times
follow the Kemeny-Snell fundamental matrix formula:

`M_ij = (Z_jj - Z_ij) / pi_j`, where `Z` is the inverse of `I - P + Pi`

Here `Pi_ij = pi_j`, and `pi` is the left eigenvector of `P` for
eigenvalue `1`, scaled to sum to `1`. The fundamental matrix exists for
every irreducible chain, periodic ones included.

### Reducible chains and hitting times

When a chain is not irreducible, for example when it has an absorbing
state or several closed classes, `pi` is zero on some states or is not
unique, so the formula above does not apply. Instead, the times are
expected hitting times. The time from `i` to `j` is `Inf` if a chain
starting in `i` may never reach `j`, and otherwise is the minimal
non-negative solution (Norris, 1997) of:

`m_i = 1 + sum of P_ik * m_k over all states k other than j`

Times into states outside a closed class are therefore `Inf` from inside
that class. Times into a closed class are finite from every state that
cannot avoid it. Diagonal entries are mean return times, which are `Inf`
for transient states. On an irreducible chain, both routes produce the
same matrix.

In Nestimate 1.0.9 and earlier, zero stationary probabilities were
raised to machine precision instead, producing times near `10^15` with a
warning, and chains with several closed classes stopped with an error.

## References

Kemeny, J.G. and Snell, J.L. (1976). *Finite Markov Chains*.
Springer-Verlag.

Norris, J. R. (1997). *Markov Chains*. Cambridge University Press.

## See also

`markov_stability`, `build_network`

## Examples

``` r
net <- build_network(as.data.frame(trajectories), method = "relative")
pt  <- passage_time(net)
print(pt)
#> Mean First Passage Times (3 states)
#> 
#>            Active Average Disengaged
#> Active        2.7     3.6       10.4
#> Average       5.5     2.3        8.0
#> Disengaged    6.2     2.8        5.4
#> 
#> Stationary distribution:
#>     Active    Average Disengaged 
#>     0.3719     0.4431     0.1850 
# \donttest{
plot(pt)

# }
```
