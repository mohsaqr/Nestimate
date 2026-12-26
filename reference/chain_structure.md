# Classify the states and structure of a Markov chain

`chain_structure()` describes the qualitative structure of a
discrete-time Markov chain. These properties depend only on which
transitions are possible, not on any starting distribution. The function
classifies every state as absorbing, recurrent, or transient. It finds
the communicating classes and the period of each recurrent state. It
also reports whether the chain is irreducible, aperiodic, regular, and
reversible. It computes the hitting probabilities and, when transient
states exist, the probability that each ends in each closed class and
the expected number of steps to enter one.

Run this diagnostic before trusting
[`passage_time()`](https://pak.dynasite.org/Nestimate/reference/passage_time.md)
or
[`markov_stability()`](https://pak.dynasite.org/Nestimate/reference/markov_stability.md).
Those functions give finite passage times between all states only for an
irreducible chain, including periodic ones. In any other chain, passage
times into states not reached with certainty are `Inf`. The stationary
distribution is unique only when the chain has one closed class. Because
structure follows the estimated matrix, a transition never observed in
the data counts as impossible, so a chain from few sequences can look
reducible.

## Usage

``` r
chain_structure(x, normalize = TRUE, tol = 1e-10)

# S3 method for class 'chain_structure'
print(x, ...)

# S3 method for class 'chain_structure'
plot(x, show_values = TRUE, digits = 2L, ...)

# S3 method for class 'chain_structure'
summary(object, table = c("states", "absorption"), ...)

# S3 method for class 'chain_structure_group'
print(x, ...)

# S3 method for class 'chain_structure_group'
summary(object, table = c("states", "absorption"), ...)

# S3 method for class 'summary_chain_structure'
print(x, ...)
```

## Arguments

- x:

  The chain to inspect, or a fitted result for
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). For
  `chain_structure()`, pass a network object, a bare network or `tna`
  model with transition weights, a numeric transition matrix, or a wide
  sequence data frame or character matrix (estimated with
  `build_network(method = "relative")`). A grouped network object is
  analysed one network at a time. An association network (`cor`, `pcor`,
  `glasso`, `ising`, `mgm`) or a matrix with negative entries is
  rejected. For
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), pass a
  single-chain result. For
  [`print()`](https://rdrr.io/r/base/print.html), pass a single-chain
  result, a grouped result, or a summary table.

- normalize:

  Controls whether rows that do not sum to `1` are rescaled with a
  warning, matching
  [`passage_time()`](https://pak.dynasite.org/Nestimate/reference/passage_time.md).
  The default is `TRUE`. When set to `FALSE`, a matrix with rows not
  summing to `1` is rejected, and a row of zeros is always rejected.

- tol:

  Sets the probability threshold below which a transition counts as zero
  when building the support graph and checking reversibility. The
  default is `1e-10`. Every structural result and absorption calculation
  uses the thresholded graph with rows rescaled to sum to `1`. It does
  not control the absorbing-state check, which tests whether the
  diagonal entry equals `1` within about `1.5e-8`, so raising `tol`
  never turns a near-deterministic state into an absorbing one.

- ...:

  Additional arguments are ignored, except in two print methods. The
  grouped-result print method passes them to each network's print
  method, and the summary print method passes them to data-frame
  printing.

- show_values:

  Controls whether
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) prints each
  cell's probability inside the heatmap. The default is `TRUE`. A
  probability of `0` is left blank. Values are never printed when the
  matrix has more than 20 states, and setting `FALSE` earlier helps
  avoid overlapping labels from about 10 states.

- digits:

  Sets how many decimal places
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) formats
  inside each heatmap cell. The default is `2`.

- object:

  The result object passed to
  [`summary()`](https://rdrr.io/r/base/summary.html), either a
  single-chain structure or a grouped structure.

- table:

  Chooses which table [`summary()`](https://rdrr.io/r/base/summary.html)
  returns. Use `"states"` (the default) for one row per state, or
  `"absorption"` for one row per transient state and closed class.

## Value

Returns a single-chain result, or a named list of single-chain results
for a grouped network. [`print()`](https://rdrr.io/r/base/print.html)
displays the chain-level properties and returns its input invisibly.
[`summary()`](https://rdrr.io/r/base/summary.html) returns a data frame
with identifiers first, classification second, and per-state results
last; for a single chain with `table = "states"`, chain-level flags are
attached as attributes shown above the table when printed.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
`ggplot` heatmap of hitting probabilities.

A single-chain result contains these fields:

- `states`: Character vector of state names.

- `classification`: Named character vector with `"absorbing"`,
  `"recurrent"`, or `"transient"` for each state.

- `communicating_classes`: List of state-name vectors for each strongly
  connected component of the support graph.

- `recurrent_classes`: Communicating classes that are closed.

- `transient_classes`: Communicating classes that are not closed.

- `absorbing_states`: Character vector of states whose diagonal entry
  equals `1` within about `1.5e-8`.

- `period`: Named integer vector of periods for recurrent states, and
  `NA` for transient states.

- `is_irreducible`: `TRUE` when there is exactly one communicating
  class.

- `is_aperiodic`: `TRUE` when every recurrent state has period `1`.

- `is_regular`: Logical `is_irreducible && is_aperiodic`.

- `is_reversible`: `TRUE` when detailed balance holds against the
  stationary distribution, or `NA` when the chain is not irreducible.

- `hitting_probabilities`: Square matrix of probabilities of reaching
  column state `j` from row state `i` on the thresholded support graph,
  so a state in a closed class has probability `0` for every state
  outside it.

- `absorption_probabilities`: Matrix of probabilities that transient
  state `i` ends in closed class `j`, with rows summing to `1`,
  multi-state classes named by their states joined with `+` (such as
  `B+C`), or `NULL` when no transient states exist.

- `mean_absorption_time`: Named numeric vector of expected steps from
  each transient state to any closed class, or `NULL` when
  `absorption_probabilities` is `NULL`.

- `P`: The transition matrix analysed after any row normalisation.

## Details

A **communicating class** is a set of states that can all reach one
another along allowed transitions. A class is **closed** when no
transition leaves it. A **recurrent** state belongs to a closed class
and returns to itself with probability `1`. An **absorbing** state is a
single-state closed class that stays in itself on every step. A
**transient** state can leave its class and has a positive chance of
never returning. The **period** of a recurrent state is the greatest
common divisor of the lengths of all return paths back to it.

The absorption analysis follows Kemeny and Snell (1976), lumping every
closed class into one absorbing state so each transient state's
absorption probabilities sum to `1`. Hitting probabilities are the
minimal non-negative solution of the linear system in Norris (1997) over
states that can reach the target. Diagonal entries use the return-time
convention, giving the probability of returning in one or more steps, as
`markovchain::hittingProbabilities()` does.

### Plot colours

The [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method
draws the hitting-probability matrix as a heatmap. Rows and columns are
ordered by communicating class, with closed classes first and larger
classes before smaller ones, so block structure stands out. Cell fill
runs from white (`0`) to dark blue (`1`) for the probability of reaching
the column state from the row state, with the diagonal showing return
probability. Axis labels include each state's class in parentheses, and
the subtitle lists the chain-level flags. A chain that is not
irreducible shows zero probabilities between classes that cannot reach
each other; when every state ends in one absorbing state, that state's
column is all `1`s.

### Summary columns

- [`summary()`](https://rdrr.io/r/base/summary.html) for a single chain
  with `table = "states"` returns one row per state:

  - `state`: State name.

  - `classification`: State class (`"absorbing"`, `"recurrent"`, or
    `"transient"`).

  - `period`: Period for recurrent states, or `NA` for transient states.

  - `persistence`: Diagonal entry of the transition matrix, rounded to 4
    decimals.

  - `return_probability`: Diagonal entry of the hitting matrix, rounded
    to 4 decimals.

  - `sojourn_steps`: Expected steps `1 / (1 - persistence)` before
    leaving, or `Inf` for absorbing states, rounded to 2 decimals.

  - `stationary_probability`: Stationary probability, present only for
    an irreducible chain, rounded to 4 decimals.

  - `mean_absorption_time`: Expected steps to enter a closed class for
    transient states, or `NA` otherwise, rounded to 2 decimals; present
    only for a chain with transient states.

- [`summary()`](https://rdrr.io/r/base/summary.html) with
  `table = "absorption"` returns one row per transient state and closed
  class:

  - `state`: Transient state name.

  - `class`: Closed-class states joined with `+`.

  - `probability`: Unrounded probability of ending in that class; no
    rows exist when there are no transient states.

- [`summary()`](https://rdrr.io/r/base/summary.html) for a grouped
  object stacks these tables with a `group` column first, one row per
  group and state or per group, state, and class. Columns present in
  only some groups are `NA` in the others.

## References

Kemeny, J. G. and Snell, J. L. (1976). *Finite Markov Chains*.
Springer-Verlag.

Norris, J. R. (1997). *Markov Chains*. Cambridge University Press.

## See also

[`passage_time()`](https://pak.dynasite.org/Nestimate/reference/passage_time.md),
[`markov_stability()`](https://pak.dynasite.org/Nestimate/reference/markov_stability.md),
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)

## Examples

``` r
net <- build_network(as.data.frame(trajectories), method = "relative")
cs  <- chain_structure(net)
print(cs)
#> Chain structure  [3 states, 1 communicating classes]
#>   irreducible: TRUE   aperiodic: TRUE   regular: TRUE   reversible: FALSE
#>   recurrent classes: 1   transient classes: 0
#> 
#> Use summary(x) for the per-state table, plot(x) for the heatmap.
# \donttest{
summary(cs)
#> Chain structure summary  [3 states, 1 classes]
#>   irreducible: TRUE   aperiodic: TRUE   regular: TRUE   reversible: FALSE
#> 
#>       state classification period persistence return_probability sojourn_steps
#>      Active      recurrent      1      0.6976                  1          3.31
#>     Average      recurrent      1      0.6099                  1          2.56
#>  Disengaged      recurrent      1      0.4831                  1          1.93
#>  stationary_probability
#>                  0.3719
#>                  0.4431
#>                  0.1850
# }
```
