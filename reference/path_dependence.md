# Measure the path dependence of each context at order k

`path_dependence()` shows, context by context, where a first-order
Markov chain misses what longer histories say about the next state. For
every context of `k = order` consecutive states `c = (s_1, ..., s_k)`,
it compares the observed distribution of the next state after that
context, `P_k(s_(k+1) | c)`, with the first-order prediction
`P_1(s_(k+1) | s_k)` from the last state alone. Its table has one row
per context, sorted by the Kullback-Leibler divergence between the two,
with both entropies and whether the most likely next state changes. It
reads wide sequence data or a network built from sequences.

A divergence of `0` means the longer history adds nothing in that
context. A positive entropy drop means it sharpens the prediction. A
flip means it changes which next state is most likely, not only how
confident the prediction is. The values come from observed counts
without a test, and a context seen a few times gives a noisy divergence.
Read `n` beside it and raise `min_count` when small contexts lead the
table.
[`markov_order_test()`](https://pak.dynasite.org/Nestimate/reference/markov_order_test.md)
tests whether order `k` is needed for the chain as a whole, and
`path_dependence()` breaks that decision down by context.

## Usage

``` r
path_dependence(x, order = 2L, min_count = 5L, base = 2)

# S3 method for class 'net_path_dependence'
print(x, top = 10L, digits = 3L, ...)

# S3 method for class 'net_path_dependence'
summary(object, ...)

# S3 method for class 'summary.net_path_dependence'
print(x, digits = 3L, ...)

# S3 method for class 'net_path_dependence'
plot(x, top = 15L, title = NULL, ...)
```

## Arguments

- x:

  The sequences as a wide data frame or matrix, or a network built from
  sequences whose stored data are read. A data frame must hold only
  numbered position columns (`T1`, `T2`, ...) with no other column
  beside them. When a frame has an ID or covariate column, build the
  network with
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
  first and pass it. A sequence table from a verb such as
  [`extract_sequences()`](https://pak.dynasite.org/Nestimate/reference/extract_sequences.md)
  is accepted as it is. Other data frames, one-hot networks, matrices of
  only 0 and 1, and association networks are rejected, and a network
  without data stops `path_dependence()`. Paths that touch a missing
  cell are left out. A `tna` model or a cograph network supplies the
  sequences it carries. For the print methods, `x` is the fitted result
  or its summary. For the plot method, it is the fitted result.

- order:

  The length `k` of the conditioning context, a whole number of at least
  `2`. Non-integer values are rejected rather than truncated. The
  default is `2`, which compares a two-state history with the last state
  alone; `3` compares a three-state history, and so on. The data need at
  least `order + 1` time steps.

- min_count:

  The number of times a context must be observed to be reported, a
  number of at least `1`. Non-integer values are truncated to an
  integer. The default is `5`. Contexts seen less often give noisy
  estimates, and the call stops when no context reaches `min_count`.

- base:

  The logarithm base for the entropies and the divergence, a positive
  number other than `1`. The default is `2` for bits; `exp(1)` gives
  nats and `10` gives hartleys.

- top:

  For the print and plot methods, how many contexts to show, highest
  divergence first. The default is `10` for printing and `15` for
  plotting.

- digits:

  For the print methods, the number of decimal places for the entropies,
  entropy drop, and divergence in the table and chain summaries. The
  default is `3`.

- ...:

  Additional arguments for the print, summary, and plot methods, which
  are ignored.

- object:

  For the summary method, the fitted result returned by
  `path_dependence()`.

- title:

  For the plot method, the plot title. The default is `NULL`, which
  builds `"Path dependence: order k vs order 1"` from the fitted order.

## Value

The function returns a fitted result object with the fields below.
Printing it shows the chain summaries and the `top` contexts by
divergence. [`summary()`](https://rdrr.io/r/base/summary.html) returns a
summary list with `contexts`, `chain`, `order`, `base`, `min_count`, and
`n_states`, and printing that summary shows every context and the chain
summaries. [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
returns a `ggplot2` lollipop chart of each context's divergence, highest
first, with point size growing with `n` and flipping contexts coloured
and labelled with the change. Both print methods return their input
invisibly.

- `contexts`: A data frame with one row per context, sorted by `KL`
  descending. Its columns are `context` (such as `"A -> B"`), `n` (the
  number of times the context is followed by an observed next state, the
  denominator of `P_k`; an occurrence at the end of a sequence or before
  a missing cell is not counted), `H_order1` (entropy of
  `P_1(. | s_k)`), `H_orderk` (entropy of `P_k(. | c)`), `H_drop`
  (`H_order1 - H_orderk`), `KL` (`KL(P_k || P_1)`), `top_o1` (most
  likely next state under order 1), `top_ok` (most likely next state
  under order `k`), and `flips` (whether `top_o1` and `top_ok` differ).
  Ties for the most likely next state go to the first tied state in
  alphabetical order, so a tie alone can set `flips` to `TRUE`. Check
  the probabilities before reading a flip.

- `chain`: A list of chain-level summaries: `KL_weighted` (mean `KL`
  over reported contexts weighted by `n`, excluding non-finite `KL`),
  `H_drop_weighted` (mean `H_drop` over those same contexts with the
  same weights), `n_contexts` (number of reported contexts), and
  `n_flips` (number of contexts whose most likely next state changes).

- `order`: The context length used.

- `base`: The logarithm base used.

- `min_count`: The minimum context count used.

- `states`: The states observed.

## Details

### What the comparison measures

For each context `c` observed at least `min_count` times, the function
computes:

- the empirical conditional `P_k(. | c)` from counts of paths of `k + 1`
  states;

- the first-order prediction `P_1(. | s_k)` from the most recent state
  alone, estimated from all pairs of consecutive states;

- the entropy drop `H(P_1) - H(P_k)`, the uncertainty removed by the
  longer memory in this context;

- the Kullback-Leibler divergence `KL(P_k || P_1)`, the expected extra
  surprise of predicting with the first-order model when the order-`k`
  distribution holds.

A negative `H_drop` means the next state is less predictable after the
order-`k` context than after the last state alone. That pattern can
reflect small-sample noise or uncertainty added by the context, so
inspect `n`.

### Chain-level weighting

Weighted chain summaries average across reported contexts using their
`n` values as weights. Any context with non-finite divergence is left
out of those weighted averages.

## References

Cover, T.M. & Thomas, J.A. (2006). *Elements of Information Theory*, 2nd
ed., chapters 2 and 4. Wiley. (KL divergence and conditional entropy.)

## See also

`markov_order_test`, `transition_entropy`, `build_mogen`

## Examples

``` r
data(trajectories, package = "Nestimate")
pd <- path_dependence(as.data.frame(trajectories), order = 2)
print(pd)
#> Path Dependence (order 2 vs order 1, bits)
#> 
#> Contexts: 9 (min_count = 5).  Modal-prediction flips: 2.
#> Chain-level KL_weighted      = 0.071 bits
#> Chain-level H_drop_weighted  = 0.087 bits
#> 
#> Top 9 contexts by KL:
#>                   context   n H_order1 H_orderk H_drop    KL     top_o1
#>      Active -> Disengaged  23    1.403    1.574 -0.171 0.348 Disengaged
#>     Disengaged -> Average 122    1.354    1.352  0.003 0.176    Average
#>         Average -> Active 144    1.040    1.125 -0.084 0.147     Active
#>      Disengaged -> Active  29    1.040    1.361 -0.321 0.130     Active
#>         Active -> Average 160    1.354    1.365 -0.011 0.123    Average
#>  Disengaged -> Disengaged 139    1.403    1.156  0.247 0.110 Disengaged
#>     Average -> Disengaged 134    1.403    1.430 -0.027 0.046 Disengaged
#>          Active -> Active 433    1.040    0.849  0.191 0.029     Active
#>        Average -> Average 419    1.354    1.229  0.126 0.015    Average
#>      top_ok flips
#>      Active  TRUE
#>     Average FALSE
#>      Active FALSE
#>      Active FALSE
#>     Average FALSE
#>  Disengaged FALSE
#>     Average  TRUE
#>      Active FALSE
#>     Average FALSE
summary(pd)
#> Path Dependence Summary (order 2 vs order 1, bits)
#> 
#> All 9 contexts (sorted by KL):
#>                   context   n H_order1 H_orderk H_drop    KL     top_o1
#>      Active -> Disengaged  23    1.403    1.574 -0.171 0.348 Disengaged
#>     Disengaged -> Average 122    1.354    1.352  0.003 0.176    Average
#>         Average -> Active 144    1.040    1.125 -0.084 0.147     Active
#>      Disengaged -> Active  29    1.040    1.361 -0.321 0.130     Active
#>         Active -> Average 160    1.354    1.365 -0.011 0.123    Average
#>  Disengaged -> Disengaged 139    1.403    1.156  0.247 0.110 Disengaged
#>     Average -> Disengaged 134    1.403    1.430 -0.027 0.046 Disengaged
#>          Active -> Active 433    1.040    0.849  0.191 0.029     Active
#>        Average -> Average 419    1.354    1.229  0.126 0.015    Average
#>      top_ok flips
#>      Active  TRUE
#>     Average FALSE
#>      Active FALSE
#>      Active FALSE
#>     Average FALSE
#>  Disengaged FALSE
#>     Average  TRUE
#>      Active FALSE
#>     Average FALSE
#> 
#> Chain-level:
#>  KL_weighted H_drop_weighted n_contexts n_flips
#>        0.071           0.087          9       2
plot(pd)

```
