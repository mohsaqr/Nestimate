# Test the Markov order of a sequential process

`markov_order_test()` tests how many previous states are needed to
predict the next one in a set of categorical sequences. Each test
compares order k - 1 against order k up to `max_order` using the
likelihood-ratio statistic G^2 for conditional independence of the next
state s and the extra lag x given the context w (the k - 1 states
between them). The function computes a permutation p-value and reports
the asymptotic chi-square p-value beside it.

Sequential testing raises the order while each test rejects at `alpha`
and stops at the first non-rejection. It selects `0` if order 1 is not
rejected, and `max_order` if every test rejects. Information criteria
(AIC and BIC) and log-likelihoods are reported alongside the test and
can favor a different order. In large samples even small departures are
rejected, so compare the log-likelihoods of neighbouring orders as well.
A first-order network from
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
assumes order 1; when a higher order is selected,
[`build_hon()`](https://pak.dynasite.org/Nestimate/reference/build_hon.md)
and
[`build_mogen()`](https://pak.dynasite.org/Nestimate/reference/build_mogen.md)
model the longer memory.

## Usage

``` r
markov_order_test(
  data,
  max_order = 3L,
  n_perm = 500L,
  alpha = 0.05,
  parallel = FALSE,
  n_cores = 2L,
  seed = NULL,
  dof = c("paths", "observed")
)

# S3 method for class 'net_markov_order'
print(x, ...)

# S3 method for class 'net_markov_order_group'
print(x, ...)

# S3 method for class 'net_markov_order'
summary(object, ...)

# S3 method for class 'net_markov_order'
plot(x, panel = c("both", "ic", "permutation"), combined = TRUE, ...)
```

## Arguments

- data:

  Sequence input for the test. Accepted forms are:

  - A data frame containing only sequence positions, one row per
    sequence, with columns named as a numbered run (`T1`, `T2`, ...).

  - A plain list of character vectors, one vector per sequence.

  - A sequence network object or grouped network object that carries
    sequence data.

  - A
    [`prepare()`](https://pak.dynasite.org/Nestimate/reference/prepare.md)
    result, whose sequence data is extracted.

  - A `tna` model or bare network object (giving its sequences), or a
    grouped `tna` object (giving one result per group).

- max_order:

  Highest Markov order to test, as an integer of at least `1`. The
  default is `3L`. If `max_order` is at least the length of the longest
  sequence after splitting on missing values, the function lowers it
  with a message to one less than that length.

- n_perm:

  Number of within-context permutations at each tested order, at least
  `1`; the default is `500L`. The smallest possible p-value is
  `1 / (n_perm + 1)`, so `n_perm` at or below `1 / alpha - 1` (19 at
  `alpha = 0.05`) cannot select an order above `0`.

- alpha:

  Significance level for sequential selection, strictly between `0` and
  `1`; the default is `0.05`.

- parallel:

  Controls whether permutations run with
  [`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html).
  The default is `FALSE`. On Windows, permutations always run serially
  and `parallel` has no effect.

- n_cores:

  Number of cores used when `parallel = TRUE` on non-Windows systems, as
  a single number of at least `1`; the default is `2L`.

- seed:

  Integer seed for reproducible permutations, defaulting to `NULL`. When
  `seed` is supplied, the function sets a local seed so the session
  random stream is not altered, and grouped networks each start from
  that seed; with `parallel = TRUE`, reproducibility requires
  `RNGkind("L'Ecuyer-CMRG")`.

- dof:

  Rule for counting parameters added at each layer in AIC and BIC.
  `"paths"` (the default) counts transitions allowed by the observed
  first-order topology, as in Scholtes (2017) and pathpy; `"observed"`
  counts transitions seen in the data, matching Nestimate before 0.9.28.
  The permutation test does not use `dof`.

- x:

  Object to print or plot: a result of `markov_order_test()`, single or
  grouped for [`print()`](https://rdrr.io/r/base/print.html), single for
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- ...:

  Extra arguments forwarded by
  [`print()`](https://rdrr.io/r/base/print.html) of a grouped result to
  each group's [`print()`](https://rdrr.io/r/base/print.html) call, and
  unused by the other methods.

- object:

  A result of `markov_order_test()` for one network or set of sequences,
  passed to [`summary()`](https://rdrr.io/r/base/summary.html).

- panel:

  Which plot panels
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws:
  `"both"` (the default), `"ic"` for fit across orders, or
  `"permutation"` for permutation nulls. A single panel returns a
  ggplot. When no order has a permutation null (all tests have `0`
  degrees of freedom), only `"ic"` can be drawn.

- combined:

  Controls layout when `panel = "both"`. `TRUE` (the default) places the
  panels side by side and returns a gtable when `gridExtra` is
  installed, or draws with `grid` viewports and returns the two ggplots
  invisibly as a named list (`ic`, `permutation`) otherwise; `FALSE`
  returns that list invisibly without drawing. Ignored for single
  panels.

## Value

Returns an object with the test table and the selected orders, or for a
grouped network object a named list of such objects, one per group,
whose [`print()`](https://rdrr.io/r/base/print.html) prints each group.
For a single result, [`print()`](https://rdrr.io/r/base/print.html)
shows the data size, the order each criterion selects, and the test
table. Both [`print()`](https://rdrr.io/r/base/print.html) methods
return their input invisibly.
[`summary()`](https://rdrr.io/r/base/summary.html) returns `test_table`
with `optimal_order`, `bic_order`, `aic_order`, `alpha`, and `n_perm`
attached as attributes.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
ggplot, a gtable, or an invisible named list of two ggplots according to
`panel` and `combined`.

Fields of a single result:

- `optimal_order`: Order chosen by the sequential permutation test.

- `bic_order`: Order with the lowest `BIC`, shown in
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and not used
  in selection.

- `aic_order`: Order with the lowest `AIC`, shown in
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and not used
  in selection.

- `test_table`: Data frame with one row per order from `0` to
  `max_order` and columns `order`, `loglik`, `AIC`, `BIC`, `df`, `g2`,
  `p_permutation`, `p_asymptotic`, and `significant`; row `0` has `NA`
  from `df` to `significant`.

- `permutation_null`: List of numeric vectors of permuted G^2 values,
  named `order_1`, `order_2`, and so on.

- `logliks`: Named numeric vector of log-likelihoods for `AIC` and `BIC`
  only, not used in the test.

- `layer_dofs`: Named numeric vector of parameters added at each order
  under `dof`.

- `dof_method`: `"paths"` or `"observed"`.

- `transition_matrices`: Fitted transition matrices, starting with the
  order-0 state distribution.

- `states`: Observed state names.

- `n_sequences`: Number of sequences kept after splitting on missing
  values and dropping pieces shorter than two states.

- `n_observations`: Total states in kept pieces, used as the BIC sample
  size.

- `n_perm`: Number of permutations run.

- `alpha`: Significance threshold used.

- `max_order`: Highest order actually tested after any capping.

## Details

A **Markov order** is the number of earlier states needed to predict the
next state. In a sequence `A -> B -> C`, predicting `C` from `B` alone
uses a 1-state context `w = B` (order 1), whereas adding `A` tests
whether the extra lag `x = A` still helps predict `C` given `w = B`
(order 2).

Input sequences are split at missing values (`NA`), and any piece
shorter than two states is dropped. A data frame is read as a whole
table rather than by selected roles, so extra columns such as an ID, a
column named `action`, or binary `0/1` columns are rejected; declare
roles with
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
instead. One-hot networks, association networks, edge-list networks, and
non-sequence classed lists are also rejected.

### Permutation test

Under the null hypothesis, next states s are exchangeable within each
context w. Shuffling s within each w-group preserves the conditioning
counts without refitting per permutation. Because sequence windows
overlap, this approximates the G^2 null rather than sampling whole
sequences with matching counts (Besag & Mondal, 2013).

The permutation p-value is `p = (1 + B) / (1 + n_perm)`, where `B` is
the count of permutations with G^2 at least the observed statistic. If
no context has both two distinct extra states and two distinct
successors, degrees of freedom are `0`, no p-value is computed, and the
test counts as not rejected.

### Information criteria and plotting

AIC is `2 * cum_dof - 2 * loglik` and BIC is
`log(n_observations) * cum_dof - 2 * loglik`, using cumulative degrees
of freedom from `dof` and `n_observations` (states in kept pieces after
splitting on `NA`, so isolated states between missing values are
excluded). The deterministic columns agree with
[`tna::markov_order()`](https://sonsoles.me/tna/reference/markov_order.html)
in `tna` 1.4.1 or later.

- Fit across orders (`"ic"`): Plots `loglik`, `AIC`, and `BIC` in
  separate facets, with a dashed line at `optimal_order` and a dotted
  line at `bic_order`.

- Permutation nulls (`"permutation"`): Plots the density of each order's
  G^2 null in separate facets, with a vertical line for observed G^2
  colored by rejection at `alpha` and labeled with `p`.

- Palette: Lines and labels use the Okabe-Ito palette, and null
  densities are shaded grey.

## References

Besag, J., & Mondal, D. (2013). Exact goodness-of-fit tests for Markov
chains. *Biometrics*, 69(2), 488-496.
[doi:10.1111/biom.12009](https://doi.org/10.1111/biom.12009)

Scholtes, I. (2017). When is a network a network? Multi-order graphical
model selection in pathways and temporal networks. In *Proceedings of
the 23rd ACM SIGKDD International Conference on Knowledge Discovery and
Data Mining* (pp. 1037-1046).
[doi:10.1145/3097983.3098145](https://doi.org/10.1145/3097983.3098145)

## See also

[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
[`build_hon()`](https://pak.dynasite.org/Nestimate/reference/build_hon.md),
[`build_mogen()`](https://pak.dynasite.org/Nestimate/reference/build_mogen.md),
[`prepare()`](https://pak.dynasite.org/Nestimate/reference/prepare.md)

## Examples

``` r
# Is one previous state enough to predict the next one?
res <- markov_order_test(as.data.frame(trajectories),
                         max_order = 2, n_perm = 99, seed = 1)
res
#> Markov Order Test  [within-w permutation, n_perm = 99, alpha = 0.050]
#>   131 sequences / 1865 observations / 3 states
#> 
#>   Selected order  BIC: 2   AIC: 2   permutation-LRT: 2
#> 
#>  order   loglik     AIC     BIC df     g2 p_permutation  p_asymptotic
#>      0 -1945.82 3895.63 3906.69 NA     NA            NA            NA
#>      1 -1636.59 3289.19 3333.43  4 618.31          0.01 1.691520e-132
#>      2 -1557.51 3167.02 3310.83 12 154.97          0.01  5.554253e-27
#>  significant
#>           NA
#>         TRUE
#>         TRUE
summary(res)
#>   order    loglik      AIC      BIC df       g2 p_permutation  p_asymptotic
#> 1     0 -1945.815 3895.630 3906.692 NA       NA            NA            NA
#> 2     1 -1636.593 3289.185 3333.434  4 618.3053          0.01 1.691520e-132
#> 3     2 -1557.511 3167.023 3310.829 12 154.9677          0.01  5.554253e-27
#>   significant
#> 1          NA
#> 2        TRUE
#> 3        TRUE
plot(res)
```
