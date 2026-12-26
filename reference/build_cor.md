# Estimate a correlation network

`build_cor()` estimates a correlation network of numeric variables. It
is a shorthand for `build_network(method = "cor")`. An edge between two
variables represents their correlation (Epskamp & Fried, 2018).

Because a correlation edge is a marginal association, it can arise from
a shared link with a third variable. Use
[`build_pcor()`](https://pak.dynasite.org/Nestimate/reference/build_pcor.md)
or
[`build_glasso()`](https://pak.dynasite.org/Nestimate/reference/build_glasso.md)
to separate direct from indirect links. Check edge stability with
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md).

## Usage

``` r
build_cor(
  data,
  actor = NULL,
  level = NULL,
  ...,
  cor_method = c("pearson", "spearman", "kendall"),
  predictability = TRUE,
  metadata_cols = NULL,
  group = NULL,
  scaling = NULL,
  threshold = 0,
  labels = NULL,
  params = list()
)
```

## Arguments

- data:

  Supplies the variables as a data frame with one row per observation
  and one column per variable. It can also take a square symmetric
  correlation or covariance matrix, which requires a sample size in
  `params`, such as `params = list(n = 250)`. Non-numeric columns and a
  column named `rid` are excluded from the variables and dropped because
  the network keeps no metadata. A data frame with at least two
  character or factor columns and fewer than two numeric columns is
  treated as sequences and converted to per-row state counts first.
  Columns with non-syntactic names, all-missing columns, constant
  columns, and rows with missing values are dropped with a message. At
  least 2 variables and 3 complete rows must remain. A numeric
  identifier column that is not listed in `actor` or `metadata_cols` is
  treated as a variable.

- actor:

  Names the identifier column indicating which person produced each row.
  When paired with `level`, decomposition groups by this column. Without
  `level`, the column is excluded from the variables and dropped rather
  than modelled. The default is `NULL`.

- level:

  Controls multilevel decomposition using `actor`. Setting `"between"`
  estimates the network of person means, `"within"` estimates the
  network of deviations from those means, and `"both"` returns both
  networks together. Persons with a single row are left out of the
  within network, with a message. The default is `NULL`, which performs
  no decomposition.

- ...:

  Passes additional arguments to
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md).
  Supplying `method` is not allowed.

- cor_method:

  Sets the correlation estimator passed to
  [`stats::cor()`](https://rdrr.io/r/stats/cor.html). Accepted values
  are `"pearson"` (the default), `"spearman"`, and `"kendall"`.

- predictability:

  Controls whether each node's predictability, defined as its R-squared
  on its neighbours, is calculated and stored on the network. When
  enabled,
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
  draws this value as a ring around each node. The default is `TRUE`.

- metadata_cols:

  Lists columns to exclude from the variables. Because association
  networks keep no metadata, these columns are dropped and the network
  metadata remains `NULL`. The default is `NULL`.

- group:

  Names a column used to split the data into subsets, fitting one
  network per value. The default is `NULL`.

- scaling:

  Applies post-estimation weight rescaling in the order listed. Accepted
  options are:

  - `"minmax"`: rescales weights to `[0, 1]`, over every cell for
    transition methods or over non-zero weights into `(0, 1]` for other
    methods.

  - `"max"`: divides weights by the largest absolute weight while
    keeping signs.

  - `"rank"`: replaces non-zero weights with their ranks, starting at
    `1` for the smallest and averaging ties.

  - `"normalize"`: scales each row so absolute weights sum to `1`, while
    keeping signs. When the matrix becomes asymmetric, the network
    becomes directed, so both of a pair's values are kept as edges.

  Zero weights stay zero under every option. Both `"minmax"` and
  `"rank"` read signed weights, so on a network with negative edges
  (`cor`, `pcor`, `glasso`, `ising`, `mgm`) every weight comes out
  positive and the most negative edge gets the lowest value. A partial
  correlation of `-0.10` among positive ones becomes a small positive
  weight. Options can be combined, as in `c("rank", "minmax")`. The
  default is `NULL`.

- threshold:

  Sets weights whose absolute value falls below this cutoff to zero
  after `scaling`. With `scaling = "max"` and `threshold = 0.5`, any
  edge below half the largest weight is removed. The default is `0`.

- labels:

  Supplies replacement display labels after estimation as a two-column
  data frame (`name`, `label`), a named character vector
  `c(name = "label")`, or a named list. It updates node display labels,
  weight matrix dimension names, states in `data`, and names of
  `initial`, while leaving original node names intact and unlisted nodes
  unchanged. The default is `NULL`.

- params:

  Supplies estimator settings as a named list, such as `n` for the
  sample size of a matrix input. The network stores these settings so
  [`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
  can re-estimate with them. The default is
  [`list()`](https://rdrr.io/r/base/list.html).

## Value

Returns the network object produced by
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
including a grouped object when `group` is set or a multilevel object
when `level = "both"`. Print it for an overview, read edges with
[`extract_edges()`](https://pak.dynasite.org/Nestimate/reference/extract_edges.md),
and plot it with
[`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html).

## References

Epskamp, S., & Fried, E. I. (2018). A tutorial on regularized partial
correlation networks. *Psychological Methods*, 23(4), 617-634.
[doi:10.1037/met0000167](https://doi.org/10.1037/met0000167)

Saqr, M., Beck, E., & López-Pernas, S. (2024). Psychological networks: A
modern approach to analysis of learning and complex learning processes.
In M. Saqr & S. López-Pernas (Eds.), *Learning Analytics Methods and
Tutorials: A Practical Guide Using R*. Springer.
[doi:10.1007/978-3-031-54464-4_19](https://doi.org/10.1007/978-3-031-54464-4_19)

## See also

[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
for every method;
[`build_pcor()`](https://pak.dynasite.org/Nestimate/reference/build_pcor.md),
[`build_glasso()`](https://pak.dynasite.org/Nestimate/reference/build_glasso.md),
and
[`build_ising()`](https://pak.dynasite.org/Nestimate/reference/build_ising.md)
for the other association networks;
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
and [`nct()`](https://pak.dynasite.org/Nestimate/reference/nct.md) for
inference.

## Examples

``` r
build_network(srl_strategies, method = "cor")
#> Correlation Network [undirected]
#>   Sample size: 250
#>   Weights: [-0.130, 0.485]  |  +26 / -10 edges
#> 
#>   Strongest edges (10 of 36):
#>    from         to           weight
#>    Monitoring   Evaluating   0.485 
#>    Time_Mgmt    Effort_Reg   0.467 
#>    Elaboration  Organization 0.432 
#>    Planning     Monitoring   0.423 
#>    Planning     Evaluating   0.358 
#>    Elaboration  Rehearsal    0.341 
#>    Organization Rehearsal    0.339 
#>    Evaluating   Organization 0.313 
#>    Planning     Time_Mgmt    0.285 
#>    Evaluating   Effort_Reg   0.250  
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix.
#> 
#>   Predictability (R²):
#>   Evaluating    0.456  ████████████████████████████████████████
#>   Monitoring    0.393  ███████████████████████████████████
#>   Organization  0.387  ██████████████████████████████████
#>   Time_Mgmt     0.377  █████████████████████████████████
#>   Planning      0.372  █████████████████████████████████
#>   Effort_Reg    0.336  █████████████████████████████
#>   Elaboration   0.293  ██████████████████████████
#>   Rehearsal     0.212  ███████████████████
#>   Help_Seeking  0.110  ██████████
build_cor(srl_strategies)
#> Correlation Network [undirected]
#>   Sample size: 250
#>   Weights: [-0.130, 0.485]  |  +26 / -10 edges
#> 
#>   Strongest edges (10 of 36):
#>    from         to           weight
#>    Monitoring   Evaluating   0.485 
#>    Time_Mgmt    Effort_Reg   0.467 
#>    Elaboration  Organization 0.432 
#>    Planning     Monitoring   0.423 
#>    Planning     Evaluating   0.358 
#>    Elaboration  Rehearsal    0.341 
#>    Organization Rehearsal    0.339 
#>    Evaluating   Organization 0.313 
#>    Planning     Time_Mgmt    0.285 
#>    Evaluating   Effort_Reg   0.250  
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix.
#> 
#>   Predictability (R²):
#>   Evaluating    0.456  ████████████████████████████████████████
#>   Monitoring    0.393  ███████████████████████████████████
#>   Organization  0.387  ██████████████████████████████████
#>   Time_Mgmt     0.377  █████████████████████████████████
#>   Planning      0.372  █████████████████████████████████
#>   Effort_Reg    0.336  █████████████████████████████
#>   Elaboration   0.293  ██████████████████████████
#>   Rehearsal     0.212  ███████████████████
#>   Help_Seeking  0.110  ██████████

build_cor(srl_strategies, cor_method = "spearman", threshold = 0.2)
#> Correlation Network [undirected]
#>   Sample size: 250
#>   Weights: [0.209, 0.476]  |  +11 / -0 edges
#> 
#>   Strongest edges (10 of 11):
#>    from         to           weight
#>    Monitoring   Evaluating   0.476 
#>    Time_Mgmt    Effort_Reg   0.455 
#>    Elaboration  Organization 0.432 
#>    Planning     Monitoring   0.420 
#>    Organization Rehearsal    0.353 
#>    Elaboration  Rehearsal    0.351 
#>    Planning     Evaluating   0.340 
#>    Evaluating   Organization 0.322 
#>    Planning     Time_Mgmt    0.278 
#>    Evaluating   Effort_Reg   0.271  
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix.
#> 
#>   Predictability (R²):
#>   Evaluating    0.411  ████████████████████████████████████████
#>   Time_Mgmt     0.312  ██████████████████████████████
#>   Organization  0.308  ██████████████████████████████
#>   Monitoring    0.302  █████████████████████████████
#>   Planning      0.269  ██████████████████████████
#>   Effort_Reg    0.260  █████████████████████████
#>   Elaboration   0.232  ███████████████████████
#>   Rehearsal     0.173  █████████████████
#>   Help_Seeking  0.044  ████
#>   Threshold: 0.2
```
