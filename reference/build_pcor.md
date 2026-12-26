# Estimate a partial correlation network

`build_pcor()`, a shorthand for `build_network(method = "pcor")`,
estimates an unregularised partial correlation network from numeric
variables. Each edge shows the partial correlation between two variables
after controlling for all other variables, read from the inverse of the
correlation matrix (Epskamp & Fried, 2018).

Unregularised estimates become noisy when many variables are analysed
relative to the sample size, and they cannot be computed if the
correlation matrix is singular. That happens when there are at least as
many variables as observations, or when variables are collinear. A
near-singular matrix gives a warning. In those cases,
[`build_glasso()`](https://pak.dynasite.org/Nestimate/reference/build_glasso.md)
estimates a sparse network.

## Usage

``` r
build_pcor(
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

  Supplies the input variables as a data frame with rows as observations
  and columns as variables, or as a square symmetric correlation or
  covariance matrix. When you pass a matrix, you must supply the sample
  size in `params`, such as `params = list(n = 250)`. The function drops
  non-numeric columns, a column named `rid`, columns with non-syntactic
  names, all-missing columns, constant columns, and rows with missing
  values, while a data frame of two or more character or factor columns
  and fewer than two numeric columns is read as sequences and first
  converted to per-row state counts. Dropped columns and rows are
  reported in messages, except for non-numeric columns and `rid`. At
  least 2 variables and 3 complete rows must remain. A numeric id column
  that is not named in `actor` or `metadata_cols` is read as a variable.

- actor:

  Identifies the column that names the person or unit behind each row,
  defaulting to `NULL`. When paired with `level`, it groups the
  multilevel decomposition; otherwise it is excluded from the variables
  and dropped without being modelled.

- level:

  Controls multilevel decomposition when `actor` is supplied, with
  default `NULL` for no decomposition. Setting `"between"` estimates the
  network of person means, `"within"` estimates the network of
  deviations from those means, and `"both"` returns both networks
  together. Persons with a single row are left out of the within
  network, with a message.

- ...:

  Passes additional arguments to
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
  except `method`, which cannot be supplied here.

- cor_method:

  Selects the correlation coefficient passed to
  [`stats::cor()`](https://rdrr.io/r/stats/cor.html), choosing among
  `"pearson"` (the default), `"spearman"`, and `"kendall"`. Changing it
  alters how pairwise associations are measured before inverting the
  matrix.

- predictability:

  Controls whether each node's predictability, defined as the R-squared
  of predicting the node from all other variables, is calculated,
  defaulting to `TRUE`. When enabled, the value is stored on the network
  and
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
  draws it as a ring around each node.

- metadata_cols:

  Lists extra columns to exclude from the variables, defaulting to
  `NULL`. Because association networks keep no metadata, these columns
  are dropped and the returned metadata slot is `NULL`.

- group:

  Names a column used to split the data before estimation, defaulting to
  `NULL`. Supplying it estimates one network for each group value.

- scaling:

  Applies post-estimation rescaling to edge weights in the order listed,
  defaulting to `NULL`. `"minmax"` maps weights to `[0, 1]` over all
  cells for transition methods and into `(0, 1]` over non-zero weights
  for other methods, `"max"` divides by the largest absolute weight,
  `"rank"` replaces non-zero weights with their ranks (`1` for the
  smallest, with ties sharing the average rank), and `"normalize"`
  scales each row's absolute weights to sum to `1`, keeping their signs.
  When the matrix becomes asymmetric, the network becomes directed, so
  both of a pair's values are kept.

- threshold:

  Sets edge weights whose absolute value falls below this cutoff to
  zero, defaulting to `0`. Filtering runs after `scaling`, so
  `scaling = "max"` with `threshold = 0.5` removes any edge below half
  the largest weight.

- labels:

  Supplies replacement display labels after estimation via a two-column
  data frame (`name`, `label`), a named character vector, or a named
  list, defaulting to `NULL`. It updates node display labels, matrix
  dimension names, data states, and initial names while keeping original
  node names and leaving unlisted nodes unchanged.

- params:

  Passes estimator settings as a named list, such as `n`, the sample
  size for a correlation or covariance matrix, defaulting to
  [`list()`](https://rdrr.io/r/base/list.html). The network stores these
  settings, so
  [`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
  re-estimates with them.

## Value

Returns the network object produced by
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md):
a single network object by default, a grouped network object when
`group` is used, or a multilevel network object when `level = "both"`.

## Details

### Rescaling signed weights

Zero weights remain zero under every `scaling` option. For `"minmax"`
and `"rank"`, rescaling reads the signed weight, so networks with
negative edges (`cor`, `pcor`, `glasso`, `ising`, `mgm`) receive
positive values and the most negative edge gets the lowest value. For
example, a partial correlation of `-0.10` among positive edges becomes a
small positive weight. By contrast, `"max"` and `"normalize"` preserve
signs, and options can be combined such as `c("rank", "minmax")`.

## References

Epskamp, S., & Fried, E. I. (2018). A tutorial on regularized partial
correlation networks. *Psychological Methods*, 23(4), 617-634.
[doi:10.1037/met0000167](https://doi.org/10.1037/met0000167)

## See also

[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
for every method;
[`build_cor()`](https://pak.dynasite.org/Nestimate/reference/build_cor.md),
[`build_glasso()`](https://pak.dynasite.org/Nestimate/reference/build_glasso.md),
and
[`build_ising()`](https://pak.dynasite.org/Nestimate/reference/build_ising.md)
for the other association networks.

## Examples

``` r
build_network(srl_strategies, method = "pcor")
#> Partial Correlation Network (unregularised) [undirected]
#>   Sample size: 250
#>   Weights: [-0.235, 0.502]  |  +21 / -15 edges
#> 
#>   Strongest edges (10 of 36):
#>    from         to           weight
#>    Time_Mgmt    Effort_Reg   0.502 
#>    Monitoring   Evaluating   0.432 
#>    Evaluating   Organization 0.406 
#>    Planning     Time_Mgmt    0.397 
#>    Elaboration  Organization 0.380 
#>    Evaluating   Effort_Reg   0.330 
#>    Planning     Evaluating   0.283 
#>    Monitoring   Elaboration  0.274 
#>    Organization Rehearsal    0.274 
#>    Planning     Monitoring   0.268  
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
build_pcor(srl_strategies)
#> Partial Correlation Network (unregularised) [undirected]
#>   Sample size: 250
#>   Weights: [-0.235, 0.502]  |  +21 / -15 edges
#> 
#>   Strongest edges (10 of 36):
#>    from         to           weight
#>    Time_Mgmt    Effort_Reg   0.502 
#>    Monitoring   Evaluating   0.432 
#>    Evaluating   Organization 0.406 
#>    Planning     Time_Mgmt    0.397 
#>    Elaboration  Organization 0.380 
#>    Evaluating   Effort_Reg   0.330 
#>    Planning     Evaluating   0.283 
#>    Monitoring   Elaboration  0.274 
#>    Organization Rehearsal    0.274 
#>    Planning     Monitoring   0.268  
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
```
