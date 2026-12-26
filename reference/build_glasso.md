# Estimate an EBIC graphical lasso network

`build_glasso()` estimates an EBIC graphical lasso network from numeric
variables. It is a shorthand for calling
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
with `method = "glasso"`. The model is a Gaussian graphical model in
which an edge between two variables represents their partial correlation
given all other variables, shrunk by the graphical lasso.

An L1 penalty sets small partial correlations to exactly zero. EBIC
chooses the penalty along a path of `nlambda` values (Friedman et al.,
2008; Foygel & Drton, 2010). A missing edge means the penalty removed it
at the chosen penalty level, not that the two variables are shown to be
independent. You can check the stability of edges and centralities with
[`boot_glasso()`](https://pak.dynasite.org/Nestimate/reference/boot_glasso.md).

## Usage

``` r
build_glasso(
  data,
  actor = NULL,
  level = NULL,
  ...,
  gamma = 0.5,
  nlambda = 100L,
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

  Supplies the numeric variables as a data frame with one row per
  observation and one column per variable, or as a square symmetric
  correlation or covariance matrix. If you supply a matrix, pass the
  sample size in `params`, such as `params = list(n = 250)`. Non-numeric
  columns and a column named `rid` are excluded and dropped because the
  network stores no metadata, while a data frame with at least two
  character or factor columns and fewer than two numeric columns is read
  as sequences and converted to per-row state counts first. Columns with
  non-syntactic names, all-missing columns, constant columns, and rows
  with missing values are dropped with a message, and fewer than two
  variables or three complete rows stops execution. A numeric ID column
  that is not listed in `actor` or `metadata_cols` is treated as a
  variable.

- actor:

  Names the column that identifies the person or unit behind each row.
  The default is `NULL`. When paired with `level`, it defines the
  grouping for decomposition; without `level`, it is excluded from the
  variables and dropped without being modelled.

- level:

  Controls multilevel decomposition when `actor` is supplied. The
  default is `NULL`, which performs no decomposition. Setting
  `"between"` estimates the network of person means, `"within"`
  estimates the network of deviations from those means, and `"both"`
  returns both networks together. Persons with a single row are left out
  of the within network, with a message.

- ...:

  Passes additional arguments to
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md).
  Supplying `method` is not allowed.

- gamma:

  Sets the EBIC hyperparameter that governs sparsity. The default is
  `0.5`. Larger values produce sparser networks.

- nlambda:

  Sets how many penalty values are evaluated along the path. The default
  is `100`. Changing it alters the grid resolution used to select the
  final penalty.

- cor_method:

  Chooses the correlation method passed to
  [`stats::cor()`](https://rdrr.io/r/stats/cor.html). The options are
  `"pearson"` (default), `"spearman"`, and `"kendall"`.

- predictability:

  Controls whether each node's predictability, defined as the R-squared
  of predicting the node from its neighbours before `threshold` is
  applied, is computed and stored. The default is `TRUE`. When enabled,
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
  draws this value as a ring around each node.

- metadata_cols:

  Lists columns to exclude from the variables. The default is `NULL`.
  Because association networks keep no metadata, these columns are
  dropped and stored metadata is `NULL`.

- group:

  Names a column used to split the data and fit one network per value.
  The default is `NULL`. Supplying it returns a grouped network object
  instead of a single network.

- scaling:

  Applies post-estimation weight rescaling in the order listed. The
  default is `NULL`, which leaves weights unscaled.

  - `"minmax"`: Rescales weights to `[0, 1]` across all cells for
    transition methods, or across non-zero weights into `(0, 1]` for
    other methods.

  - `"max"`: Divides weights by the largest absolute weight while
    keeping signs.

  - `"rank"`: Replaces non-zero weights with their ranks, starting at
    `1` for the smallest with ties averaged.

  - `"normalize"`: Scales each row so absolute weights sum to `1`, while
    keeping their signs. When the matrix becomes asymmetric, the network
    becomes directed, so both of a pair's values are kept.

  Zero weights remain zero under every option, and options can be
  combined, as in `c("rank", "minmax")`. `"minmax"` and `"rank"` read
  signed weights, so on a network with negative edges (`cor`, `pcor`,
  `glasso`, `ising`, `mgm`) every weight comes out positive and the most
  negative edge gets the lowest value. A partial correlation of `-0.10`
  among positive ones becomes a small positive weight.

- threshold:

  Sets edge weights whose absolute value is below this cutoff to zero.
  The default is `0`, which removes no edges. Filtering runs after
  `scaling`, so `scaling = "max"` with `threshold = 0.5` removes edges
  below half the largest weight.

- labels:

  Supplies replacement display labels applied after estimation as a
  two-column data frame (`name`, `label`), a named character vector, or
  a named list. The default is `NULL`. It updates node display labels,
  weight matrix dimension names, state names in the data, and initial
  names while keeping original names and unlisted entries unchanged.

- params:

  Supplies estimator options as a named list. The default is
  [`list()`](https://rdrr.io/r/base/list.html). Supported entries are
  `lambda.min.ratio` (default `0.01`), `penalize.diagonal` (default
  `FALSE`), `refit` (default `FALSE`, which re-estimates selected edges
  without penalty when `TRUE`), and `n`, the sample size when `data` is
  a correlation or covariance matrix. The network stores these settings,
  so the resampling functions re-estimate with them.

## Value

Returns a network object as produced by
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
or a grouped or multilevel network object when `group` or
`level = "both"` is requested.

## References

Friedman, J., Hastie, T., & Tibshirani, R. (2008). Sparse inverse
covariance estimation with the graphical lasso. *Biostatistics*, 9(3),
432-441.
[doi:10.1093/biostatistics/kxm045](https://doi.org/10.1093/biostatistics/kxm045)

Foygel, R., & Drton, M. (2010). Extended Bayesian information criteria
for Gaussian graphical models. *Advances in Neural Information
Processing Systems*, 23, 604-612.

## See also

[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
for every method,
[`build_pcor()`](https://pak.dynasite.org/Nestimate/reference/build_pcor.md)
for the unregularised network, and
[`boot_glasso()`](https://pak.dynasite.org/Nestimate/reference/boot_glasso.md)
and [`nct()`](https://pak.dynasite.org/Nestimate/reference/nct.md) for
inference.

## Examples

``` r
build_network(srl_strategies, method = "glasso")
#> Partial Correlation Network (EBICglasso) [undirected]
#>   Sample size: 250
#>   Weights: [0.020, 0.325]  |  +13 / -0 edges
#> 
#>   Strongest edges (10 of 13):
#>    from         to           weight
#>    Time_Mgmt    Effort_Reg   0.325 
#>    Monitoring   Evaluating   0.300 
#>    Elaboration  Organization 0.262 
#>    Planning     Monitoring   0.229 
#>    Elaboration  Rehearsal    0.158 
#>    Evaluating   Organization 0.154 
#>    Organization Rehearsal    0.152 
#>    Planning     Time_Mgmt    0.130 
#>    Planning     Evaluating   0.130 
#>    Evaluating   Effort_Reg   0.093  
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix.
#> 
#>   Predictability (R²):
#>   Monitoring    0.173  ████████████████████████████████████████
#>   Evaluating    0.173  ████████████████████████████████████████
#>   Organization  0.137  ████████████████████████████████
#>   Time_Mgmt     0.133  ███████████████████████████████
#>   Effort_Reg    0.122  ████████████████████████████
#>   Planning      0.119  ████████████████████████████
#>   Elaboration   0.115  ██████████████████████████
#>   Rehearsal     0.067  ███████████████
#>   Help_Seeking  0.006  █
#> 
#>   Gamma: 0.50  |  Lambda: 0.1319
build_glasso(srl_strategies)
#> Partial Correlation Network (EBICglasso) [undirected]
#>   Sample size: 250
#>   Weights: [0.020, 0.325]  |  +13 / -0 edges
#> 
#>   Strongest edges (10 of 13):
#>    from         to           weight
#>    Time_Mgmt    Effort_Reg   0.325 
#>    Monitoring   Evaluating   0.300 
#>    Elaboration  Organization 0.262 
#>    Planning     Monitoring   0.229 
#>    Elaboration  Rehearsal    0.158 
#>    Evaluating   Organization 0.154 
#>    Organization Rehearsal    0.152 
#>    Planning     Time_Mgmt    0.130 
#>    Planning     Evaluating   0.130 
#>    Evaluating   Effort_Reg   0.093  
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix.
#> 
#>   Predictability (R²):
#>   Monitoring    0.173  ████████████████████████████████████████
#>   Evaluating    0.173  ████████████████████████████████████████
#>   Organization  0.137  ████████████████████████████████
#>   Time_Mgmt     0.133  ███████████████████████████████
#>   Effort_Reg    0.122  ████████████████████████████
#>   Planning      0.119  ████████████████████████████
#>   Elaboration   0.115  ██████████████████████████
#>   Rehearsal     0.067  ███████████████
#>   Help_Seeking  0.006  █
#> 
#>   Gamma: 0.50  |  Lambda: 0.1319

build_glasso(srl_strategies, gamma = 0.75)
#> Partial Correlation Network (EBICglasso) [undirected]
#>   Sample size: 250
#>   Weights: [0.020, 0.325]  |  +13 / -0 edges
#> 
#>   Strongest edges (10 of 13):
#>    from         to           weight
#>    Time_Mgmt    Effort_Reg   0.325 
#>    Monitoring   Evaluating   0.300 
#>    Elaboration  Organization 0.262 
#>    Planning     Monitoring   0.229 
#>    Elaboration  Rehearsal    0.158 
#>    Evaluating   Organization 0.154 
#>    Organization Rehearsal    0.152 
#>    Planning     Time_Mgmt    0.130 
#>    Planning     Evaluating   0.130 
#>    Evaluating   Effort_Reg   0.093  
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix.
#> 
#>   Predictability (R²):
#>   Monitoring    0.173  ████████████████████████████████████████
#>   Evaluating    0.173  ████████████████████████████████████████
#>   Organization  0.137  ████████████████████████████████
#>   Time_Mgmt     0.133  ███████████████████████████████
#>   Effort_Reg    0.122  ████████████████████████████
#>   Planning      0.119  ████████████████████████████
#>   Elaboration   0.115  ██████████████████████████
#>   Rehearsal     0.067  ███████████████
#>   Help_Seeking  0.006  █
#> 
#>   Gamma: 0.75  |  Lambda: 0.1319
```
