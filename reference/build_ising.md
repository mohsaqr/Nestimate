# Estimate an Ising model

`build_ising()` estimates an Ising model of binary variables, providing
a shortcut for `build_network(method = "ising")`. Each edge represents
the conditional association between two variables given all others,
fitted by L1-penalised logistic regression with the penalty selected by
EBIC. The two estimates for each pair are combined into one undirected
weight following van Borkulo et al. (2014), and an absent edge means the
penalty removed it. The function requires the `glmnet` package.

## Usage

``` r
build_ising(
  data,
  actor = NULL,
  ...,
  gamma = 0.25,
  nlambda = 100L,
  rule = c("AND", "OR"),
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

  Supplies the binary variables as a data frame with one row per
  observation and one column per variable, containing only `0` and `1`.
  Non-numeric columns and any column named `rid` are excluded from the
  variables and dropped because association networks keep no metadata.
  Columns with non-syntactic names, all-missing columns, constant
  columns, and rows with missing values are dropped with a message,
  while fewer than 2 variables, fewer than 3 complete rows, or values
  other than `0` and `1` stop estimation.

- actor:

  Names an identifier column indicating whose observation each row
  records. The default is `NULL`. The column is excluded from the
  variables and dropped rather than modelled.

- ...:

  Passes additional arguments to
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md).
  The `method` argument cannot be supplied here.

- gamma:

  Sets the EBIC hyperparameter that governs penalty selection. The
  default is `0.25`. Larger values favour sparser networks.

- nlambda:

  Sets how many candidate L1 penalties are evaluated during regression.
  The default is `100`. Changing it alters the resolution of the penalty
  path.

- rule:

  Controls how the two regression estimates for a variable pair are
  combined into an undirected edge. The default is `"AND"`, which keeps
  an edge only when both regressions select it, whereas `"OR"` keeps an
  edge when either regression selects it.

- metadata_cols:

  Lists columns to exclude from the variables before estimation. The
  default is `NULL`. Because association networks keep no metadata,
  these columns are dropped and the returned network's `metadata` is
  `NULL`.

- group:

  Names a column used to split the data before estimation. The default
  is `NULL`. Supplying a column estimates one network per group value
  and returns a grouped network object.

- scaling:

  Specifies post-estimation rescaling applied to edge weights in the
  order given, with default `NULL` for no rescaling. Options are:

  - `"minmax"`: Rescales weights to `[0, 1]` across every cell for
    transition methods, or over non-zero weights into `(0, 1]` for other
    methods.

  - `"max"`: Divides weights by the largest absolute weight while
    keeping signs.

  - `"rank"`: Replaces non-zero weights with their ranks, starting at
    `1` for the smallest and averaging tied ranks.

  - `"normalize"`: Scales each row so absolute weights sum to `1` while
    keeping signs. When the matrix becomes asymmetric, the network
    becomes directed, so both of a pair's values are kept.

  Zero weights stay zero under every option, and options can be combined
  such as `c("rank", "minmax")`. `"minmax"` and `"rank"` read the signed
  weight, so on a network with negative edges (`cor`, `pcor`, `glasso`,
  `ising`, `mgm`) every weight comes out positive and the most negative
  edge gets the lowest value. A partial correlation of `-0.10` among
  positive ones becomes a small positive weight.

- threshold:

  Sets edge weights whose absolute value is below this cutoff to zero.
  The default is `0`, meaning no thresholding. Applying it after scaling
  removes weak edges, such as dropping edges below half the maximum
  weight when `scaling = "max"` and `threshold = 0.5`.

- labels:

  Supplies replacement display labels applied after estimation as a
  two-column data frame (`name`, `label`), a named character vector
  `c(name = "label")`, or a named list. The default is `NULL`. It
  updates node display labels, weight matrix dimension names, states in
  `data`, and names of `initial`, while keeping original node names and
  leaving unlisted nodes unchanged.

- params:

  Stores estimator settings as a named list, defaulting to
  [`list()`](https://rdrr.io/r/base/list.html). Resampling verbs reuse
  these stored settings when re-estimating the network.

## Value

A network object representing the estimated Ising model, or a grouped
network object when `group` is supplied, matching what
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
returns.

## References

van Borkulo, C. D., Borsboom, D., Epskamp, S., Blanken, T. F., Boschloo,
L., Schoevers, R. A., & Waldorp, L. J. (2014). A new method for
constructing networks from binary data. *Scientific Reports*, 4, 5918.
[doi:10.1038/srep05918](https://doi.org/10.1038/srep05918)

## See also

[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
for every method;
[`build_mgm()`](https://pak.dynasite.org/Nestimate/reference/build_mgm.md)
for mixed continuous and categorical variables.

## Examples

``` r
if (requireNamespace("glmnet", quietly = TRUE)) {
  set.seed(1)
  binary <- data.frame(matrix(rbinom(200, 1, 0.5), ncol = 5))
  build_network(binary, method = "ising")
  build_ising(binary, rule = "OR")
}
#> Ising Model Network [undirected]
#>   Sample size: 40
#> 
#>   No edges: every weight is zero.
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix.
#> 
#>   Gamma: 0.25  |  Rule: OR
#>   Thresholds: [-0.201, 0.405]
```
