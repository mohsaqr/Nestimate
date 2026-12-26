# Estimate a mixed graphical model (MGM)

`build_mgm()` estimates a mixed graphical model (MGM) for datasets that
mix continuous and categorical variables. It is a shorthand for calling
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
with `method = "mgm"`. Each edge represents the strength of the
interaction between two variables, estimated through penalised node-wise
regression with the penalty selected by EBIC (Haslbeck & Waldorp, 2020).
It needs the `glmnet` package.

## Usage

``` r
build_mgm(
  data,
  actor = NULL,
  level = NULL,
  lambdaGam = 0.25,
  ruleReg = c("AND", "OR"),
  metadata_cols = NULL,
  group = NULL,
  scaling = NULL,
  threshold = 0,
  labels = NULL,
  params = list(),
  ...
)
```

## Arguments

- data:

  A data frame containing the variables to model, with one row per
  observation and one column per variable. Variables may be continuous
  or categorical.

- actor:

  Identifies the column that names the person or entity behind each row.
  When `level` is supplied, the decomposition groups by this column;
  otherwise the column is excluded from the variables and dropped rather
  than modelled. The default is `NULL`.

- level:

  Specifies a multilevel decomposition when `actor` is supplied, using
  `"between"`, `"within"`, or `"both"` as in
  [`build_cor()`](https://pak.dynasite.org/Nestimate/reference/build_cor.md).
  The decomposition keeps numeric columns only. Passing a numeric vector
  instead gives one category count per modelled variable, with `1` for
  continuous variables; it is checked and kept for compatibility while
  the fit reads categories from the data. The default is `NULL`.

- lambdaGam:

  Sets the EBIC hyperparameter that controls model selection during
  penalised regression. The default is `0.25`. Changing it alters how
  strongly the criterion penalises extra edges.

- ruleReg:

  Controls how two node-wise regressions are combined when deciding
  whether an edge is retained. `"AND"` (the default) keeps an edge only
  when both regressions select it, whereas `"OR"` keeps an edge when
  either regression selects it.

- metadata_cols:

  Names columns to leave out of the modelled variables. Because
  association networks do not retain metadata, these columns are dropped
  and the `metadata` of the network is `NULL`. The default is `NULL`.

- group:

  Names a column used to split the data before estimation so that one
  network is returned per group value. The default is `NULL`.

- scaling:

  Applies post-estimation rescaling to edge weights in the order given,
  leaving zero weights at zero under every option. The default is `NULL`
  (no rescaling).

- threshold:

  Sets a numeric cutoff for the edge weights or mgm's rule for
  thresholding the regression coefficients, `"LW"` or `"none"`. A number
  (default `0`) zeroes weights whose absolute value falls below it after
  the fit while leaving mgm's `"LW"` rule active, so the default matches
  `threshold = "LW"`; `"none"` disables that rule, and a string
  threshold skips the numeric cutoff.

- labels:

  Supplies replacement display labels for nodes after estimation. It
  accepts a two-column data frame (`name`, `label`), a named character
  vector (`c(name = "label")`), or a named list, and unlisted nodes keep
  their original names everywhere. The default is `NULL`.

- params:

  Passes additional estimator settings as a named list that is stored on
  the returned network object. The default is
  [`list()`](https://rdrr.io/r/base/list.html).

- ...:

  Forwards extra arguments to
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md).
  Supplying `method` is not allowed.

## Value

Returns a network object as produced by
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
a grouped collection of network objects when `group` is supplied, or a
multilevel network object when `level = "both"`.

## Details

Factor and character columns are treated as categorical. An integer
column with at most 10 distinct values is also treated as categorical,
accompanied by a warning.

Missing values are imputed, not removed by pairwise deletion. Missing
continuous values are filled with the observed column mean, and missing
categorical values are filled with the modal level, preserving all rows.
This is what the psychnets package calls `na_method = "pairwise"`.

Rescaling options for `scaling` behave as follows:

- `"minmax"`: Rescales weights to `[0, 1]` across every cell for
  transition methods, or into `(0, 1]` across non-zero weights for other
  methods.

- `"max"`: Divides weights by the largest absolute weight while keeping
  their signs.

- `"rank"`: Replaces non-zero weights with their ranks (`1` for the
  smallest, with ties sharing the average rank).

- `"normalize"`: Scales rows so that absolute weights in each row sum to
  `1`, and when the matrix becomes asymmetric the network becomes
  directed, so both of a pair's values are kept.

`"minmax"` and `"rank"` read the signed weight, so on a network with
negative edges every weight comes out positive and the most negative
edge gets the lowest value. `"max"` and `"normalize"` preserve signs.
Options can be combined, such as `c("rank", "minmax")`.

When `labels` is provided, it updates node display labels, weight matrix
dimension names, states in `data`, and names of `initial`, while keeping
the original node identifiers in the node name field.

## References

Haslbeck, J. M. B., & Waldorp, L. J. (2020). mgm: Estimating
time-varying mixed graphical models in high-dimensional data. *Journal
of Statistical Software*, 93(8), 1-46.
[doi:10.18637/jss.v093.i08](https://doi.org/10.18637/jss.v093.i08)

## See also

[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
for every method;
[`build_ising()`](https://pak.dynasite.org/Nestimate/reference/build_ising.md)
for binary variables,
[`build_glasso()`](https://pak.dynasite.org/Nestimate/reference/build_glasso.md)
for continuous ones.

## Examples

``` r
if (requireNamespace("glmnet", quietly = TRUE)) {
  set.seed(1)
  mixed <- data.frame(x = rnorm(100), y = rnorm(100),
                      g = factor(sample(c("a", "b"), 100, TRUE)))
  build_network(mixed, method = "mgm")
  build_mgm(mixed)
}
#> Network (method: mgm) [undirected]
#> 
#>   No edges: every weight is zero.
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix.
```
