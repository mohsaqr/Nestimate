# Draw a mosaic plot of transition or co-occurrence counts

`mosaic_plot()` draws a mosaic display of a contingency table and fills
each tile with its standardised residual under independence. Blue tiles
hold more cases than independence predicts, and red tiles hold fewer.
The function reads the transition or co-occurrence counts of a network
object or an HTNA network (see
[`as_htna()`](https://pak.dynasite.org/Nestimate/reference/as_htna.md)),
the state counts of each group in a grouped network, the cluster-level
or per-cluster counts of a multilevel cluster model from
[`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md),
or a contingency table or count matrix passed directly. A data frame in
long form is drawn as a plain marimekko chart of shares instead,
coloured by the stacked variable or the fill column, without residuals.

In a network mosaic, each column represents a target state with width
proportional to the transitions into it. The segments inside each column
represent the source states, stacked by their share of those
transitions. For a grouped network, columns represent groups and
segments represent states counted from each group's sequences, showing
how the state mix differs between groups. For a table or matrix, rows
form the columns of the mosaic and columns form the stacked segments. An
HTNA network orders its states by actor, with each state label set in
bold in its actor's colour.

The residuals show where counts depart from independence; they are not
tests of single cells. By default, residuals treat every transition or
state as an independent draw, even though transitions within one
sequence, student, or team are not independent. Setting `nested = TRUE`
accounts for that nesting, and `report = TRUE` adds the overall test to
the subtitle and prints it. To test edges or group differences, use
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md).
For a chi-square or Fisher test with Cramér's V on two variables of a
data frame, use
[`mosaic_analysis()`](https://pak.dynasite.org/Nestimate/reference/mosaic_analysis.md).

## Usage

``` r
mosaic_plot(x, ...)

# Default S3 method
mosaic_plot(x, ...)

# S3 method for class 'netobject'
mosaic_plot(
  x,
  xlab = NULL,
  ylab = NULL,
  range = NULL,
  top_angle = NULL,
  left_angle = NULL,
  residuals = c("permutation", "asymptotic"),
  n_perm = 500L,
  seed = NULL,
  values = FALSE,
  style = c("classic", "flat"),
  ...,
  nested = FALSE,
  nested_method = c("rao_scott", "donner_klar", "cmh", "gee", "glmm", "permutation",
    "gee_adjusted"),
  actor = NULL,
  report = FALSE
)

# S3 method for class 'htna'
mosaic_plot(
  x,
  xlab = NULL,
  ylab = NULL,
  range = NULL,
  top_angle = NULL,
  left_angle = NULL,
  residuals = c("permutation", "asymptotic"),
  n_perm = 500L,
  seed = NULL,
  values = FALSE,
  style = c("classic", "flat"),
  ...,
  nested = FALSE,
  nested_method = c("rao_scott", "donner_klar", "cmh", "gee", "glmm", "permutation",
    "gee_adjusted"),
  actor = NULL,
  report = FALSE
)

# S3 method for class 'mcml'
mosaic_plot(
  x,
  level = c("macro", "clusters"),
  xlab = NULL,
  ylab = NULL,
  range = NULL,
  top_angle = NULL,
  left_angle = NULL,
  residuals = c("permutation", "asymptotic"),
  n_perm = 500L,
  seed = NULL,
  ncol = 2L,
  values = FALSE,
  style = c("classic", "flat"),
  ...
)

# S3 method for class 'netobject_group'
mosaic_plot(
  x,
  xlab = NULL,
  ylab = NULL,
  range = NULL,
  top_angle = NULL,
  left_angle = NULL,
  residuals = c("permutation", "asymptotic"),
  n_perm = 500L,
  seed = NULL,
  ncol = 2L,
  values = FALSE,
  style = c("classic", "flat"),
  ...,
  nested = FALSE,
  nested_method = c("rao_scott", "donner_klar", "cmh", "gee", "glmm", "permutation",
    "gee_adjusted"),
  actor = NULL,
  report = FALSE
)

# S3 method for class 'table'
mosaic_plot(
  x,
  xlab = "Row",
  ylab = "Column",
  range = NULL,
  top_angle = NULL,
  left_angle = NULL,
  residuals = c("permutation", "asymptotic"),
  n_perm = 500L,
  seed = NULL,
  values = FALSE,
  style = c("classic", "flat"),
  ...,
  nested = FALSE,
  nested_method = c("rao_scott", "donner_klar", "cmh", "gee", "glmm", "permutation",
    "gee_adjusted"),
  report = FALSE
)

# S3 method for class 'matrix'
mosaic_plot(x, ...)

# S3 method for class 'array'
mosaic_plot(x, ...)

# S3 method for class 'data.frame'
mosaic_plot(
  x,
  x_var,
  y_var,
  weight,
  fill = "y",
  colors = NULL,
  show_labels = TRUE,
  label_size = 3.5,
  xlab = NULL,
  ylab = NULL,
  ...
)
```

## Arguments

- x:

  The object to draw, such as a network, grouped network, multilevel
  cluster model, HTNA network, two-way contingency table, three-way
  table with the actors as the third dimension, numeric count matrix, or
  long-form data frame. A model or group model from the tna package is
  first rebuilt as a network from its own sequences via
  [`as_netobject()`](https://pak.dynasite.org/Nestimate/reference/as_netobject.md).

- ...:

  Styling arguments forwarded when `style = "flat"` for a network,
  table, or matrix; unknown names are rejected. For a data frame or a
  multilevel cluster model with `style = "classic"`, unused arguments
  are rejected; other methods ignore them with a warning.

- xlab, ylab:

  Axis titles for the plot. Network and multilevel cluster methods omit
  them by default (`NULL`), tables and matrices default to `"Row"` and
  `"Column"`, and data frames default to `x_var` and `"Proportion"`.
  They are not drawn when `style = "flat"`.

- range:

  Two increasing numbers giving the lower and upper bounds of the
  residual colour scale; values outside the range clamp to the end
  colours. The default `NULL` uses a symmetric range from `-M` to `M`,
  where `M` is the largest absolute residual (at least `1`), so no tile
  is clipped. Passing `c(-4, 4)` matches the display in `tna`.

- top_angle, left_angle:

  Rotation angles in degrees for column labels on top and segment labels
  on the left. The default `NULL` uses `90` when an axis has more than
  three levels and `0` otherwise. Neither is used with `style = "flat"`
  or for per-cluster multilevel panels.

- residuals:

  Method for computing standardised residuals. `"permutation"` (default)
  shuffles one variable's labels against the other `n_perm` times while
  keeping both margins fixed, returning `(observed - mean) / sd` per
  cell (or `0` when a cell never varies), which does not rely on large
  expected counts and so suits sparse tables. `"asymptotic"` returns
  adjusted residuals from
  [`stats::chisq.test()`](https://rdrr.io/r/stats/chisq.test.html),
  `(O - E) / sqrt(E * (1 - p_row) * (1 - p_col))`, as in `vcd` and
  `tna`; it applies only when `nested = FALSE` and is ignored with a
  warning when `nested = TRUE`.

- n_perm:

  Number of shuffles for `residuals = "permutation"`, at least `2`. The
  default is `500`; use `1000` or more for stable tail values.

- seed:

  Random seed for reproducible shuffles without altering the session's
  random stream. The default is `NULL`; it is ignored with
  `residuals = "asymptotic"` and also fixes shuffles for
  `nested_method = "permutation"`.

- values:

  Controls whether each tile's residual is printed inside it to one
  decimal place (`FALSE` by default). In `"classic"` style, text is
  white when the absolute residual exceeds `1.5` and dark grey
  otherwise. In `"flat"` style, text is white above `0.55` of the
  largest absolute residual, and tiles too small for a label stay blank.

- style:

  Visual layout of the mosaic. `"classic"` (default) draws
  black-bordered tiles with axis labels, whereas `"flat"` matches
  [`mosaic_analysis()`](https://pak.dynasite.org/Nestimate/reference/mosaic_analysis.md)
  with white gutters, side labels, no axes, and a ColorBrewer red-blue
  scale. It accepts styling options such as `tile_label`,
  `col_label_side`, `row_label_side`, `legend_position`, `legend_size`,
  and `label_size` in `...`. A multilevel cluster model with
  `level = "clusters"` and multiple panels falls back to `"classic"`
  with a message, and an HTNA network drawn in `"flat"` style loses
  actor-coloured labels with a warning.

- nested:

  Indicates whether counts are nested within actors, such as transitions
  in sequences or sequences in students or teams (`FALSE` by default).
  When `TRUE`, residuals come from `nested_method`.

- nested_method:

  Nesting adjustment used when `nested = TRUE`: `"rao_scott"` (default),
  `"donner_klar"`, `"cmh"`, `"gee"`, `"glmm"`, `"permutation"`, or
  `"gee_adjusted"`. Methods that cannot fit the design are rejected.

- actor:

  For a network or grouped network with `nested = TRUE`, `NULL`
  (default) treats each sequence as its own actor. A column name from
  network metadata (such as `"Actor"` or a team column) pools sequences
  sharing that value, and multiple names define nested levels from
  outermost to innermost (`"glmm"` models each level; other methods
  reduce to the outermost). Missing column names are rejected, and both
  `actor` and `nested_method` are ignored with a warning when
  `nested = FALSE`.

- report:

  Controls whether the overall test is added as the plot subtitle and
  printed as a one-row data frame matching
  [`mosaic_test()`](https://pak.dynasite.org/Nestimate/reference/mosaic_test.md)
  without `note` (`FALSE` by default). It uses `nested_method` when
  `nested = TRUE` and Pearson's chi-square otherwise, and is not
  available for multilevel cluster models.

- level:

  For a multilevel cluster model, `"macro"` (default) draws one mosaic
  of cluster-by-cluster counts, while `"clusters"` draws a faceted panel
  per cluster on a shared residual scale.

- ncol:

  Number of panel columns when `level = "clusters"` for a multilevel
  cluster model (`2` by default). The grouped network method accepts it
  without using it for its single mosaic.

- x_var, y_var, weight:

  For a data frame, the column defining column widths, the column
  defining stacked segment shares, and the column holding row weights
  such as counts. Factor levels keep their order, or characters sort
  alphabetically; passing these (or `fill`, `colors`, `show_labels`, or
  `label_size` outside `"flat"`) for other inputs is rejected.

- fill:

  For a data frame, `"y"` (default) colours segments by `y_var`, while
  another column name maps that column's first value per cell to the
  fill.

- colors:

  Fill colours for a data frame with `fill = "y"`, either an unnamed
  vector of at least one colour per level or a named lookup such as
  `c(plan = "#0072B2")`. Unnamed levels receive Okabe-Ito colours in
  level order while skipping any colour already assigned to named
  levels, so name every level whose colour must stay fixed; defaults to
  `NULL` (recycled Okabe-Ito palette).

- show_labels, label_size:

  For a data frame, `show_labels` prints each segment's percentage
  inside it (`TRUE` by default; segments under `4%` stay unlabelled),
  and `label_size` sets text size (`3.5` by default, also sizing
  flat-mosaic tile labels).

## Value

A `ggplot` object with one rectangle per cell (omitting empty cells in
flat and data-frame mosaics), filled by standardised residual or by
category for a data frame. Print it to render, or add `ggplot2` layers
and themes. A multilevel cluster model with `level = "clusters"` returns
one faceted `ggplot` sharing a fill scale. Other classes of input are
not accepted.

## Details

A mosaic display requires counts rather than probabilities. A network is
read from the transition counts stored at estimation, or else from its
weights when the method counts (such as `"frequency"`) without scaling,
thresholding, or weighting, or else from first-order transitions
recounted from its sequences. A network without a recorded method uses
whole-number weights. A grouped network is counted from each group's
sequences or from integer column sums of its weights. A single network
lacking these counts, such as an association network (`cor`, `pcor`,
`glasso`, `ising`, `mgm`), cannot be drawn.

A co-occurrence network (`method = "co_occurrence"`) is undirected and
stores each unordered pair in mirrored cells plus same-state pairs on
the diagonal. Its mosaic uses the table of unordered pairs, each pair
counted once and split evenly across mirrored cells (so a cell can hold
a half; Newman, 2003). Residuals compare observed pairs against random
re-pairing of pair ends, which keeps how often each state ends a pair:
`"permutation"` shuffles ends `n_perm` times, and `"asymptotic"` gives
multinomial Hardy-Weinberg residuals (Guo & Thompson, 1992). Because
pairs within a sequence share positions, `report = TRUE` or
`nested = TRUE` is rejected, as is any mosaic of an undirected network
whose diagonal stores state occurrences rather than pairs. These are
windowed or one-hot co-occurrence networks, `"wtna_cooccurrence"`, and
[`cooccurrence()`](https://pak.dynasite.org/Nestimate/reference/cooccurrence.md).

A grouped network must contain sequence networks rather than association
networks. A multilevel cluster model is counted layer by layer like a
network; a single-state cluster is omitted from per-cluster panels with
a warning, and every other cluster must hold at least one transition.
Empty rows or columns have no asymptotic residuals and are drawn at `0`,
while other cells keep theirs. Geometry and asymptotic residuals follow
[`tna::plot_mosaic()`](https://sonsoles.me/tna/reference/plot_mosaic.html)
under a distinct name so both packages can be attached.

### Nested data

Without `nested = TRUE`, network counts are pooled across sequences.
With `nested = TRUE`, the counts are taken sequence by sequence, as the
network counted them, summed within `actor` groups (each sequence by
default) and passed to `nested_method`. When `report = TRUE`, the
subtitle reports the test name, statistic, degrees of freedom, p-value,
actor count, and design effect or intracluster correlation when
available. Source state acts as predictor and target as response for a
network; group acts as predictor and state as response for a grouped
network.

- `"rao_scott"` (default): Rao-Scott second-order corrected chi-square
  as an F statistic with fractional degrees of freedom (as in
  `survey::svychisq()`).

- `"donner_klar"`: Pearson's chi-square divided by the cluster-size
  inflation factor `1 + (m - 1) * rho`, requiring one variable constant
  within each cluster, as the group of a grouped network.

- `"cmh"`: Generalised Cochran-Mantel-Haenszel test stratified by
  cluster, requiring both variables to vary within clusters, as the
  states of a network.

- `"gee"`: Wald chi-square from a marginal model with identity link,
  independence working correlation, and cluster-robust covariance.

- `"glmm"`: Wald chi-square on the interaction of a log-linear Poisson
  mixed model with cluster random effects at every `actor` level;
  requires `lme4`.

- `"gee_adjusted"`: Bias-reduced cluster-robust Wald statistic expressed
  as an F statistic with estimated denominator degrees of freedom.

- `"permutation"`: Pearson's chi-square compared against `10,000`
  shuffles of whole actors across levels of the cluster-constant
  variable, fixed by `seed`.

See Nested data in
[`mosaic_analysis()`](https://pak.dynasite.org/Nestimate/reference/mosaic_analysis.md)
for full method and residual details. `nested = TRUE` requires
per-sequence counts from `"relative"` or `"frequency"` networks (or
grouped networks) that sum to the drawn table; other cases are rejected,
and multilevel cluster models do not accept `nested`. Tables, matrices,
or arrays with three dimensions (`rows x columns x actors`) require
`nested = TRUE` and draw the summed table; two-way tables with
`nested = TRUE` are rejected. Undefined residuals are drawn at `0`, and
[`mosaic_test()`](https://pak.dynasite.org/Nestimate/reference/mosaic_test.md)
tabulates all methods side by side.

## References

Friendly, M. (1994). Mosaic displays for multi-way contingency tables.
*Journal of the American Statistical Association*, 89(425), 190-200.
[doi:10.1080/01621459.1994.10476460](https://doi.org/10.1080/01621459.1994.10476460)

Guo, S. W., & Thompson, E. A. (1992). Performing the exact test of
Hardy-Weinberg proportion for multiple alleles. *Biometrics*, 48(2),
361-372. [doi:10.2307/2532296](https://doi.org/10.2307/2532296)

Newman, M. E. J. (2003). Mixing patterns in networks. *Physical Review
E*, 67(2), 026126.
[doi:10.1103/PhysRevE.67.026126](https://doi.org/10.1103/PhysRevE.67.026126)

Rao, J. N. K., & Scott, A. J. (1984). On chi-squared tests for multiway
contingency tables with cell proportions estimated from survey data.
*The Annals of Statistics*, 12(1), 46-60.
[doi:10.1214/aos/1176346391](https://doi.org/10.1214/aos/1176346391)

Donner, A., & Klar, N. (1994). Methods for comparing event rates in
intervention studies when the unit of allocation is a cluster. *American
Journal of Epidemiology*, 140(3), 279-289.
[doi:10.1093/oxfordjournals.aje.a117247](https://doi.org/10.1093/oxfordjournals.aje.a117247)

Landis, J. R., Heyman, E. R., & Koch, G. G. (1978). Average partial
association in three-way contingency tables: A review and discussion of
alternative tests. *International Statistical Review*, 46(3), 237-254.
[doi:10.2307/1402373](https://doi.org/10.2307/1402373)

Liang, K.-Y., & Zeger, S. L. (1986). Longitudinal data analysis using
generalized linear models. *Biometrika*, 73(1), 13-22.
[doi:10.1093/biomet/73.1.13](https://doi.org/10.1093/biomet/73.1.13)

## See also

[`mosaic_analysis()`](https://pak.dynasite.org/Nestimate/reference/mosaic_analysis.md),
[`mosaic_test()`](https://pak.dynasite.org/Nestimate/reference/mosaic_test.md),
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md),
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md),
[`as_netobject()`](https://pak.dynasite.org/Nestimate/reference/as_netobject.md)

## Examples

``` r
data(group_regulation_long, package = "Nestimate")
net <- build_network(group_regulation_long, method = "frequency",
                     format = "long", actor = "Actor", action = "Action",
                     order = "Time")
mosaic_plot(net, seed = 1)


# Transitions are nested in students' sequences, students in teams:
mosaic_plot(net, nested = TRUE, actor = "Group", report = TRUE)
#>     method      test statistic       df      df2 p_value     n clusters
#>  rao_scott Rao-Scott  227.7646 39.41762 7844.106       0 25533      200
#>  design_effect icc
#>       1.058882  NA


# A tidy data frame: columns by group, segments by state
df <- data.frame(
  group = rep(c("A", "B", "C"), each = 3),
  state = rep(c("s1", "s2", "s3"), 3),
  count = c(10, 5, 2,  7, 8, 3,  4, 6, 12)
)
mosaic_plot(df, x_var = "group", y_var = "state", weight = "count")
```
