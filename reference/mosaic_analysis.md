# Test and draw the association of two categorical variables

`mosaic_analysis()` tests whether two categorical columns of a data
frame are associated and draws the result as a mosaic. It builds a
contingency table of the two variables, drops categories with fewer than
`min_count` rows, and runs a test of independence. For unnested data, it
runs a Pearson chi-square test or a Fisher exact test. It computes
Cramer's V with an effect-size label, and builds a flat mosaic in which
tile area shows cell count and tile fill shows the standardised
residual. It also returns a per-cell data frame with one row per cell.

The p-value tests the null hypothesis that the two variables are
independent. In large samples, almost any departure reaches statistical
significance, so read Cramer's V to judge the size of the association.
The label uses Cohen's (1988) thresholds for `k - 1` (Cohen's w divided
by the square root of `k - 1`), where `k` is the smaller of the row and
column counts after dropping sparse categories (not the test degrees of
freedom `(rows - 1) * (columns - 1)`):

- `0.10`, `0.30`, and `0.50` for small, medium, and large when
  `k - 1 = 1`

- `0.07`, `0.21`, and `0.35` when `k - 1 = 2`

- `0.06`, `0.17`, and `0.29` when `k - 1 = 3`

- `0.05`, `0.15`, and `0.25` when `k - 1` is `4` or more

A value below the small threshold receives the label `"negligible"`.
Standardised residuals are roughly standard normal under independence,
so values beyond about plus or minus `2` mark cells with more or fewer
rows than independence predicts. With many cells, some residuals cross
that threshold by chance.

## Usage

``` r
mosaic_analysis(
  data,
  var1,
  var2,
  min_count = 10L,
  test = c("chisq", "fisher"),
  percentage_base = c("total", "row", "column"),
  tile_label = c("count", "percent", "residual", "category", "none"),
  title = "",
  ...,
  nested = FALSE,
  nested_method = c("rao_scott", "donner_klar", "cmh", "gee", "glmm", "permutation",
    "gee_adjusted"),
  actor = NULL,
  report = FALSE
)

# S3 method for class 'mosaic_analysis'
plot(x, ...)

# S3 method for class 'mosaic_analysis'
print(x, ...)

# S3 method for class 'mosaic_analysis'
summary(object, ...)
```

## Arguments

- data:

  A data frame containing `var1` and `var2`. Rows missing values on
  either variable (or on `actor` columns) are removed before filtering.
  The function stops if `var1` or `var2` is missing from `data` or if no
  complete rows remain.

- var1:

  The name of the first variable, drawn as the columns of the mosaic.
  Column width reflects its marginal share in the filtered table.

- var2:

  The name of the second variable, stacked within each column.

- min_count:

  The minimum number of rows required to keep a category. Categories of
  either variable below this count in the full complete-case table are
  dropped in one pass before testing, with default `10L`. If fewer than
  two categories remain on either axis, the function stops.

- test:

  The test reported when `nested = FALSE`, defaulting to `"chisq"` for
  Pearson's chi-square test. `"fisher"` requests Fisher's exact test,
  which is exact for 2 by 2 tables and uses 10,000 simulated tables
  otherwise (so the p-value depends on the random seed and cannot fall
  below `1 / 10001`). Cramer's V and the residuals always come from
  Pearson's chi-square without Yates' continuity correction; the
  chi-square test reported for a 2 by 2 table keeps the correction.
  Supplying `test` when `nested = TRUE` triggers a warning and is
  ignored.

- percentage_base:

  Controls the denominator for `pct` in `counts` and for `"percent"`
  tile labels. `"total"` (default) uses the full filtered table, `"row"`
  uses each level of `var1`, and `"column"` uses each level of `var2`.

- tile_label:

  Controls the text printed inside each mosaic tile. Options are
  `"count"` (default), `"percent"`, `"residual"`, `"category"` (the
  `var2` level), and `"none"`.

- title:

  The plot title, defaulting to `""` for no title.

- ...:

  Extra styling options for the flat mosaic or for
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). Accepted
  names are:

  - Labels: `col_label_side`, `row_label_side`, `col_label_angle`,
    `row_label_angle`, `label_size`, `min_label_h`, `min_label_w`

  - Legend: `show_legend`, `legend_position`, `legend_size`,
    `legend_title`

  - Fill: `range`, `palette` (defaulting to the ColorBrewer RdBu ramp)

  - Override: `pct_base`, which overrides `percentage_base` in the plot
    only Column labels rotate vertically when more than six columns are
    present, and `col_label_angle` sets a custom angle. Any other name
    in `...` stops the call. In
    [`plot()`](https://rdrr.io/r/graphics/plot.default.html), these
    options, `title`, and `tile_label` override stored settings; in
    [`print()`](https://rdrr.io/r/base/print.html) and
    [`summary()`](https://rdrr.io/r/base/summary.html), they are
    ignored.

- nested:

  Controls whether rows are treated as clustered within actors (`TRUE`)
  or as independent observations (`FALSE`, default). Setting
  `nested = TRUE` switches the reported test to `nested_method` and
  requires `actor`.

- nested_method:

  Selects the clustered test when `nested = TRUE`: `"rao_scott"`
  (default), `"donner_klar"`, `"cmh"`, `"gee"`, `"glmm"`,
  `"permutation"`, or `"gee_adjusted"`. `"glmm"` requires the `lme4`
  package. If a method cannot run on the design, the call stops.

- actor:

  Column name or character vector of column names identifying clusters
  when `nested = TRUE`, ordered from outermost to innermost (for
  example, `c("Group", "Actor")`). Supplying `actor` or `nested_method`
  when `nested = FALSE` triggers a warning and ignores them.

- report:

  Controls whether the test summary is added as the plot subtitle and
  printed during construction as a one-row data frame with the columns
  of
  [`mosaic_test()`](https://pak.dynasite.org/Nestimate/reference/mosaic_test.md)
  except `note` (`TRUE` or `FALSE`, default). The test always appears in
  `stats` and in [`print()`](https://rdrr.io/r/base/print.html).

- x:

  A fitted result object passed to
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or
  [`print()`](https://rdrr.io/r/base/print.html).

- object:

  A fitted result object passed to
  [`summary()`](https://rdrr.io/r/base/summary.html).

## Value

A result object containing the mosaic, tables, and test metadata.
Calling [`print()`](https://rdrr.io/r/base/print.html) displays the
sample size, test summary, Cramer's V with its label, and dropped
categories, then returns the object invisibly. Calling
[`summary()`](https://rdrr.io/r/base/summary.html) returns `counts` with
a one-row test summary attached as the `"stats"` attribute. Calling
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
mosaic with any supplied overrides and returns the plot invisibly.

- `plot`: The flat mosaic plot. Building the object does not draw it.

- `counts`: A data frame with one row per `(var1, var2)` cell containing
  the two variable columns, `observed`, `expected` (rounded to 3
  decimals), `residual` (the standardised residual, or the nested test's
  residual, rounded to 3 decimals, `NA` where undefined and drawn at
  `0`), and `pct` (rounded to 2 decimals on `percentage_base`).

- `stats`: A one-row data frame with `test`, `statistic` (rounded to 3
  decimals), `df`, `p_value` (4 significant digits), `cramers_v`
  (rounded to 3 decimals), `effect_size`, and `n`. For Fisher's exact
  test, `statistic` and `df` are `NA`. When `nested = TRUE`, `df` is
  rounded to 3 decimals, `df2` (the denominator degrees of freedom of an
  F statistic, rounded to 1 decimal, `NA` for the other tests) follows
  `df`, and `clusters`, `design_effect`, and `icc` (rounded to 3
  decimals) follow `n`; when `nested = FALSE`, those four columns are
  absent.

- `test`: The test result object for unnested tests, or `NULL` for
  nested tests.

- `actor`: Present only when `nested = TRUE`, holding the `actor` column
  names.

- `cramers_v`, `effect_size`: Unrounded Cramer's V (from uncorrected
  Pearson chi-square so a perfect 2 by 2 table equals `1`) and its
  effect-size label.

- `table`: The filtered contingency table.

- `removed`: A list with `var1` and `var2` naming the dropped
  categories.

- `n_original`, `n_filtered`: Complete-case row counts before and after
  dropping sparse categories.

- `vars`: Named character vector of the two variable names.

- `plot_parts`, `plot_args`: Stored residual matrix, table, optional
  subtitle, and styling arguments used by
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Details

### Nested data

Standard Pearson tests assume every row is independent. When
observations repeat inside learners, classrooms, or other clusters, set
`nested = TRUE` and supply `actor`. Each method below computes a
cluster-aware test and a residual matrix used to fill the mosaic.

- `"rao_scott"`: Applies Rao-Scott second-order adjustment to
  chi-square, reported as an F statistic with fractional degrees of
  freedom (as `survey::svychisq()`). `design_effect` is the mean
  generalised design effect, and each cell residual is the standardised
  residual divided by the square root of that cell's design effect.

- `"donner_klar"`: Divides Pearson's chi-square within each group by
  `1 + (m - 1) * rho`, where `m` is the cluster size and `rho` (`icc`)
  is the ANOVA intracluster correlation of the variable that varies
  within clusters. One variable must be constant within each cluster,
  and residuals divide the standardised residual by the square root of
  the group factor.

- `"cmh"`: Runs a generalised Cochran-Mantel-Haenszel test that treats
  each cluster as a stratum. Both variables must vary within clusters,
  and residuals equal summed observed minus expected counts over the
  square root of summed hypergeometric variances.

- `"gee"`: Fits a marginal model for `var2` given `var1` with an
  identity link and independence working correlation, using a
  cluster-robust sandwich covariance and Wald chi-square on
  `(rows - 1) * (columns - 1)` degrees of freedom. Residuals divide the
  share of `var2` within a `var1` level minus the pooled share by its
  cluster-robust standard error.

- `"glmm"`: Fits a log-linear Poisson mixed model of cluster-by-cell
  counts with random intercepts for cluster-by-`var1` and
  cluster-by-`var2` at every `actor` level (`lme4::glmer(nAGQ = 0)`),
  reporting a Wald chi-square on the interaction. Residuals divide
  observed minus expected counts under independence by their
  cluster-robust standard error.

- `"gee_adjusted"`: Applies the bias-reduced (`CR2`) cluster-robust
  covariance of Bell and McCaffrey (2002) to the `"gee"` test, reported
  as an F statistic with estimated denominator degrees of freedom
  (Pustejovsky and Tipton 2018). Residuals match `"gee"`.

- `"permutation"`: Compares Pearson's chi-square against 10,000
  permutations of whole actors across levels of the variable that is
  constant within actors, so the p-value depends on the random seed.
  `df` is `NA`, `design_effect` is the mean permuted statistic divided
  by `(rows - 1) * (columns - 1)`, and residuals are each cell count
  minus its permutation mean, divided by its permutation standard
  deviation.

When `actor` has multiple columns, methods other than `"glmm"` use the
first (outermost) column. Regardless of the test chosen, Cramer's V
stays the pooled-table effect size.

### Plotting and redrawing

Constructing the object builds the plot without drawing it on the active
device. [`plot()`](https://rdrr.io/r/graphics/plot.default.html) redraws
the flat mosaic from the stored table and residuals so you can change
styling arguments without re-running the test. Undefined clustered
residuals are replaced by `0` when drawn.

## References

Cohen, J. (1988). *Statistical power analysis for the behavioral
sciences* (2nd ed.). Lawrence Erlbaum.

Rao, J. N. K., & Scott, A. J. (1984). On chi-squared tests for multiway
contingency tables with cell proportions estimated from survey data.
*The Annals of Statistics*, 12(1), 46-60.
[doi:10.1214/aos/1176346391](https://doi.org/10.1214/aos/1176346391)

Donner, A., & Klar, N. (1994). Methods for comparing event rates in
intervention studies when the unit of allocation is a cluster. *American
Journal of Epidemiology*, 140(3), 279-289.
[doi:10.1093/oxfordjournals.aje.a117247](https://doi.org/10.1093/oxfordjournals.aje.a117247)

Gail, M. H., Mark, S. D., Carroll, R. J., Green, S. B., & Pee, D.
(1996). On design considerations and randomization-based inference for
community intervention trials. *Statistics in Medicine*, 15(11),
1069-1092.

Bell, R. M., & McCaffrey, D. F. (2002). Bias reduction in standard
errors for linear regression with multi-stage samples. *Survey
Methodology*, 28(2), 169-181.

Pustejovsky, J. E., & Tipton, E. (2018). Small-sample methods for
cluster-robust variance estimation and hypothesis testing in fixed
effects models. *Journal of Business & Economic Statistics*, 36(4),
672-683.
[doi:10.1080/07350015.2016.1247004](https://doi.org/10.1080/07350015.2016.1247004)

Phipson, B., & Smyth, G. K. (2010). Permutation p-values should never be
zero: Calculating exact p-values when permutations are randomly drawn.
*Statistical Applications in Genetics and Molecular Biology*, 9(1),
Article 39.
[doi:10.2202/1544-6115.1585](https://doi.org/10.2202/1544-6115.1585)

Landis, J. R., Heyman, E. R., & Koch, G. G. (1978). Average partial
association in three-way contingency tables: A review and discussion of
alternative tests. *International Statistical Review*, 46(3), 237-254.
[doi:10.2307/1402373](https://doi.org/10.2307/1402373)

Liang, K.-Y., & Zeger, S. L. (1986). Longitudinal data analysis using
generalized linear models. *Biometrika*, 73(1), 13-22.
[doi:10.1093/biomet/73.1.13](https://doi.org/10.1093/biomet/73.1.13)

Agresti, A. (2013). *Categorical data analysis* (3rd ed.), chapter 13.
Wiley.

## See also

`mosaic_plot` for the network/table mosaic (which also accepts
`style = "flat"`); `mosaic_test` for every test, clustered or not, side
by side in one table.

## Examples

``` r
data(group_regulation_long, package = "Nestimate")
res <- mosaic_analysis(group_regulation_long, "Course", "Action",
                       min_count = 20)
res
#> Mosaic analysis: Course x Action
#>   N = 27533 (filtered from 27533); table 3 x 9
#>   Chi-square: X2 = 233.560, df = 16, p < 2.2e-16
#>   Cramer's V = 0.065 (negligible)
head(summary(res))
#>   Course   Action observed expected residual  pct
#> 1      A    adapt      140  249.303   -9.430 0.51
#> 2      B    adapt      261  193.688    6.059 0.95
#> 3      C    adapt      153  111.009    4.502 0.56
#> 4      A cohesion      923  827.560    4.631 3.35
#> 5      B cohesion      590  642.945   -2.680 2.14
#> 6      C cohesion      326  368.495   -2.563 1.18
# \donttest{
plot(res, tile_label = "percent")


# Actions are nested in students: Rao-Scott test by student
nested <- mosaic_analysis(group_regulation_long, "Course", "Action",
                          nested = TRUE, actor = "Actor")
nested
#> Mosaic analysis: Course x Action
#>   N = 27533 (filtered from 27533); table 3 x 9
#>   Rao-Scott: F(13.45, 26887.5) = 14.99, p < 1e-16; 2000 actors, design effect 0.97
#>   Actor: Actor
#>   Cramer's V = 0.065 (negligible)
# }
```
