# Break one pair of a co-occurrence comparison into its parts

`cooccurrence_pair()` decomposes a single state pair from a
co-occurrence comparison so researchers can see why two groups differ or
agree. The share of units containing both states equals the product of
the prevalence of the two states and their unadjusted lift, and lift
itself depends on unit size. The function reports each component for
both groups alongside 2 x 2 tables for each unit size.

## Usage

``` r
cooccurrence_pair(x, a, b)

# S3 method for class 'net_bayes_cooc_pair'
print(x, ...)
```

## Arguments

- x:

  A co-occurrence comparison object returned by
  [`bayes_cooccurrence()`](https://pak.dynasite.org/Nestimate/reference/bayes_cooccurrence.md).
  It supplies the unit-level indicators, group labels, unit sizes, and
  pairwise results.

- a:

  The name of the first state in the pair to inspect. It must be one of
  the states in `x` and differ from `b`.

- b:

  The name of the second state in the pair to inspect. It must be one of
  the states in `x` and differ from `a`.

- ...:

  Ignored.

## Value

A list containing:

- `parts`: A data frame with the share of units with both states, the
  share with each state, the unadjusted lift, and the size-adjusted lift
  for each group, and the ratio between groups.

- `tables`: Named entries, one per non-empty unit size and group, each
  holding a 2 x 2 table with totals, expected count under independence,
  and lift.

Calling [`print()`](https://rdrr.io/r/base/print.html) displays both
summaries.

## Details

### Components and tables

For each group, `cooccurrence_pair()` computes the share of units with
both states, the share with `a`, the share with `b`, and the unadjusted
lift (`share_both / (share_a * share_b)`). It pairs those values with
the size-adjusted lift from `x` and their ratios between the two groups.
For every non-empty combination of unit size and group, it also builds a
2 x 2 table with totals, expected count under independence, and
observed-to-expected lift.

## References

Johnston, L. & Jendoubi, T. (2026). How Delivery Mode Reshapes Resource
Engagement: A Bayesian Differential Network Analysis. TNA Workshop 2026.

## See also

[`bayes_cooccurrence()`](https://pak.dynasite.org/Nestimate/reference/bayes_cooccurrence.md)

## Examples

``` r
# \donttest{
co <- bayes_cooccurrence(group_regulation_long, field = "Action", by = "Actor",
                         group = "Achiever", seed = 1)
cooccurrence_pair(co, "adapt", "synthesis")
#> Co-occurrence of adapt and synthesis: High vs Low (units of size 2 or more)
#> 
#>                                part  High   Low ratio
#>       Proportion of units with both 0.071 0.161 0.441
#>      Proportion of units with adapt 0.145 0.330 0.439
#>  Proportion of units with synthesis 0.276 0.327 0.844
#>                    Lift, unadjusted 1.774 1.492 1.189
#>        Lift, adjusted for unit size 1.326 1.170 1.133
#> 
#> Lift ratio, adjusted for unit size: 1.13 [0.97, 1.33]
#> 
#> 2 x 2 tables by unit size (rows: adapt; columns: synthesis)
#> 
#> size 2, High:  expected under independence 0, observed 0, lift -
#>          synthesis no synthesis Total
#> adapt            0            0     0
#> no adapt         2           45    47
#> Total            2           45    47
#> 
#> size 2, Low:  expected under independence 0, observed 0, lift 0.00
#>          synthesis no synthesis Total
#> adapt            0            1     1
#> no adapt         1           43    44
#> Total            1           44    45
#> 
#> size 3, High:  expected under independence 1, observed 3, lift 4.20
#>          synthesis no synthesis Total
#> adapt            3            2     5
#> no adapt         9           70    79
#> Total           12           72    84
#> 
#> size 3, Low:  expected under independence 0, observed 1, lift 2.64
#>          synthesis no synthesis Total
#> adapt            1            4     5
#> no adapt         4           57    61
#> Total            5           61    66
#> 
#> size 4, High:  expected under independence 0, observed 0, lift -
#>          synthesis no synthesis Total
#> adapt            0            0     0
#> no adapt         4           27    31
#> Total            4           27    31
#> 
#> size 4, Low:  expected under independence 0, observed 0, lift 0.00
#>          synthesis no synthesis Total
#> adapt            0            2     2
#> no adapt         2           31    33
#> Total            2           33    35
#> 
#> size 5, High:  expected under independence 0, observed 2, lift 4.80
#>          synthesis no synthesis Total
#> adapt            2            1     3
#> no adapt         3           30    33
#> Total            5           31    36
#> 
#> size 5, Low:  expected under independence 0, observed 0, lift 0.00
#>          synthesis no synthesis Total
#> adapt            0            2     2
#> no adapt         6           25    31
#> Total            6           27    33
#> 
#> size 6, High:  expected under independence 0, observed 0, lift 0.00
#>          synthesis no synthesis Total
#> adapt            0            4     4
#> no adapt         4           24    28
#> Total            4           28    32
#> 
#> size 6, Low:  expected under independence 1, observed 3, lift 2.83
#>          synthesis no synthesis Total
#> adapt            3            4     7
#> no adapt         2           24    26
#> Total            5           28    33
#> 
#> size 7, High:  expected under independence 1, observed 2, lift 2.92
#>          synthesis no synthesis Total
#> adapt            2            2     4
#> no adapt         4           27    31
#> Total            6           29    35
#> 
#> size 7, Low:  expected under independence 1, observed 1, lift 1.85
#>          synthesis no synthesis Total
#> adapt            1            4     5
#> no adapt         3           29    32
#> Total            4           33    37
#> 
#> size 8, High:  expected under independence 1, observed 3, lift 2.64
#>          synthesis no synthesis Total
#> adapt            3            2     5
#> no adapt         7           32    39
#> Total           10           34    44
#> 
#> size 8, Low:  expected under independence 1, observed 4, lift 2.69
#>          synthesis no synthesis Total
#> adapt            4            7    11
#> no adapt         1           25    26
#> Total            5           32    37
#> 
#> size 9, High:  expected under independence 1, observed 2, lift 2.24
#>          synthesis no synthesis Total
#> adapt            2            1     3
#> no adapt         9           25    34
#> Total           11           26    37
#> 
#> size 9, Low:  expected under independence 2, observed 2, lift 1.04
#>          synthesis no synthesis Total
#> adapt            2            5     7
#> no adapt         9           24    33
#> Total           11           29    40
#> 
#> size 10, High:  expected under independence 1, observed 2, lift 1.95
#>          synthesis no synthesis Total
#> adapt            2            5     7
#> no adapt         4           30    34
#> Total            6           35    41
#> 
#> size 10, Low:  expected under independence 5, observed 7, lift 1.37
#>          synthesis no synthesis Total
#> adapt            7           11    18
#> no adapt         8           27    35
#> Total           15           38    53
#> 
#> size 11-12, High:  expected under independence 2, observed 1, lift 0.58
#>          synthesis no synthesis Total
#> adapt            1            7     8
#> no adapt        12           40    52
#> Total           13           47    60
#> 
#> size 11-12, Low:  expected under independence 8, observed 11, lift 1.33
#>          synthesis no synthesis Total
#> adapt           11           19    30
#> no adapt        10           36    46
#> Total           21           55    76
#> 
#> size 13, High:  expected under independence 1, observed 3, lift 2.55
#>          synthesis no synthesis Total
#> adapt            3            2     5
#> no adapt         5           24    29
#> Total            8           26    34
#> 
#> size 13, Low:  expected under independence 3, observed 5, lift 1.67
#>          synthesis no synthesis Total
#> adapt            5            4     9
#> no adapt        10           26    36
#> Total           15           30    45
#> 
#> size 14, High:  expected under independence 0, observed 0, lift 0.00
#>          synthesis no synthesis Total
#> adapt            0            1     1
#> no adapt        10           27    37
#> Total           10           28    38
#> 
#> size 14, Low:  expected under independence 6, observed 7, lift 1.09
#>          synthesis no synthesis Total
#> adapt            7            7    14
#> no adapt        10           13    23
#> Total           17           20    37
#> 
#> size 15, High:  expected under independence 2, observed 4, lift 1.71
#>          synthesis no synthesis Total
#> adapt            4            3     7
#> no adapt         8           21    29
#> Total           12           24    36
#> 
#> size 15, Low:  expected under independence 4, observed 5, lift 1.41
#>          synthesis no synthesis Total
#> adapt            5            5    10
#> no adapt         6           15    21
#> Total           11           20    31
#> 
#> size 16, High:  expected under independence 2, observed 2, lift 1.04
#>          synthesis no synthesis Total
#> adapt            2            7     9
#> no adapt         7           26    33
#> Total            9           33    42
#> 
#> size 16, Low:  expected under independence 7, observed 7, lift 1.02
#>          synthesis no synthesis Total
#> adapt            7            8    15
#> no adapt        14           17    31
#> Total           21           25    46
#> 
#> size 17, High:  expected under independence 2, observed 2, lift 0.98
#>          synthesis no synthesis Total
#> adapt            2            7     9
#> no adapt         8           27    35
#> Total           10           34    44
#> 
#> size 17, Low:  expected under independence 5, observed 6, lift 1.11
#>          synthesis no synthesis Total
#> adapt            6            9    15
#> no adapt         7           14    21
#> Total           13           23    36
#> 
#> size 18-19, High:  expected under independence 3, observed 3, lift 0.94
#>          synthesis no synthesis Total
#> adapt            3            7    10
#> no adapt        21           44    65
#> Total           24           51    75
#> 
#> size 18-19, Low:  expected under independence 17, observed 17, lift 1.02
#>          synthesis no synthesis Total
#> adapt           17           13    30
#> no adapt        18           15    33
#> Total           35           28    63
#> 
#> size 20, High:  expected under independence 3, observed 5, lift 1.87
#>          synthesis no synthesis Total
#> adapt            5            4     9
#> no adapt         6           22    28
#> Total           11           26    37
#> 
#> size 20, Low:  expected under independence 8, observed 9, lift 1.10
#>          synthesis no synthesis Total
#> adapt            9            7    16
#> no adapt        10           11    21
#> Total           19           18    37
#> 
#> size 21, High:  expected under independence 3, observed 5, lift 1.99
#>          synthesis no synthesis Total
#> adapt            5            1     6
#> no adapt        13           24    37
#> Total           18           25    43
#> 
#> size 21, Low:  expected under independence 10, observed 12, lift 1.24
#>          synthesis no synthesis Total
#> adapt           12           11    23
#> no adapt         7           15    22
#> Total           19           26    45
#> 
#> size 22, High:  expected under independence 2, observed 5, lift 2.59
#>          synthesis no synthesis Total
#> adapt            5            0     5
#> no adapt        12           27    39
#> Total           17           27    44
#> 
#> size 22, Low:  expected under independence 7, observed 9, lift 1.23
#>          synthesis no synthesis Total
#> adapt            9            9    18
#> no adapt         4           10    14
#> Total           13           19    32
#> 
#> size 23, High:  expected under independence 8, observed 9, lift 1.15
#>          synthesis no synthesis Total
#> adapt            9            3    12
#> no adapt        21           13    34
#> Total           30           16    46
#> 
#> size 23, Low:  expected under independence 9, observed 10, lift 1.09
#>          synthesis no synthesis Total
#> adapt           10           12    22
#> no adapt        10           16    26
#> Total           20           28    48
#> 
#> size 24, High:  expected under independence 4, observed 5, lift 1.25
#>          synthesis no synthesis Total
#> adapt            5            5    10
#> no adapt         9           16    25
#> Total           14           21    35
#> 
#> size 24, Low:  expected under independence 8, observed 10, lift 1.18
#>          synthesis no synthesis Total
#> adapt           10            7    17
#> no adapt         8           11    19
#> Total           18           18    36
#> 
#> size 25, High:  expected under independence 8, observed 10, lift 1.26
#>          synthesis no synthesis Total
#> adapt           10            4    14
#> no adapt        15           15    30
#> Total           25           19    44
#> 
#> size 25, Low:  expected under independence 15, observed 18, lift 1.19
#>          synthesis no synthesis Total
#> adapt           18           10    28
#> no adapt         8           12    20
#> Total           26           22    48
#> 
#> size 26, High:  expected under independence 4, observed 3, lift 0.78
#>          synthesis no synthesis Total
#> adapt            3            6     9
#> no adapt        12           14    26
#> Total           15           20    35
#> 
#> size 26, Low:  expected under independence 15, observed 17, lift 1.12
#>          synthesis no synthesis Total
#> adapt           17            8    25
#> no adapt         8            8    16
#> Total           25           16    41
# }
```
