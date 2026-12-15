# Tidy and glance at the co-ranking of a self-organising map

[`tidy()`](https://generics.r-lib.org/reference/tidy.html) gives the
curves computed by
[`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md),
[`glance()`](https://generics.r-lib.org/reference/glance.html) their
summaries.

## Usage

``` r
# S3 method for class 'som_co_ranking'
tidy(x, ...)

# S3 method for class 'som_co_ranking'
glance(x, ...)
```

## Arguments

- x:

  an object of class `"som_co_ranking"` returned by
  [`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md).

- ...:

  not used.

## Value

[`tidy()`](https://generics.r-lib.org/reference/tidy.html) returns the
data frame of the curves, with columns `k`, `q_nx`, `lcmc`, `b_nx` and
`r_nx` (see
[`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md)).
[`glance()`](https://generics.r-lib.org/reference/glance.html) returns a
data frame with one row and columns `level`, `size` (the number of
points), `auc` (the area under \\R\_{NX}(K)\\ against \\\log K\\, its
mean with weights \\1/K\\ for \\K\\ from 1 to \\N - 2\\, or \\N - 1\\
with new data), `k_max` (the size of the neighbourhoods with the largest
\\LCMC\\) and `mean_b_nx` (the mean of \\B\_{NX}(K)\\ over all the
sizes).

## Examples

``` r
X <- scale(na.omit(countries[, 8:26]))
map <- fit(som_model(som_grid(8, 6, topology = "hexagonal")), X)
ranks <- co_ranking(map)
glance(ranks)
#>          level size       auc k_max  mean_b_nx
#> 1 observations  121 0.4123629    22 0.03022023
tail(tidy(ranks))
#>       k      q_nx         lcmc       b_nx      r_nx
#> 115 115 0.9700214 0.0116880265 0.03457354 0.2805126
#> 116 116 0.9748227 0.0081560115 0.03369838 0.2446803
#> 117 117 0.9803101 0.0053100939 0.03334855 0.2124038
#> 118 118 0.9855304 0.0021970475 0.03328043 0.1318229
#> 119 119 0.9922207 0.0005540508 0.03298195 0.0664861
#> 120 120 1.0000000 0.0000000000 0.03270710        NA
```
