# Trustworthiness and continuity of a self-organising map

`trustworthiness()` measures how a fitted self-organising map preserves
the neighbourhoods of the observations, seen as a projection of the data
onto the prior structure (Venna and Kaski, 2001): each observation is
placed at its unit.

## Usage

``` r
trustworthiness(object, k = NULL)
```

## Arguments

- object:

  a fitted map, an object of class `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)), which must
  have kept its training data (`keep_data = TRUE`, the default).

- k:

  the sizes of the neighbourhoods, whole numbers between 1 and half the
  number of observations (by default, the sizes up to 20 or the largest
  possible size).

## Value

A data frame of class `c("som_trustworthiness", "data.frame")`, with
columns `k`, `trustworthiness` and `continuity`.
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
([`autoplot.som_trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_trustworthiness.md))
displays them.

## Details

- The trustworthiness of the map, for neighbourhoods of `k`
  observations, is high when the observations close to an observation on
  the map are also close to it in the data space: a low trustworthiness
  reveals points brought together by the map although they are far apart
  in the data.

- The continuity is high when the observations close to an observation
  in the data space are also close to it on the map: a low continuity
  reveals neighbourhoods of the data torn apart by the map.

Both are between 0 and 1 (more precisely, about 0.5 for a random
projection, 1 for a perfect one). For each observation `i`, the
trustworthiness penalises the observations among the `k` closest to `i`
on the map that are not among its `k` closest in the data space, by
their rank in the data space minus `k`; the continuity conversely, with
their ranks on the map.

The distances on the map are the distances between the units in the
prior structure; the distances in the data space are the Euclidean
distances for vector data, the dissimilarities for a relational map and
the distances in the feature space for a kernel map. As the observations
of a unit are at the same place on the map, the distances on the map
have ties: the neighbourhoods on the map are then completed with tied
observations taken at random, and the measures are the expected values
over these random choices (computed exactly). The ties of the distances
in the data space are broken by the order of the observations. The
weights of the observations are not used.

## References

Venna, J. and Kaski, S. (2001) Neighborhood preservation in nonlinear
projection methods: an experimental study, in: G. Dorffner, H. Bischof
and K. Hornik (eds.), *Artificial Neural Networks — ICANN 2001*, vol.
2130 of Lecture Notes in Computer Science, Springer, pp. 485–491.

## See also

Other topology preservation measures:
[`connectivity()`](https://fabrice-rossi.github.io/yasomi/reference/connectivity.md),
[`topographic_function()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_function.md),
[`topographic_product()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_product.md)

## Examples

``` r
X <- scale(na.omit(countries[, 8:26]))
grid <- som_grid(8, 6, topology = "hexagonal")
map <- fit(som_model(grid, min_radius = 1), X)
trustworthiness(map, k = c(1, 5, 10, 20))
#>    k trustworthiness continuity
#> 1  1       0.9072128  0.9236405
#> 2  5       0.9067993  0.9233302
#> 3 10       0.9090685  0.9234290
#> 4 20       0.9119883  0.9147423

# a map trained with a final radius of 0 is folded: less trustworthy
trustworthiness(fit(som_model(grid), X), k = c(1, 5, 10, 20))
#>    k trustworthiness continuity
#> 1  1       0.9259586  0.9255504
#> 2  5       0.9146574  0.9225740
#> 3 10       0.9122704  0.9227072
#> 4 20       0.9118707  0.9152356
```
