# Topographic product of a self-organising map

`topographic_product()` computes the topographic product of a fitted
self-organising map (Bauer and Pawelzik, 1992), which compares, for each
unit, the order of the other units by the distances between their
prototypes in the data space and by their distances in the prior
structure. It needs only the prototypes of the map, not the data.

## Usage

``` r
topographic_product(object)
```

## Arguments

- object:

  a fitted map, an object of class `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)).

## Value

The topographic product, a single number.

## Details

For a unit \\j\\ and \\l = 1, \dots, K - 1\\ (\\K\\ units), let
\\n^A_l(j)\\ be the \\l\\-th closest unit to \\j\\ in the prior
structure and \\n^V_l(j)\\ the \\l\\-th closest by the distances between
the prototypes. The ratios \\Q_1(j, l) = d^V(j, n^A_l(j)) / d^V(j,
n^V_l(j))\\ and \\Q_2(j, l) = d^A(j, n^A_l(j)) / d^A(j, n^V_l(j))\\,
where \\d^V\\ is the distance between the prototypes and \\d^A\\ the
distance in the prior structure, equal 1 when the two orders agree. The
topographic product is \$\$P = \frac{1}{K (K - 1)} \sum_j \sum\_{k =
1}^{K - 1} \frac{1}{2k} \sum\_{l = 1}^k \log(Q_1(j, l) Q_2(j, l)).\$\$
It is 0 when the orders agree, negative when the prior structure has too
few dimensions for the data (the map is folded), positive when it has
too many.

The distances between the prototypes are those of
[`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md);
the distances in the prior structure are the Euclidean distances between
the positions of the units (see
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)).
Their ties, frequent in a grid, are broken by the distances between the
prototypes (and conversely), so that the product does not depend on the
numbering of the units. The product is not defined when two prototypes
are equal: it is then `NA`, with a warning.

## References

Bauer, H.-U. and Pawelzik, K. R. (1992) Quantifying the neighborhood
preservation of self-organizing feature maps, *IEEE Transactions on
Neural Networks*, 3(4), 570–579.

## See also

Other topology preservation measures:
[`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md),
[`connectivity()`](https://fabrice-rossi.github.io/yasomi/reference/connectivity.md),
[`topographic_function()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_function.md),
[`trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/trustworthiness.md)

## Examples

``` r
X <- scale(na.omit(countries[, 8:26]))
# a chain of units is too short for the data
chain <- fit(som_model(som_grid(48, 1)), X)
topographic_product(chain)
#> [1] -0.04737681
# a two-dimensional grid is closer to the dimension of the data
grid <- fit(som_model(som_grid(8, 6, topology = "hexagonal")), X)
topographic_product(grid)
#> [1] -0.02242456
```
