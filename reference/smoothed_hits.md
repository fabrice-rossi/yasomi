# Smoothed data histogram of a self-organising map

`smoothed_hits()` computes the smoothed data histogram of a fitted
self-organising map (Pampalk, Rauber and Merkl, 2002): each observation
votes for its `smoothing` closest prototypes, the closest one getting
`smoothing` votes, the next one `smoothing - 1`, down to one vote, and
the votes of each observation are normalised to sum to its weight (one
without weights). The value of a unit is the sum of its votes. With
`smoothing = 1`, it is the (weighted) number of observations whose
closest prototype is that of the unit, the hit map of the standard
assignment rule; larger values spread each observation over several
units, which shows the clusters of the data as islands of high values,
less sensitive than the hit map to the exact positions of the
prototypes.

## Usage

``` r
smoothed_hits(x, smoothing = 3)
```

## Arguments

- x:

  a fitted map, an object of class `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)), whose
  training data were kept (`keep_data = TRUE` in
  [`fit()`](https://generics.r-lib.org/reference/fit.html), not needed
  for dissimilarities).

- smoothing:

  the number of units each observation votes for, between 1 and the
  number of units (3 by default).

## Value

A data frame with one row per unit and columns `unit`, `x` and `y` (the
position of the unit in the coordinates of the prior structure) and
`hits`, the sum of its votes.

## Details

The distances between the observations and the prototypes are those of
the training (see
[`predict.som_numeric()`](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md)):
Euclidean distances for vector data, the relational formula for
dissimilarities, distances in the feature space for kernels. Ties are
broken in favour of the first unit.

A GTM has no smoothed hits: it shares each observation among its latent
points by its responsibilities (see
[`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)
and the `"mass"` display of
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md)),
and `smoothed_hits()` stops with an error of class
`"yasomi_error_unsupported"`.

## References

Pampalk, E., Rauber, A. and Merkl, D. (2002) Using smoothed data
histograms for cluster visualization in self-organizing maps, in:
*Artificial Neural Networks — ICANN 2002*, Lecture Notes in Computer
Science 2415, Springer, pp. 871–876.

## See also

[`autoplot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)
to display it (`type = "smoothed_hits"`).

Other plotting data:
[`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md),
[`gradient_field()`](https://fabrice-rossi.github.io/yasomi/reference/gradient_field.md),
[`grid_borders()`](https://fabrice-rossi.github.io/yasomi/reference/grid_borders.md),
[`grid_cells()`](https://fabrice-rossi.github.io/yasomi/reference/grid_cells.md),
[`grid_edges()`](https://fabrice-rossi.github.io/yasomi/reference/grid_edges.md),
[`p_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/p_matrix.md),
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md),
[`with_projection()`](https://fabrice-rossi.github.io/yasomi/reference/with_projection.md),
[`with_shift()`](https://fabrice-rossi.github.io/yasomi/reference/with_shift.md)

## Examples

``` r
X <- scale(iris[1:4])
map <- fit(som_model(som_grid(6, 5, topology = "hexagonal")), X)
head(smoothed_hits(map))
#>   unit x        y     hits
#> 1    1 1 4.464102 3.000000
#> 2    2 2 4.464102 6.500000
#> 3    3 3 4.464102 1.166667
#> 4    4 4 4.464102 6.000000
#> 5    5 5 4.464102 6.166667
#> 6    6 6 4.464102 1.500000
# one vote: the numbers of observations of the units
all.equal(smoothed_hits(map, smoothing = 1)$hits, tabulate(map$unit, 30))
#> [1] TRUE
```
