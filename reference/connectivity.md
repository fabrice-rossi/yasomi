# Connectivity of the units of a self-organising map

`connectivity()` computes the connectivity matrix of a fitted
self-organising map (Taşdemir and Merényi, 2009): the units `i` and `j`
are connected by the observations whose best matching unit is `i` and
second best matching unit is `j`, or conversely. The strength of the
connection is the number of these observations (the sum of their
weights). The connected units form a graph of the prototypes induced by
the data, which approximates their Delaunay graph restricted to the
data, and shows how the map lies in the data space: in a well organised
map, connected units are neighbours in the prior structure. A connection
between units that are not neighbours is a topology violation, a fold of
the map in the data space.

## Usage

``` r
connectivity(object, new_data = NULL, weights = NULL, diagonals = FALSE, ...)

# S3 method for class 'som_connectivity'
format(x, ...)

# S3 method for class 'som_connectivity'
print(x, ...)

# S3 method for class 'som_connectivity'
autoplot(object, ...)

# S3 method for class 'som_connectivity'
fortify(model, data, ...)
```

## Arguments

- object, model, x:

  for `connectivity()`, a fitted map, an object of class `"som_fit"`
  (see [`fit()`](https://generics.r-lib.org/reference/fit.html)); for
  the methods, an object of class `"som_connectivity"` returned by
  `connectivity()`.

- new_data:

  optional new observations, represented as for
  [predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md).

- weights:

  optional weights of the observations, which act as replication counts,
  as in [`fit()`](https://generics.r-lib.org/reference/fit.html):
  weights of the observations of `new_data` or, without `new_data`, of
  the training observations, replacing those used to fit the map (by
  default, the weights of the training data are used).

- diagonals:

  whether the diagonal units of a rectangular grid are neighbours: eight
  neighbours per unit instead of the four direct ones (`FALSE`,
  default). No effect on a hexagonal grid, whose units have six
  neighbours.

- ...:

  additional arguments passed to
  [predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md)
  with `new_data`: `new_data_norms` for a kernel map.

- data:

  not used (an argument of the generic).

## Value

`connectivity()` returns an object of class `"som_connectivity"`, a list
with components

- `cadj`: the square matrix whose entry `(i, j)` is the strength of the
  observations with best matching unit `i` and second best matching unit
  `j`;

- `conn`: the symmetric connectivity matrix, `cadj + t(cadj)`;

- `edges`: a data frame with one row per pair of connected units
  `unit < other`, with columns `unit`, `other`, `strength` (from
  `conn`), `steps` (the number of steps between the units in the prior
  structure) and `violation` (whether the units are not neighbours);

- `units`: a data frame with one row per unit, with columns `unit`,
  `strength` (the total strength of its connections) and `violation`
  (the strength of its connections to units that are not neighbours);

- `violation`: the proportion of the total strength of the connections
  that joins units that are not neighbours;

- `grid`: the prior structure of the map;

- `diagonals`: whether the diagonal units of a rectangular grid are
  neighbours.

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
returns a ggplot object.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
returns the data frame `edges`, with the coordinates of the centres of
the cells of the units, `x`, `y`, `xend` and `yend` (two rows, ending on
the edge of the map, for a connection across the edges of a cylinder or
a torus). [`print()`](https://rdrr.io/r/base/print.html) returns `x`
invisibly and [`format()`](https://rdrr.io/r/base/format.html) a
character vector.

## Details

Two units are neighbours as for
[`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md):
adjacent in the lattice of the prior structure, a unit has four
neighbours in a rectangular grid (eight with `diagonals = TRUE`) and six
in a hexagonal one, whatever the distance of the grid. The number of
steps between two units is the length of the shortest path between them
in the graph of the neighbours. In a perfectly organised map, the
connected units are exactly the neighbours. The best and second best
matching units are computed as for
[`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md),
so that the proportion of the strength of the connections that are
violations is the topographic error of the map, with the same
`diagonals`.

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
draws the connections on the prior structure, as in the CONNvis display
of Taşdemir and Merényi (2009): a segment joins the centres of the cells
of connected units, with a width that grows with the strength of the
connection; the violations are coloured. On a cylinder or a torus (see
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)),
a connection across the edges of the map is drawn as two segments, from
each unit to the edge of the map.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
gives the data drawn by
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html).

## References

Taşdemir, K. and Merényi, E. (2009) Exploiting data topology in
visualization and clustering of self-organizing maps, *IEEE Transactions
on Neural Networks*, 20(4), 549–562.

## See also

[`topographic_function()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_function.md),
which summarises the violations by their lengths.

Other topology preservation measures:
[`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md),
[`topographic_function()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_function.md),
[`topographic_product()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_product.md),
[`trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/trustworthiness.md)

## Examples

``` r
X <- scale(na.omit(countries[, 8:26]))
grid <- som_grid(8, 6, topology = "hexagonal")
map <- fit(som_model(grid, min_radius = 1), X)
links <- connectivity(map)
links
#> Connectivity of a self-organising map with 48 units
#> • 65 pairs of connected units
#> • 7 topology violations (connected units that are not neighbours), 5.79% of the
#> strength of the connections
head(links$edges)
#>   unit other strength steps violation
#> 1    1     2        3     1     FALSE
#> 2    1     9        2     1     FALSE
#> 3    2     3        2     1     FALSE
#> 4    3    10        1     1     FALSE
#> 5    4     5        1     1     FALSE
#> 6    4    11        2     1     FALSE

# a final radius of 0 folds the map
connectivity(fit(som_model(grid), X))
#> Connectivity of a self-organising map with 48 units
#> • 67 pairs of connected units
#> • 19 topology violations (connected units that are not neighbours), 24.8% of
#> the strength of the connections
ggplot2::autoplot(links)
```
