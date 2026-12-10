# Surface of the distances between the prototypes of a self-organising map

`distance.grid()` builds a regularly sampled surface representing the
distances between the prototypes of neighbouring units of a fitted
self-organising map, following the u-matrix principle (Ultsch and
Siemon, 1990).

## Usage

``` r
distance.grid(x, mode = c("mean", "full"), nxo, nyo, outer = FALSE)
```

## Arguments

- x:

  the distances between the prototypes, an object of class
  `"som_prototype_dist"` returned by
  [`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md).

- mode:

  the distances used to build the surface, `"mean"` or `"full"` (see
  Details).

- nxo, nyo:

  the horizontal and vertical resolutions of the interpolated surface
  (see Details).

- outer:

  whether the surface is slightly extended outside the boundaries of the
  prior structure by extrapolation (default `FALSE`).

## Value

A list with components

- `x`: the positions of the vertical lines of the grid;

- `y`: the positions of the horizontal lines of the grid;

- `z`: the values of the surface at the nodes of the grid.

## Details

In the `"mean"` mode, the value associated with the position of each
unit in the prior structure is the mean distance between its prototype
and the prototypes of its neighbours. In the `"full"` mode, the distance
between the prototypes of two neighbouring units is associated with the
middle of the segment joining the two units.

In a rectangular grid, the units that are not on the border have eight
neighbours: the segments joining diagonal neighbours cross in their
middle, which is therefore shared by two pairs of units and gets the
mean of their distances (only horizontal and vertical neighbours have
exact distances on the surface). Hexagonal grids are not regular grids:
the surface is interpolated to evaluate it on a regular grid.

When `nxo` or `nyo` is given, the surface is interpolated on a regular
grid with `nxo` vertical lines and `nyo` horizontal lines (the missing
one is derived from the prior structure). The interpolation uses radial
basis functions on a decomposition of the set of points, which avoids
solving large linear systems: this is a simplified version of the
algorithm of Pouderoux et al. (2004).

The result follows the conventions of the surface plotting functions
such as [`graphics::persp()`](https://rdrr.io/r/graphics/persp.html),
[`graphics::contour()`](https://rdrr.io/r/graphics/contour.html) and
[`graphics::filled.contour()`](https://rdrr.io/r/graphics/filled.contour.html).

## References

Ultsch, A. and Siemon, H. P. (1990) Kohonen's self organizing feature
maps for exploratory data analysis, in: *Proceedings of the
International Neural Network Conference (INNC'90)*.

Pouderoux, J., Tobor, I., Gonzato, J.-C. and Guitton, P. (2004) Adaptive
hierarchical RBF interpolation for creating smooth digital elevation
models, in: *Proceedings of the Twelfth ACM International Symposium on
Advances in Geographical Information Systems 2004*, pp. 232–240.

## See also

[`plot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_prototype_dist.md)
and
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)
for simpler displays of the same distances.

Other graphical tools:
[`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md),
[`component_plane()`](https://fabrice-rossi.github.io/yasomi/reference/component_plane.md),
[`grid2lines()`](https://fabrice-rossi.github.io/yasomi/reference/grid2lines.md),
[`hit_map()`](https://fabrice-rossi.github.io/yasomi/reference/hit_map.md),
[`identify.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/identify.som_grid.md),
[`plot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_fit.md),
[`plot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_grid.md),
[`plot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_prototype_dist.md),
[`plot.som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_tune.md),
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)

## Examples

``` r
X <- scale(iris[1:4])
som <- fit(som_model(som_grid(xdim = 10, ydim = 10, topology = "hex")), X)
pdist <- prototype_distances(som)

# interpolate the surface and draw its contour lines
pdist.grid <- distance.grid(pdist, mode = "mean", nxo = 30, nyo = 30)
filled.contour(pdist.grid)
```
