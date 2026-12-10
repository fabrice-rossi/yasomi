# Plot the distances between the prototypes of a self-organising map

Draws a u-matrix-like representation of the distances between the
prototypes of neighbouring units of a fitted self-organising map (Ultsch
and Siemon, 1990): the cells of the prior structure are coloured
according to these distances.

## Usage

``` r
# S3 method for class 'som_prototype_dist'
plot(x, mode = c("mean", "full"), ...)
```

## Arguments

- x:

  the distances between the prototypes, an object of class
  `"som_prototype_dist"` returned by
  [`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md).

- mode:

  how the distances are displayed, `"mean"` or `"full"` (see Details).

- ...:

  additional arguments passed to
  [`plot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_grid.md).

## Value

`NULL`; the function is called for the plot it draws.

## Details

There are two modes:

- `"mean"` (default): the cells are those of the prior structure, each
  coloured according to the mean distance between the prototype of its
  unit and the prototypes of its neighbours.

- `"full"`: the grid is about four times larger than the prior
  structure, with additional cells between each unit and its direct
  neighbours. The cells of the units are coloured as in the `"mean"`
  mode, and the additional cells according to the distance between the
  prototypes of the two units they join. This is exact for hexagonal
  grids; in rectangular grids, only horizontal and vertical neighbours
  have exact distances, a diagonal cell being shared by two pairs of
  units and coloured according to the mean of their distances (see also
  [`distance.grid()`](https://fabrice-rossi.github.io/yasomi/reference/distance.grid.md)).

The additional arguments are passed to
[`plot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_grid.md),
e.g. to change the colour palette
([`grDevices::heat.colors()`](https://rdrr.io/r/grDevices/palettes.html)
by default).

## References

Ultsch, A. and Siemon, H. P. (1990) Kohonen's self organizing feature
maps for exploratory data analysis, in: *Proceedings of the
International Neural Network Conference (INNC'90)*.

## See also

[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)
for direct access to this display.

Other graphical tools:
[`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md),
[`component_plane()`](https://fabrice-rossi.github.io/yasomi/reference/component_plane.md),
[`distance.grid()`](https://fabrice-rossi.github.io/yasomi/reference/distance.grid.md),
[`grid2lines()`](https://fabrice-rossi.github.io/yasomi/reference/grid2lines.md),
[`hit_map()`](https://fabrice-rossi.github.io/yasomi/reference/hit_map.md),
[`identify.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/identify.som_grid.md),
[`plot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_fit.md),
[`plot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_grid.md),
[`plot.som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_tune.md),
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)

## Examples

``` r
X <- scale(iris[1:4])
som <- fit(som_model(som_grid(xdim = 10, ydim = 10, topology = "hex")), X)
pdist <- prototype_distances(som)
plot(pdist)

plot(pdist, mode = "full")
```
