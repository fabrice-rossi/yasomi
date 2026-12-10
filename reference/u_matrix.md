# U-matrix of a self-organising map

`u_matrix()` draws the u-matrix of a fitted self-organising map (Ultsch
and Siemon, 1990), in one of its simplest forms: each cell of the prior
structure is coloured according to the mean distance between the
prototype of its unit and the prototypes of its direct neighbours (with
[`grDevices::heat.colors()`](https://rdrr.io/r/grDevices/palettes.html)
by default). It calls
[`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md)
and
[`plot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_prototype_dist.md),
whose documentation gives the details.

## Usage

``` r
u_matrix(som, ...)
```

## Arguments

- som:

  a fitted map, an object of class `"som_fit"`.

- ...:

  additional arguments passed to
  [`plot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_prototype_dist.md).

## Value

The distances between the prototypes, the object of class
`"som_prototype_dist"` returned by
[`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md),
invisibly.

## References

Ultsch, A. and Siemon, H. P. (1990) Kohonen's self organizing feature
maps for exploratory data analysis, in: *Proceedings of the
International Neural Network Conference (INNC'90)*.

## See also

[`distance.grid()`](https://fabrice-rossi.github.io/yasomi/reference/distance.grid.md)
for smoother representations.

Other graphical tools:
[`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md),
[`component_plane()`](https://fabrice-rossi.github.io/yasomi/reference/component_plane.md),
[`distance.grid()`](https://fabrice-rossi.github.io/yasomi/reference/distance.grid.md),
[`grid2lines()`](https://fabrice-rossi.github.io/yasomi/reference/grid2lines.md),
[`hit_map()`](https://fabrice-rossi.github.io/yasomi/reference/hit_map.md),
[`identify.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/identify.som_grid.md),
[`plot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_fit.md),
[`plot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_grid.md),
[`plot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_prototype_dist.md),
[`plot.som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_tune.md)

## Examples

``` r
X <- scale(iris[1:4])
som <- fit(som_model(som_grid(xdim = 10, ydim = 10, topology = "hex")), X)
u_matrix(som)


# the distances between neighbouring units in full
u_matrix(som, mode = "full")
```
