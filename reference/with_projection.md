# Change the projection of a spherical map

`with_projection()` changes the projection with which the displays draw
a spherical prior structure (see the section "Projections" of
[`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md)),
or the map fitted on it: the positions of the units on the map and their
cells change, not the map itself.

## Usage

``` r
with_projection(x, projection = "equal_earth", centre = c(0, 0))
```

## Arguments

- x:

  a spherical prior structure (see
  [`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md))
  or a map fitted on one (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)).

- projection:

  the projection of the displays: `"equal_earth"` (default) or a PROJ
  string (see the section "Projections").

- centre:

  the longitude and the latitude, in degrees, of the point of the sphere
  at the centre of the map; by default `c(0, 0)`, on the equator between
  the first units of the northern rings.

## Value

`x`, drawn with the projection.

## See also

Other plotting data:
[`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md),
[`gradient_field()`](https://fabrice-rossi.github.io/yasomi/reference/gradient_field.md),
[`grid_borders()`](https://fabrice-rossi.github.io/yasomi/reference/grid_borders.md),
[`grid_cells()`](https://fabrice-rossi.github.io/yasomi/reference/grid_cells.md),
[`grid_edges()`](https://fabrice-rossi.github.io/yasomi/reference/grid_edges.md),
[`p_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/p_matrix.md),
[`smoothed_hits()`](https://fabrice-rossi.github.io/yasomi/reference/smoothed_hits.md),
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md),
[`with_shift()`](https://fabrice-rossi.github.io/yasomi/reference/with_shift.md)

## Examples

``` r
sphere <- som_sphere(3)
# the map centred on the north pole of the sphere
polar <- with_projection(sphere, centre = c(0, 90))
head(polar$pts)
#>               x             y
#> [1,]  0.0000000  1.745687e-16
#> [2,] -0.4393609  7.967379e-01
#> [3,] -0.7060125 -3.026948e-01
#> [4,]  0.0000000 -9.882039e-01
#> [5,]  0.7060125 -3.026948e-01
#> [6,]  0.4393609  7.967379e-01
# Mollweide's projection, with PROJ
ggplot2::autoplot(with_projection(sphere, "+proj=moll"))
```
