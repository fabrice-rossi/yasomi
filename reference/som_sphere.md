# Spherical prior structure of a self-organising map

`som_sphere()` creates a spherical prior structure, a geodesic grid: its
units are the vertices of a regular icosahedron whose faces are divided
into triangles, each edge into `subdivisions` segments, projected onto a
sphere (the GeoSOM of Wu and Takatsuka, 2006). The grid has \\10 f^2 +
2\\ units for \\f\\ subdivisions (12, 42, 92, 162, 252, ..., 642 for 8,
2562 for 16): twelve of them, the vertices of the icosahedron, have five
direct neighbours, all the others six. A sphere has no border: as on a
torus (see
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)),
the units on the edges of a sheet are not pulled towards its inside, but
a sphere can be shown whole, and its lattice is the most regular one on
a closed surface.

## Usage

``` r
som_sphere(subdivisions = 4L, projection = "equal_earth", centre = c(0, 0))
```

## Arguments

- subdivisions:

  the number of segments into which each edge of the icosahedron is
  divided (the frequency of the geodesic grid), a positive integer.

- projection:

  the projection of the displays: `"equal_earth"` (default) or a PROJ
  string (see the section "Projections").

- centre:

  the longitude and the latitude, in degrees, of the point of the sphere
  at the centre of the map; by default `c(0, 0)`, on the equator between
  the first units of the northern rings.

## Value

An object of class `"som_grid"` (see
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)),
a list with components

- `pts`: a two-column matrix of the positions of the units on the map,
  with columns `x` and `y`;

- `xdim`, `ydim`: `NA`;

- `topology`: `"geodesic"`;

- `distance`: `"great_circle"`;

- `wrap`: `"none"`;

- `size`: the number of units;

- `diam`: the size of the sphere (see Details);

- `dist`: the matrix of the distances between the units;

- `subdivisions`: as in the arguments;

- `sphere`: a three-column matrix of the positions of the units on the
  unit sphere, the third axis going from the south pole to the north
  pole: the longitude of a point `(x, y, z)` is `atan2(y, x)`, its
  latitude `asin(z)`;

- `triangles`: a three-column matrix of the indices of the units at the
  corners of each triangle;

- `projection`: the projection of the displays, its `name`, its
  `centre`, the `rotation` that brings the centre to the point of
  longitude and latitude zero, and the `scale` of the map.

## Details

The units are numbered from the north pole to the south pole, ring of
latitude after ring of latitude, from west to east in each ring. The
distance between two units is the length of the great circle arc between
them, scaled so that the mean distance between direct neighbours is 1,
as on the flat grids: the neighbourhood kernels and the radii of the
training (see
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md))
have the same meaning on a sphere and on a sheet. The distances between
direct neighbours vary a little, from 0.8 to 1.1 on large spheres. The
size of the sphere, `diam`, is the distance between two antipodal
points, \\\pi\\ times the scale. The measures based on the neighbours of
the units use the edges of the triangles. They include the topographic
error, the error of Kaski and Lagus, the u-matrix and the contiguous
super-clusters. The PCA initialisation lays the sphere on the ellipsoid
of the first three principal axes of the data (see
[`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)).

## Projections

The displays draw the sphere on a flat map, by a map projection of the
units and of their cells, the spherical Voronoi cells (hexagons and
twelve pentagons): the cell of a unit is the region of the sphere closer
to it than to any other unit. The default projection is Equal Earth
(Šavrič, Patterson and Jenny, 2019), an equal-area projection of the
whole sphere: the cells keep their relative areas. The coordinates of
the units on the map, `pts`, are scaled so that the median distance
between direct neighbours is 1, as on the flat grids.

The map is cut along the meridian opposite to its centre. The cells are
drawn whole: a cell on this meridian juts out of the map, and its
neighbours across it are on the other edge of the map, as for a cylinder
or a torus. The cell that holds a pole is cut along this meridian, as a
band along the top or the bottom of the map. `centre` gives the point of
the sphere shown at the centre of the map.

Other projections are given as PROJ strings, such as `"+proj=moll"`
(Mollweide), `"+proj=robin"` (Robinson) or `"+proj=hammer"` (Hammer),
and computed by the sf package (suggested), which must be installed;
they must show the whole sphere, and are centred by `centre`, not by
`+lon_0`.
[`with_projection()`](https://fabrice-rossi.github.io/yasomi/reference/with_projection.md)
changes the projection of a grid or of a fitted map, without fitting it
again.

## References

Wu, Y. and Takatsuka, M. (2006) Spherical self-organizing map using
efficient indexed geodesic data structure, *Neural Networks*, 19(6–7),
900–910.

Šavrič, B., Patterson, T. and Jenny, B. (2019) The Equal Earth map
projection, *International Journal of Geographical Information Science*,
33(3), 454–465.

## See also

Other SOM fitting:
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md),
[`fit.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md),
[`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md),
[`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md),
[`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md),
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md),
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md),
[`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
[`som_median()`](https://fabrice-rossi.github.io/yasomi/reference/som_median.md),
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
[`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md),
[`som_robust()`](https://fabrice-rossi.github.io/yasomi/reference/som_robust.md),
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md),
[`suggest_grid()`](https://fabrice-rossi.github.io/yasomi/reference/suggest_grid.md),
[`update.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/update.som_model.md)

## Examples

``` r
sphere <- som_sphere(4)
sphere
#> Prior structure for a self-organising map: geodesic sphere of 162 units (4
#> subdivisions), diameter 10.49.
# twelve units with five neighbours, the others with six
table(rowSums(abs(sphere$dist - 1) < 0.2 & sphere$dist > 0))
#> 
#>   5   6 
#>  12 150 
X <- scale(iris[1:4])
map <- fit(som_model(sphere), X)
map
#> 
#> ── Self-organising map ──
#> 
#> • Grid: geodesic sphere of 162 units (4 subdivisions), diameter 10.49.
#> • Training: batch algorithm, continuous annealing with 40 radii from 6.994 down
#> to 0.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.
ggplot2::autoplot(map, type = "u_matrix")
```
