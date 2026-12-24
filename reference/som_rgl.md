# 3D displays of a self-organising map with rgl

`som_rgl()` draws the 3D displays of a fitted map in an rgl scene, which
can be rotated and zoomed, saved as an image
([`rgl::snapshot3d()`](https://dmurdoch.github.io/rgl/dev/reference/snapshot.html)),
embedded in an HTML page
([`rgl::rglwidget()`](https://dmurdoch.github.io/rgl/dev/reference/rglwidget.html))
or exported for 3D printing
([`rgl::writeSTL()`](https://dmurdoch.github.io/rgl/dev/reference/readSTL.html),
[`rgl::writeOBJ()`](https://dmurdoch.github.io/rgl/dev/reference/writeOBJ.html)).
It is the counterpart of
[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md),
whose 3D displays are interactive plotly figures.

## Usage

``` r
som_rgl(object, ...)

# S3 method for class 'som_fit'
som_rgl(
  object,
  type = "surface",
  values = NULL,
  observations = TRUE,
  contours = TRUE,
  relief = NULL,
  base = 0,
  sigma = 0.3,
  ...
)

# S3 method for class 'gtm_fit'
som_rgl(
  object,
  type = "surface",
  values = NULL,
  observations = TRUE,
  contours = TRUE,
  relief = NULL,
  base = 0,
  ...
)
```

## Arguments

- object:

  a fitted map, an object of class `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)).

- ...:

  arguments of the methods; not used by the methods for fitted maps.

- type:

  the display: `"surface"` (see Details).

- values:

  `NULL` (default) or the values used to colour the observations, one
  per training observation.

- observations:

  whether to draw the observations.

- contours:

  whether to draw the contour lines.

- relief:

  the height of the relief, as a fraction of the largest side of the
  grid, of the radius of the globe of a sphere, or of the radius of the
  tube of a cylinder or a torus; `NULL` (default) for 0.3 on a flat grid
  and 0 (no relief) on a sphere, a cylinder or a torus.

- base:

  the thickness of the base below the lowest valley, as a fraction of
  the largest side of the grid; 0 (default) for a surface without base.
  Not used on a sphere, a cylinder or a torus.

- sigma:

  the standard deviation of the Gaussian kernel that smooths the
  distances between neighbouring prototypes, in unit spacings (0.3 by
  default, see
  [`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md));
  a GTM has none.

## Value

Invisibly, a list of the identifiers of the objects of the scene (see
[`rgl::ids3d()`](https://dmurdoch.github.io/rgl/dev/reference/scene.html)):
`surface`, and `contours`, `observations` and `legend` when they are
drawn. `rgl::writeSTL(file, ids = ids$surface)` exports the surface
alone.

## Details

The `"surface"` display draws the smooth u-matrix of
[`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md)
(of width `sigma`) as a landscape, as `som_plotly(type = "surface")`:
the groups of similar units lie in valleys, and ridges separate them, in
the spirit of the topographic maps of Thrun et al. (2016). The surface
is coloured by the u-matrix on the viridis scale, as the u-matrix of
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md),
with contour lines at the levels of the bands of its smooth form; it is
grey, from light valleys to dark ridges, when the observations are
coloured by numbers, which take the viridis scale. The surface lies on
the grid of the map, whose neighbouring units are at distance 1, and its
relief rises to `relief` times the largest side of the grid. Each
training observation is a small sphere on the surface, spread with the
other observations of its unit around the position of the unit, and
coloured by `values` when they are given: one value per training
observation, numerical or a factor (a character or logical vector is
turned into a factor), with a legend.

On a sphere (see
[`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md)),
the surface is a globe, whose centre faces the viewer, its north
upwards, as on the map of the sphere (see
[`with_projection()`](https://fabrice-rossi.github.io/yasomi/reference/with_projection.md)).
The u-matrix of its units is smoothed over the sphere by a Gaussian
kernel, whose standard deviation is 0.4 times the mean distance between
neighbouring units. The globe has no relief by default: a positive
`relief` raises the ridges, the valleys staying on the sphere whose
neighbouring units are at distance 1, `relief` times its radius above it
on the highest ridge.

On a cylinder or a torus of at least two rows and two columns (see the
argument `wrap` of
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)),
the smooth u-matrix continues across the edges of the flat displays and
the surface is rolled: a cylinder into a tube, whose circumference is
the period of the grid around it, without distortion (its axis is
vertical when the left and right edges are glued, the rows going up,
horizontal otherwise), a torus into a ring torus, the longer period
around its central circle and the shorter one around its tube, whose
radius is at most half that of the circle so that the torus keeps a
hole. The centre of the flat displays faces the viewer. Neither has
relief by default: a positive `relief` raises the ridges along the
normals of the surface, `relief` times the radius of the tube on the
highest ridge. A ring (a single row) keeps the flat landscape.

The landscape of a generative topographic mapping (see
[`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md))
is that of its magnification factors (see
[`magnification()`](https://fabrice-rossi.github.io/yasomi/reference/magnification.md)),
as a GTM has no u-matrix: the ridges are the regions that the mapping
stretches, where the data are sparse, between the groups of close
observations. The colours and the relief follow the logarithms of the
factors, and the contour lines the bands of the `"magnification"`
display of
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md).
Each observation lies at its posterior mean (see
[`posterior_means()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)).

When `base` is positive, the landscape of a flat grid is a solid: walls
go down from its edges to a flat bottom, `base` times the largest side
of the grid below its lowest valley. Its surface is closed, its faces
turned outwards: exported by
[`rgl::writeSTL()`](https://dmurdoch.github.io/rgl/dev/reference/readSTL.html),
it is ready for 3D printing. A globe, a tube and a torus have no base.
`observations = FALSE` leaves out the spheres of the observations, which
would print as small bumps, and `contours = FALSE` the contour lines,
which
[`rgl::writeSTL()`](https://dmurdoch.github.io/rgl/dev/reference/readSTL.html)
exports as thin cylinders.

The scene is drawn in the current rgl device, cleared first, or in a new
one. Embedded in a page by
[`rgl::rglwidget()`](https://dmurdoch.github.io/rgl/dev/reference/rglwidget.html),
it is drawn at one pixel per pixel of the page: on screens of high
density (two or more pixels per pixel of the page), it is less sharp
than in a window of R. The `"surface"` display of
[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
is drawn at the density of the screen.

## References

Thrun, M. C., Lerch, F., Lötsch, J. and Ultsch, A. (2016) Visualization
and 3D printing of multivariate data of biomarkers, in: *International
Conference in Central Europe on Computer Graphics, Visualization and
Computer Vision (WSCG)*, Plzen.

## See also

[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
for the interactive displays.

Other graphical tools:
[`autoplot.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md),
[`autoplot.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.kmeans_fit.md),
[`autoplot.som_co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_co_ranking.md),
[`autoplot.som_description()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_description.md),
[`autoplot.som_distortion_decomposition()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_distortion_decomposition.md),
[`autoplot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md),
[`autoplot.som_graph()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_graph.md),
[`autoplot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_grid.md),
[`autoplot.som_importance()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_importance.md),
[`autoplot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_dist.md),
[`autoplot.som_prototype_images()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_images.md),
[`autoplot.som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_reliability.md),
[`autoplot.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_super_cluster.md),
[`autoplot.som_training()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_training.md),
[`autoplot.som_trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_trustworthiness.md),
[`autoplot.som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_tune.md),
[`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md),
[`prototype_images()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_images.md),
[`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md),
[`som_girafe.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.gtm_fit.md),
[`som_girafe.som_description()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.som_description.md),
[`som_girafe.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.som_super_cluster.md),
[`som_girafe_options()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe_options.md),
[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md),
[`som_plotly.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.gtm_fit.md),
[`som_plotly.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.kmeans_fit.md),
[`som_plotly.som_description()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.som_description.md),
[`som_plotly.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.som_super_cluster.md)

## Examples

``` r
X <- scale(iris[1:4])
map <- fit(som_model(som_grid(10, 7, topology = "hexagonal")), X)
som_rgl(map, values = iris$Species)

# a solid for 3D printing
som_rgl(map, observations = FALSE, contours = FALSE, base = 0.05)
file <- tempfile(fileext = ".stl")
rgl::writeSTL(file)

# a globe
globe <- fit(som_model(som_sphere(3)), X)
som_rgl(globe, values = iris$Species)

# a torus
torus <- fit(som_model(som_grid(12, 8, wrap = "both")), X)
som_rgl(torus, values = iris$Species)

# the magnification factors of a GTM
gtm <- fit(gtm_model(som_grid(14, 10, topology = "hexagonal")), X)
som_rgl(gtm, values = iris$Species)
rgl::close3d()
```
