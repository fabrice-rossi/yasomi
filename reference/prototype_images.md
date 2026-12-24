# Prototypes of a map of images, as images

`prototype_images()` gives the pixels of the prototypes of a map fitted
to images, one image per unit, which
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
([`autoplot.som_prototype_images()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_images.md))
draws as a mosaic laid out as the units of the map: the most direct view
of what a map of images has learnt, the images changing into one another
along the map. The glyphs of `autoplot(type = "prototypes")` (see
[`autoplot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md))
do not suit hundreds of variables that are pixels.

## Usage

``` r
prototype_images(x, width, height = width, byrow = TRUE, rebuild = NULL)
```

## Arguments

- x:

  a fitted map, an object of class `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)), whose prior
  structure is not a sphere.

- width, height:

  the dimensions of the images, in pixels (`height` is `width` by
  default).

- byrow:

  whether the pixels of an image are stored row by row (the default),
  from the top left corner, or column by column.

- rebuild:

  an optional function of the matrix of the prototypes that returns
  their pixels, one row per unit and `width * height` columns; by
  default, the prototypes themselves, for a map of vector data, in the
  original variables for a map fitted to reduced data (see
  [`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md)).

## Value

An object of class `"som_prototype_images"`, a list with components
`pixels` (a matrix with one row per unit and one column per pixel, row
by row from the top left corner whatever `byrow`), `width`, `height` and
`grid`, the prior structure of the map.
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
([`autoplot.som_prototype_images()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_images.md))
draws them.

## Details

The pixels of an image are the variables of the data, `width` x `height`
of them, row by row (`byrow = TRUE`, as in most collections of images,
such as MNIST) or column by column (`byrow = FALSE`, as in the matrices
of R). When the map was fitted to another representation of the images,
`rebuild` turns its prototypes back into pixels: for instance, for a map
fitted to principal components,
`function(p) sweep(p %*% t(pca$rotation[, 1:50]), 2, pca$center, "+")`
with `pca` the result of
[`prcomp()`](https://rdrr.io/r/stats/prcomp.html); for a map of
dissimilarities or of a kernel, whose prototypes are coefficients over
the observations, `function(p) p %*% pixels` with `pixels` the images of
the observations.

## See also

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
[`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md),
[`som_girafe.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.gtm_fit.md),
[`som_girafe.som_description()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.som_description.md),
[`som_girafe.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.som_super_cluster.md),
[`som_girafe_options()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe_options.md),
[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md),
[`som_plotly.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.gtm_fit.md),
[`som_plotly.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.kmeans_fit.md),
[`som_plotly.som_description()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.som_description.md),
[`som_plotly.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.som_super_cluster.md),
[`som_rgl()`](https://fabrice-rossi.github.io/yasomi/reference/som_rgl.md)

## Examples

``` r
# 8 x 8 images of bars through the centre, of random angles and lengths,
# their pixels row by row
set.seed(1)
angle <- stats::runif(1000, 0, pi)
half_length <- stats::runif(1000, 1, 3.5)
pixel <- expand.grid(column = 1:8, row = 1:8) - 4.5
bars <- t(mapply(function(a, l) {
  along <- cos(a) * pixel$column + sin(a) * pixel$row
  across <- -sin(a) * pixel$column + cos(a) * pixel$row
  exp(-across^2) * stats::plogis(3 * (l - abs(along)))
}, angle, half_length))
map <- fit(som_model(som_grid(12, 10, topology = "hexagonal")), bars)
images <- prototype_images(map, 8)
images
#> 
#> ── Prototypes of a self-organising map as images ──
#> 
#> • 120 units, images of 8 x 8 pixels.
#> • Grid: hexagonal grid of 12 x 10 units, diameter 13.89.
# the bars turn around the map and lengthen away from its centre
ggplot2::autoplot(images)

# a window of the map, in white on black
ggplot2::autoplot(images,
  columns = 1:6, rows = 1:5, colours = c("black", "white")
)
```
