# Display the prototypes of a map of images

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
draws the images of the prototypes given by
[`prototype_images()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_images.md)
as a mosaic, each image in the box of its unit, laid out as the units of
the map (the rows of a hexagonal grid shifted by half an image, the
units of a ring, a cylinder or a torus as
[`with_shift()`](https://fabrice-rossi.github.io/yasomi/reference/with_shift.md)
moves them), in the coordinates of the displays of the map: the borders
of
[`grid_borders()`](https://fabrice-rossi.github.io/yasomi/reference/grid_borders.md)
can be drawn on top. The images keep their proportions. The grey levels
(or the colours) are interpolated by the device, which avoids the moiré
of a large mosaic drawn at a non-integer scale.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
gives the pixels drawn.

## Usage

``` r
# S3 method for class 'som_prototype_images'
autoplot(
  object,
  columns = NULL,
  rows = NULL,
  range = NULL,
  colours = c("white", "black"),
  ...
)

# S3 method for class 'som_prototype_images'
fortify(model, data, columns = NULL, rows = NULL, ...)
```

## Arguments

- object, model:

  an object of class `"som_prototype_images"` returned by
  [`prototype_images()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_images.md).

- columns, rows:

  optional ranges of the columns and of the rows of units drawn, a
  window of a large map, counted from the left and from the top of the
  drawing of the grid, from 1.

- range:

  the values of the pixels drawn with the two colours of `colours`, the
  values outside being drawn as the closest one; by default, the range
  of the pixels of all the prototypes.

- colours:

  the two colours of the scale, from the first value of `range` to the
  second one: white to black by default, which suits images whose
  background is 0, such as digits.

- ...:

  not used.

- data:

  not used (an argument of the generic).

## Value

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
returns a ggplot object.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
returns a data frame with one row per pixel drawn: `unit`, `x` and `y`
(the centre of the pixel, in the coordinates of the grid) and `value`.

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
[`som_plotly.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.som_super_cluster.md),
[`som_rgl()`](https://fabrice-rossi.github.io/yasomi/reference/som_rgl.md)

## Examples

``` r
set.seed(1)
angle <- stats::runif(1000, 0, pi)
half_length <- stats::runif(1000, 1, 3.5)
pixel <- expand.grid(column = 1:8, row = 1:8) - 4.5
bars <- t(mapply(function(a, l) {
  along <- cos(a) * pixel$column + sin(a) * pixel$row
  across <- -sin(a) * pixel$column + cos(a) * pixel$row
  exp(-across^2) * stats::plogis(3 * (l - abs(along)))
}, angle, half_length))
# on a torus, the angle of the bars turns around one of its directions
grid <- som_grid(12, 10, topology = "hexagonal", wrap = "both")
torus <- with_shift(fit(som_model(grid), bars))
images <- prototype_images(torus, 8)
ggplot2::autoplot(images)

# with the borders of super-clusters
borders <- grid_borders(torus, super_cluster(torus, k = 4)$cluster)
ggplot2::autoplot(images) +
  ggplot2::geom_segment(
    ggplot2::aes(x, y, xend = xend, yend = yend),
    data = borders, colour = "red", linewidth = 1
  )

head(ggplot2::fortify(images))
#>   unit      x        y        value
#> 1    1 0.5625 5.709013 2.257609e-07
#> 2    1 0.6875 5.709013 3.172686e-05
#> 3    1 0.8125 5.709013 1.012310e-03
#> 4    1 0.9375 5.709013 5.002875e-03
#> 5    1 1.0625 5.709013 3.598197e-03
#> 6    1 1.1875 5.709013 3.764782e-04
```
