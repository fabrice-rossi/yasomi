# Plot the decomposition of the distortion of a self-organising map

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
draws the three terms of the distortion of a map (see
[`distortion_decomposition()`](https://fabrice-rossi.github.io/yasomi/reference/distortion_decomposition.md))
on its prior structure, one panel per term, each cell coloured by the
contribution of its unit: the local data variance shows where the map
quantises the data coarsely, the neighbourhood variance where it pays
for its organisation.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
gives the data drawn by
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html).

## Usage

``` r
# S3 method for class 'som_distortion_decomposition'
autoplot(object, common_scale = TRUE, ...)

# S3 method for class 'som_distortion_decomposition'
fortify(model, data, ...)
```

## Arguments

- object, model:

  an object of class `"som_distortion_decomposition"` (see
  [`distortion_decomposition()`](https://fabrice-rossi.github.io/yasomi/reference/distortion_decomposition.md)).

- common_scale:

  whether the panels share the scale of the contributions (default),
  which compares the terms; with `FALSE`, the contributions are rescaled
  to \[0, 1\] term by term, which shows the pattern of each term.

- ...:

  not used.

- data:

  not used (an argument of the generic).

## Value

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
returns a ggplot object.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
returns the data frame of
[`grid_cells()`](https://fabrice-rossi.github.io/yasomi/reference/grid_cells.md)
repeated for each term, with columns `term` (`"local variance"`,
`"neighbourhood variance"` or `"neighbourhood bias"`, a factor), `value`
(the contribution of the unit) and `relative` (the contribution rescaled
to \[0, 1\] term by term).

## See also

Other graphical tools:
[`autoplot.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md),
[`autoplot.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.kmeans_fit.md),
[`autoplot.som_co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_co_ranking.md),
[`autoplot.som_description()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_description.md),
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
[`som_plotly.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.som_super_cluster.md),
[`som_rgl()`](https://fabrice-rossi.github.io/yasomi/reference/som_rgl.md)

## Examples

``` r
library(ggplot2)
X <- scale(na.omit(countries[, 8:26]))
model <- som_model(som_grid(8, 6, topology = "hexagonal"), min_radius = 1)
map <- fit(model, X)
autoplot(distortion_decomposition(map))

autoplot(distortion_decomposition(map), common_scale = FALSE)
```
