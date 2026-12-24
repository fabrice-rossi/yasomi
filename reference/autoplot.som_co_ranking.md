# Display the co-ranking of a self-organising map

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
displays the co-ranking of the data and of a self-organising map
computed by
[`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md):
with `type = "curves"` (default), \\R\_{NX}(K)\\ and \\B\_{NX}(K)\\
against the size \\K\\ of the neighbourhoods, on a logarithmic scale,
with their baselines (0 for a random projection, and for a projection
with as many intrusions as extrusions); with `type = "matrix"`, the
expected co-ranking matrix, kept by `co_ranking(keep_matrix = TRUE)`, as
a heat map of the numbers of pairs on a logarithmic scale, the ranks in
the data space downwards and the ranks on the map (or in the projection)
rightwards: the intrusions are below the diagonal, the extrusions above
it. [`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
gives the data drawn by
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html).
To draw the curves of several maps or projections together, bind their
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) outputs (see
the examples of
[`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md)).

## Usage

``` r
# S3 method for class 'som_co_ranking'
autoplot(object, type = c("curves", "matrix"), ...)

# S3 method for class 'som_co_ranking'
fortify(model, data, type = c("curves", "matrix"), ...)
```

## Arguments

- object, model:

  an object of class `"som_co_ranking"` returned by
  [`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md).

- type:

  the display, `"curves"` (default) or `"matrix"`.

- ...:

  not used.

- data:

  not used (an argument of the generic).

## Value

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
returns a ggplot object.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
returns a data frame: with `type = "curves"`, columns `k`, `measure` (a
factor) and `value`; with `type = "matrix"`, columns `data_rank`,
`map_rank` and `pairs`, the expected number of pairs.

## See also

Other graphical tools:
[`autoplot.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md),
[`autoplot.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.kmeans_fit.md),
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
[`som_plotly.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.som_super_cluster.md),
[`som_rgl()`](https://fabrice-rossi.github.io/yasomi/reference/som_rgl.md)

## Examples

``` r
X <- scale(na.omit(countries[, 8:26]))
map <- fit(som_model(som_grid(8, 6, topology = "hexagonal")), X)
ggplot2::autoplot(co_ranking(map))

prototypes <- co_ranking(map, level = "prototypes", keep_matrix = TRUE)
ggplot2::autoplot(prototypes, type = "matrix")
```
