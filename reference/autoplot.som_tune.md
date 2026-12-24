# Plot the results of the tuning of a self-organising map

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
displays the results of
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md).

## Usage

``` r
# S3 method for class 'som_tune'
autoplot(object, type = c("measures", "pareto"), objectives = NULL, ...)

# S3 method for class 'som_tune'
fortify(model, data, type = c("measures", "pareto"), objectives = NULL, ...)
```

## Arguments

- object, model:

  an object of class `"som_tune"` returned by
  [`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md).

- type:

  the display: `"measures"` or `"pareto"` (see Details).

- objectives:

  with `type = "pareto"`, the two objectives drawn, named by their
  columns in the results of the tuning: `"criterion"`, the names of the
  measures or `"quantisation_error"` (always recorded, even when it is
  not an objective of the front). The default draws the criterion and
  the first measure.

- ...:

  not used.

- data:

  not used (an argument of the generic).

## Value

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
returns a ggplot object.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
returns a data frame:

- with `type = "measures"`, with one row per fitted map and per measure,
  and columns `setting` (the values on the horizontal axis), `run`,
  `measure`, `value` and `best` (whether the map is the best one); when
  several tuned arguments vary, `setting` holds the values of the first
  one and `group`, drawn in colours, the values of the others;

- with `type = "pareto"`, with one row per fitted map, and columns `fit`
  (the row of the map in the results), `setting`, `run`, `x` and `y`
  (the two objectives), `pareto` (whether the map is on the front),
  `staircase` (whether no other map dominates it in the plane of the two
  objectives) and `best`.

## Details

- `type = "measures"` (default): one point per fitted map, giving its
  error against the tuned parameter, with one panel for the quantisation
  error, one for the criterion of the tuning when it is another measure
  and one for each measure recorded with `measures`. The best map
  according to the criterion is circled. When several maps are fitted
  with the same parameters (random initialisations), a line joins the
  means of their values.

- `type = "pareto"`: the Pareto front of a tuning with `measures` (see
  the section "Pareto front" of
  [`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)),
  in the plane of two of its objectives: one point per fitted map,
  coloured by the tuned parameter, the maps of the front circled. A
  staircase joins the maps that no other map dominates in this plane,
  which are those of the front with two objectives; with more
  objectives, the front also holds maps better for the objectives that
  are not drawn.

[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
gives the data drawn by
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html).

The horizontal axis of the measures and the colours of the front give
the values of the tuned parameters: the values of the parameter that
varies, the combinations of the parameters when several vary, or the
runs of a random initialisation when no parameter varies.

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
X <- scale(iris[1:4])
model <- som_model(som_grid(8, 8, topology = "hexagonal"))
tuned <- som_tune(model, X,
  max_radius = seq(2, 6, length.out = 5),
  criterion = kaski_lagus_error
)
autoplot(tuned)


# the trade-off between the quantisation and the organisation
tuned <- som_tune(model, X,
  min_radius = seq(0, 2, by = 0.25),
  measures = c("organisation", "topographic_error")
)
autoplot(tuned)

autoplot(tuned, type = "pareto")

autoplot(tuned,
  type = "pareto",
  objectives = c("organisation", "topographic_error")
)
#> `geom_path()`: Each group consists of only one observation.
#> ℹ Do you need to adjust the group aesthetic?
```
