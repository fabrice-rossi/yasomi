# Plot the results of the tuning of a self-organising map

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
displays the results of
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md):
one point per fitted map, giving its error against the tuned parameter,
with one panel for the quantisation error and one for the criterion of
the tuning when it is another measure. The best map according to the
criterion is circled. When several maps are fitted with the same
parameters (random initialisations), a line joins the means of their
errors.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
gives the data drawn by
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html).

## Usage

``` r
# S3 method for class 'som_tune'
autoplot(object, ...)

# S3 method for class 'som_tune'
fortify(model, data, ...)
```

## Arguments

- object, model:

  an object of class `"som_tune"` returned by
  [`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md).

- ...:

  not used.

- data:

  not used (an argument of the generic).

## Value

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
returns a ggplot object.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
returns a data frame with one row per fitted map and per error measure,
and columns `setting` (the values on the horizontal axis), `run`,
`measure`, `error` and `best` (whether the map is the best one).

## Details

The horizontal axis gives the values of the parameter that varies, the
combinations of the parameters when several vary, or the runs of a
random initialisation when no parameter varies.

## See also

Other graphical tools:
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
[`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md)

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
```
