# Display a k-means clustering

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
draws a k-means clustering, and
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
gives the data of its displays as a data frame. A k-means has no map:
its displays are charts of its clusters, whose axes name the variables.

## Usage

``` r
# S3 method for class 'kmeans_fit'
autoplot(
  object,
  type = c("bars", "profiles", "sizes", "projection", "training", "weights"),
  data = NULL,
  fill = NULL,
  form = NULL,
  threshold = 2,
  ...
)

# S3 method for class 'kmeans_fit'
fortify(
  model,
  data,
  type = c("bars", "profiles", "sizes", "projection", "training", "weights"),
  fill = NULL,
  form = NULL,
  threshold = 2,
  ...
)
```

## Arguments

- object, model:

  a k-means clustering, an object of class `"kmeans_fit"` (see
  [fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md)).

- type:

  the display (see Details).

- data:

  for `"bars"` and `"profiles"`: `NULL` (default) for the training
  variables of a k-means of vector data, or a data frame, a matrix or a
  vector of variables, with one row per training observation (see
  [`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)).

- fill:

  for `"sizes"`: `NULL` (default) or a factor, a character or a logical
  vector with one value per training observation.

- form:

  for `"weights"`: `"history"` (default) or `"bars"`.

- threshold:

  for `"bars"`: the absolute test value below which a bar is pale.

- ...:

  not used.

## Value

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
returns a ggplot object.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
returns a data frame:

- `"bars"`: the description of the clusters (see
  [`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)),
  with the columns of its `"bars"` display (see
  [fortify()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_description.md));

- `"profiles"`: one row per observation and numerical variable, with
  columns `group` (the cluster), `panel` (the title of its panel, with
  its size), `observation` (the index of the observation), `variable`,
  `value` (in standard deviations from the overall mean) and `centre`
  (the mean of the cluster);

- `"sizes"`: one row per cluster, or per cluster and level of `fill`,
  with columns `cluster`, `level` (with `fill`) and `size` (the total
  weight of the observations);

- `"projection"`: one row per observation, when the data are kept, then
  one per prototype, with columns `kind` (`"observation"` or
  `"prototype"`), `cluster`, `x` and `y`;

- `"training"`: the training trace, with the index of each `assignment`;

- `"weights"`: as for a map (see
  [fortify()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)).

## Details

The display is chosen by `type`:

- `"bars"` (default for vector data, or when `data` is given): one panel
  per cluster, with one horizontal bar per variable, or per level of a
  factor: the difference between the mean of the cluster and the overall
  mean, in standard deviations, red above the mean and blue below. The
  bars whose test value is below `threshold` in absolute value are pale.
  It is the `"bars"` display of the description of the clusters (see
  [`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)
  and
  [autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_description.md)):
  the prototypes of a standard k-means are the means of its clusters;

- `"profiles"`: one panel per cluster, with one line per observation of
  the cluster, through its values of the numerical variables in standard
  deviations from their overall means, and a thick line through the
  means of the cluster;

- `"sizes"` (default otherwise): the sizes of the clusters, as bars.
  With `fill`, a categorical variable, each bar is split between its
  levels;

- `"projection"`: the observations, coloured by cluster, and the
  prototypes, as numbered discs, on the first two principal axes of the
  data (vector data only);

- `"training"`: the quantisation error after each assignment of the
  observations, for the start that is kept;

- `"weights"`: the adaptive weights of the variables, or of several
  dissimilarities, as for a map (see
  [autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)):
  the share of each one in the dispersion during the training
  (`form = "history"`, default) or at its end (`form = "bars"`).

`"bars"` and `"profiles"` describe the clusters by the training
variables of a k-means of vector data, in the units of the data, or by
the variables of `data`. The means and the standard deviations are
weighted by the weights of the observations.

## See also

[`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md),
[summary()](https://fabrice-rossi.github.io/yasomi/reference/summary.kmeans_fit.md)
and
[`variable_importance()`](https://fabrice-rossi.github.io/yasomi/reference/variable_importance.md)
to describe a k-means by numbers.

Other k-means:
[`fit.kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md),
[`format.kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/format.kmeans_model.md),
[`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md),
[`kmeans_tidiers`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_tidiers.md),
[`predict.kmeans_numeric()`](https://fabrice-rossi.github.io/yasomi/reference/predict.kmeans_numeric.md),
[`som_plotly.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.kmeans_fit.md),
[`summary.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/summary.kmeans_fit.md)

Other graphical tools:
[`autoplot.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md),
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
[`som_plotly.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.som_super_cluster.md),
[`som_rgl()`](https://fabrice-rossi.github.io/yasomi/reference/som_rgl.md)

## Examples

``` r
library(ggplot2)
km <- fit(kmeans_model(3, scaling = "unit_variance"), iris[1:4])
autoplot(km)

autoplot(km, type = "profiles")

autoplot(km, type = "sizes", fill = iris$Species)

autoplot(km, type = "projection")

# described by a variable that was not used to fit it
autoplot(km, data = iris["Species"])

head(fortify(km, type = "sizes"))
#>   cluster size
#> 1       1   50
#> 2       2   53
#> 3       3   47
```
