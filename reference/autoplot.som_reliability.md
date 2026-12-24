# Plot the reliability of a self-organising map

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
draws the results of
[`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md).
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
gives the data drawn by
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html).

## Usage

``` r
# S3 method for class 'som_reliability'
autoplot(object, type = c("stability", "errors", "clusters"), ...)

# S3 method for class 'som_reliability'
fortify(model, data, type = c("stability", "errors", "clusters"), ...)
```

## Arguments

- object, model:

  an object of class `"som_reliability"` (see
  [`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md)).

- type:

  the display (see Details).

- ...:

  not used.

- data:

  not used (an argument of the generic).

## Value

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
returns a ggplot object.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
returns a data frame: for `"stability"`, that of the hit map (see
[`fortify.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)),
with a `fill` column, the mean stability of the unit; for `"errors"`,
one row per measure, bootstrap map and sample, with columns `measure`
(`"quantisation error"`, `"topographic error"` or `"Kaski-Lagus error"`,
and `"log-likelihood"` for a GTM), `boot`, `sample` (`"in the bag"` or
`"out of the bag"`), `error` and `whole` (the error of the reference
map); for `"clusters"`, one row per bootstrap map and super-cluster,
with columns `boot`, `super_cluster` and `jaccard`. For a k-means,
`"stability"` gives the observations (see
[`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md)),
and the column `super_cluster` of `"clusters"` is named `cluster`. For a
GTM, `"stability"` gives the data of its posterior means (see
[`fortify.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md)),
`colour` being the stability.

## Details

The display is chosen by `type`:

- `"stability"` (default): the hit map of the reference map (see
  [`autoplot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)),
  the cells coloured by the mean stability of the neighbourhoods of the
  observations of the units; for a k-means, the stabilities of the
  observations of each cluster, as box plots; for a GTM, the posterior
  means of the observations (see
  [`autoplot.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md)),
  coloured by their stability;

- `"errors"`: the errors of the bootstrap maps, on the observations of
  the samples (in the bag) and on the other ones (out of the bag), as
  box plots, one panel per measure, with the error of the reference map
  as a dashed line;

- `"clusters"`: the Jaccard similarities of the super-clusters of the
  reference map with those of the bootstrap maps, as box plots, with
  dashed lines at 0.5 and 0.75 (needs `clusters` in
  [`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md));
  for a k-means, those of its clusters.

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
X <- scale(iris[1:4])
model <- som_model(som_grid(6, 5, topology = "hexagonal"))
reliability <- som_reliability(model, X,
  n_boot = 20,
  clusters = function(map) super_cluster(map, k = 3)
)
autoplot(reliability)

autoplot(reliability, type = "errors")

autoplot(reliability, type = "clusters")
```
