# Engine functions of `som_clust()`

The functions that tidyclust calls to fit and predict a
[`som_clust()`](https://fabrice-rossi.github.io/yasomi/reference/som_clust.md)
specification with the `"yasomi"` engine. They are exported for
tidyclust only: use
[`tidyclust::fit.cluster_spec()`](https://tidyclust.tidymodels.org/reference/fit.html)
and [`predict()`](https://rdrr.io/r/stats/predict.html).

## Usage

``` r
.som_clust_fit_yasomi(
  x,
  xdim = NULL,
  ydim = NULL,
  topology = "rectangular",
  wrap = "none",
  ...
)

.som_clust_predict_yasomi(object, new_data, prefix = "Cluster_")
```

## Arguments

- x:

  a numeric matrix of predictors.

- xdim, ydim, topology, wrap:

  the grid (see
  [`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)).

- ...:

  the other arguments of
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md).

- object:

  a map fitted to vector data.

- new_data:

  a numeric matrix of new predictors.

- prefix:

  the prefix of the cluster labels.

## Value

`.som_clust_fit_yasomi()` gives the fitted map (see
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md)),
`.som_clust_predict_yasomi()` the factor of the clusters of the new
observations.
