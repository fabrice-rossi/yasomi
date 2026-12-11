# Self-organising maps in tidyclust

`som_clust()` specifies a self-organising map as a tidyclust model, with
the `"yasomi"` engine: it can then be fitted with
[fit()](https://tidyclust.tidymodels.org/reference/fit.html) (on a
formula, a recipe or in a workflow), predicted, extracted and tuned with
[`tidyclust::tune_cluster()`](https://tidyclust.tidymodels.org/reference/tune_cluster.html),
as the other tidyclust models. The `"yasomi"` engine builds a
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
on a
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
and fits it with
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md).

## Usage

``` r
som_clust(
  mode = "partition",
  engine = "yasomi",
  xdim = NULL,
  ydim = NULL,
  topology = NULL,
  neighbourhood = NULL,
  max_radius = NULL
)

# S3 method for class 'som_clust'
update(
  object,
  parameters = NULL,
  xdim = NULL,
  ydim = NULL,
  topology = NULL,
  neighbourhood = NULL,
  max_radius = NULL,
  fresh = FALSE,
  ...
)

# S3 method for class 'som_clust'
format(x, ...)

# S3 method for class 'som_clust'
print(x, ...)
```

## Arguments

- mode:

  the mode of the model, `"partition"` (the only one).

- engine:

  the computational engine, `"yasomi"` (the only one).

- xdim, ydim:

  the dimensions of the grid (see
  [`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md));
  they are required to fit the model.

- topology:

  the topology of the grid, `"rectangular"` (the default) or
  `"hexagonal"` (see
  [`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)).

- neighbourhood:

  the neighbourhood kernel (see
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)).

- max_radius:

  the initial radius of the neighbourhood (see
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)).

- object:

  a `som_clust()` specification.

- parameters:

  a one-row data frame (or tibble) of parameter values, e.g. from
  [`tune::select_best()`](https://tune.tidymodels.org/reference/show_best.html).

- fresh:

  whether to replace all the arguments (`TRUE`) or only those given
  (`FALSE`, the default).

- ...:

  engine arguments to update, for
  [`update()`](https://rdrr.io/r/stats/update.html); not used by
  [`format()`](https://rdrr.io/r/base/format.html) and
  [`print()`](https://rdrr.io/r/base/print.html).

- x:

  a `som_clust()` specification.

## Value

A tidyclust model specification of class
`c("som_clust", "cluster_spec")`.

## Details

The model is registered with tidyclust (through modelenv) when yasomi is
loaded, if tidyclust is installed.

## Engine arguments

The arguments of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
that are not main arguments of `som_clust()` are engine arguments, given
with
[`tidyclust::set_engine()`](https://parsnip.tidymodels.org/reference/set_engine.html):
`normalised`, `assignment`, `min_radius`, `steps`, `decrease`,
`algorithm` and `init`, e.g.
`set_engine("yasomi", steps = 50, init = som_init_random())`. The
defaults are those of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md).

## Clusters

The clusters are the units of the map, labelled `Cluster_1`,
`Cluster_2`, ... in the order of the units on the grid (see
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)):
`Cluster_5` is always the fifth unit, unlike the other tidyclust models,
which number their clusters by order of first appearance in the data.
The empty units are kept as levels of the factors returned by
[`predict()`](https://rdrr.io/r/stats/predict.html) and
[`tidyclust::extract_cluster_assignment()`](https://tidyclust.tidymodels.org/reference/extract_cluster_assignment.html).
The `prefix` argument of
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`tidyclust::extract_cluster_assignment()`](https://tidyclust.tidymodels.org/reference/extract_cluster_assignment.html)
and
[`tidyclust::extract_centroids()`](https://tidyclust.tidymodels.org/reference/extract_centroids.html)
changes the labels (e.g. `prefix = "Unit_"`), but the silhouette of
tidyclust needs the default labels.

[`tidyclust::extract_centroids()`](https://tidyclust.tidymodels.org/reference/extract_centroids.html)
gives the prototypes of the units, and the sums of squares of tidyclust
([`tidyclust::sse_within_total()`](https://tidyclust.tidymodels.org/reference/sse_within_total.html),
...) are computed around them. The fitted map itself, with all the tools
of yasomi (displays, quality measures), is given by
[`tidyclust::extract_fit_engine()`](https://hardhat.tidymodels.org/reference/hardhat-extract.html).

Only vector data are supported, since tidyclust passes the predictors as
a matrix: the relational and kernel maps are fitted with
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md)
directly. The case weights of tidymodels are not supported.

## See also

[`xdim()`](https://fabrice-rossi.github.io/yasomi/reference/xdim.md) and
the other tuning parameters of `som_clust()`.

Other tidyclust:
[`xdim()`](https://fabrice-rossi.github.io/yasomi/reference/xdim.md)

## Examples

``` r
library(tidyclust)
X <- as.data.frame(scale(iris[1:4]))
spec <- som_clust(xdim = 5, ydim = 4, topology = "hexagonal") |>
  set_engine("yasomi", steps = 30)
spec
#> 
#> ── Self-organising map cluster specification (partition) ──
#> 
#> • Main arguments: `xdim = 5`, `ydim = 4`, and `topology = "hexagonal"`.
#> • Engine arguments: `steps = 30`.
#> • Computational engine: "yasomi".
fitted <- fit(spec, ~., data = X)
predict(fitted, X[c(1, 51, 101), ])
#> # A tibble: 3 × 1
#>   .pred_cluster
#>   <fct>        
#> 1 Cluster_12   
#> 2 Cluster_18   
#> 3 Cluster_19   
extract_centroids(fitted)
#> # A tibble: 20 × 5
#>    .cluster   Sepal.Length Sepal.Width Petal.Length Petal.Width
#>    <fct>             <dbl>       <dbl>        <dbl>       <dbl>
#>  1 Cluster_1       -1.40        0.0394      -1.32      -1.33   
#>  2 Cluster_2       -1.49       -1.36        -1.26      -1.11   
#>  3 Cluster_3       -0.713      -1.48        -0.0201    -0.0231 
#>  4 Cluster_4        0.305      -1.84         0.400      0.171  
#>  5 Cluster_5        0.138      -0.991        0.752      0.753  
#>  6 Cluster_6       -1.10        0.681       -1.26      -1.23   
#>  7 Cluster_7       -0.612      -0.273       -0.444     -0.460  
#>  8 Cluster_8       -0.0742     -0.798        0.219      0.00910
#>  9 Cluster_9        0.708      -0.594        0.592      0.470  
#> 10 Cluster_10       0.593      -0.697        0.978      1.08   
#> 11 Cluster_11      -0.934       1.47        -1.29      -1.25   
#> 12 Cluster_12      -0.762       0.943       -1.29      -1.18   
#> 13 Cluster_13      -0.228      -0.186        0.229      0.210  
#> 14 Cluster_14       0.385      -0.226        0.496      0.437  
#> 15 Cluster_15       0.964      -0.0197       0.894      1.08   
#> 16 Cluster_16      -0.392       2.23        -1.30      -1.20   
#> 17 Cluster_17      -0.161       0.823       -0.486     -0.452  
#> 18 Cluster_18       0.767       0.320        0.510      0.455  
#> 19 Cluster_19       0.943       0.537        1.09       1.50   
#> 20 Cluster_20       1.98        0.0600       1.44       1.07   
sse_ratio(fitted)
#> # A tibble: 1 × 3
#>   .metric   .estimator .estimate
#>   <chr>     <chr>          <dbl>
#> 1 sse_ratio standard      0.0612

# the fitted map, with the tools of yasomi
map <- extract_fit_engine(fitted)
quantisation_error(map)
#> [1] 0.2433602
```
