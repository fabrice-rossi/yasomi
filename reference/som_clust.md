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
  wrap = NULL,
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
  wrap = NULL,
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

- wrap:

  the edges of the grid that are glued, `"none"` (the default, a sheet),
  `"horizontal"` or `"vertical"` (a cylinder) or `"both"` (a torus) (see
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
`algorithm`, `init`, `scaling`, `factors` and `ordered`, e.g.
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
gives the prototypes of the units in the units of the data, as
[tidy()](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md)
(the scaling of the map undone, a factor by the proportions of its
levels), and the sums of squares of tidyclust
([`tidyclust::sse_within_total()`](https://tidyclust.tidymodels.org/reference/sse_within_total.html),
...) are computed around them, in the same units. The fitted map itself,
with all the tools of yasomi (displays, quality measures), is given by
[`tidyclust::extract_fit_engine()`](https://hardhat.tidymodels.org/reference/hardhat-extract.html).

Only vector data are supported, since tidyclust passes the predictors as
a data frame: the relational and kernel maps are fitted with
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md)
directly. The case weights of tidymodels are not supported. The engine
codes the factors itself: the factors of a formula, given to
[fit()](https://tidyclust.tidymodels.org/reference/fit.html) or to a
workflow, and those left by a recipe reach
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md),
which codes them by the indicators of all their levels, weighted by the
engine argument `factors` (see the section "Factors" of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md));
the indicators made by a recipe (e.g.
[`recipes::step_dummy()`](https://recipes.tidymodels.org/reference/step_dummy.html))
are numerical variables used as they are.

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
#> 1 Cluster_6    
#> 2 Cluster_4    
#> 3 Cluster_5    
extract_centroids(fitted)
#> # A tibble: 20 × 5
#>    .cluster   Sepal.Length Sepal.Width Petal.Length Petal.Width
#>    <fct>             <dbl>       <dbl>        <dbl>       <dbl>
#>  1 Cluster_1        -0.579      1.94        -1.27       -1.20  
#>  2 Cluster_2        -0.613      0.902       -1.28       -1.24  
#>  3 Cluster_3         0.367      0.488        0.471       0.534 
#>  4 Cluster_4         1.10       0.0724       0.542       0.407 
#>  5 Cluster_5         1.24       0.831        1.22        1.44  
#>  6 Cluster_6        -1.09       0.908       -1.29       -1.22  
#>  7 Cluster_7        -0.499      0.373       -0.459      -0.426 
#>  8 Cluster_8         0.210     -0.169        0.526       0.567 
#>  9 Cluster_9         0.938      0.0293       0.919       1.19  
#> 10 Cluster_10        1.89      -0.296        1.41        1.04  
#> 11 Cluster_11       -1.38       0.0617      -1.33       -1.33  
#> 12 Cluster_12       -0.994     -0.0857      -0.806      -0.786 
#> 13 Cluster_13       -0.309     -0.422        0.240       0.183 
#> 14 Cluster_14        0.551     -0.525        0.492       0.252 
#> 15 Cluster_15        0.666     -0.710        0.911       0.931 
#> 16 Cluster_16       -1.54      -1.50        -1.30       -1.13  
#> 17 Cluster_17       -0.796     -1.60        -0.0643     -0.0634
#> 18 Cluster_18       -0.153     -1.15         0.131      -0.0861
#> 19 Cluster_19        0.423     -1.51         0.641       0.418 
#> 20 Cluster_20       -0.108     -0.827        0.728       1.09  
sse_ratio(fitted)
#> # A tibble: 1 × 3
#>   .metric   .estimator .estimate
#>   <chr>     <chr>          <dbl>
#> 1 sse_ratio standard      0.0571

# the fitted map, with the tools of yasomi
map <- extract_fit_engine(fitted)
quantisation_error(map)
#> [1] 0.2268344
```
