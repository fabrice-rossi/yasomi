# Self-organising maps with tidyclust

[tidyclust](https://tidyclust.tidymodels.org/) brings clustering methods
to [tidymodels](https://www.tidymodels.org/): a model is specified,
fitted (possibly in a workflow, with a preprocessing recipe), used to
predict the clusters of new observations, assessed with clustering
metrics and tuned on resamples. yasomi provides
[`som_clust()`](https://fabrice-rossi.github.io/yasomi/reference/som_clust.md),
a tidyclust model with the `"yasomi"` engine, in which the clusters are
the units of a self-organising map fitted to vector data. The model is
available when tidyclust is installed.

``` r

library(yasomi)
library(tidyclust)
library(ggplot2)
```

## Specifying and fitting a map

[`som_clust()`](https://fabrice-rossi.github.io/yasomi/reference/som_clust.md)
specifies a map by the dimensions and the topology of its grid, its
neighbourhood kernel and its initial radius (see
[`vignette("grids", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/grids.md)).
The other arguments of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
are engine arguments, given by
[`set_engine()`](https://parsnip.tidymodels.org/reference/set_engine.html):
here, the number of radii of the training.

``` r

spec <- som_clust(xdim = 6, ydim = 5, topology = "hexagonal") |>
  set_engine("yasomi", steps = 40)
spec
#> 
#> ── Self-organising map cluster specification (partition) ──
#> 
#> • Main arguments: `xdim = 6`, `ydim = 5`, and `topology = "hexagonal"`.
#> • Engine arguments: `steps = 40`.
#> • Computational engine: "yasomi".
```

The map is fitted to the four measurements of the `iris` data set, in a
workflow whose recipe scales them.

``` r

measures <- iris[1:4]
recipe <- recipes::recipe(~., data = measures) |>
  recipes::step_normalize(recipes::all_numeric_predictors())
map_workflow <- workflows::workflow(recipe, spec)
fitted <- fit(map_workflow, data = measures)
fitted
#> ══ Workflow [trained] ══════════════════════════════════════════════════════════
#> Preprocessor: Recipe
#> Model: som_clust()
#> 
#> ── Preprocessor ────────────────────────────────────────────────────────────────
#> 1 Recipe Step
#> 
#> • step_normalize()
#> 
#> ── Model ───────────────────────────────────────────────────────────────────────
#> 
#> ── Self-organising map ──
#> 
#> • Grid: hexagonal grid of 6 x 5 units, diameter 6.083.
#> • Training: batch algorithm, continuous annealing with 40 radii from 4.055 down
#> to 0.
#> • Neighbourhood: gaussian kernel, not normalised, single assignment rule.
```

## Clusters and predictions

The clusters are the units of the map, labelled `Cluster_1`,
`Cluster_2`, … in the order of the units on the grid (see
[`vignette("grids", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/grids.md)),
and not by order of first appearance in the data as in the other
tidyclust models: the label of a cluster gives its position on the map.
The empty units are kept as levels of the factors.

``` r

extract_cluster_assignment(fitted)
#> # A tibble: 150 × 1
#>    .cluster  
#>    <fct>     
#>  1 Cluster_13
#>  2 Cluster_1 
#>  3 Cluster_7 
#>  4 Cluster_1 
#>  5 Cluster_13
#>  6 Cluster_26
#>  7 Cluster_7 
#>  8 Cluster_13
#>  9 Cluster_1 
#> 10 Cluster_1 
#> # ℹ 140 more rows
extract_centroids(fitted)
#> # A tibble: 30 × 5
#>    .cluster   Sepal.Length Sepal.Width Petal.Length Petal.Width
#>    <fct>             <dbl>       <dbl>        <dbl>       <dbl>
#>  1 Cluster_1       -1.37       -0.0673       -1.32      -1.33  
#>  2 Cluster_2       -1.56       -1.46         -1.35      -1.17  
#>  3 Cluster_3       -1.000      -1.72         -0.264     -0.223 
#>  4 Cluster_4       -0.508      -1.43          0.128      0.0648
#>  5 Cluster_5        0.368      -1.76          0.456      0.220 
#>  6 Cluster_6        0.0769     -0.953         0.768      0.804 
#>  7 Cluster_7       -1.35        0.427        -1.35      -1.29  
#>  8 Cluster_8       -0.704      -0.414        -0.418     -0.436 
#>  9 Cluster_9       -0.261      -0.917         0.138     -0.0151
#> 10 Cluster_10       0.145      -0.996         0.324      0.167 
#> # ℹ 20 more rows
predict(fitted, measures[c(1, 51, 101), ])
#> # A tibble: 3 × 1
#>   .pred_cluster
#>   <fct>        
#> 1 Cluster_13   
#> 2 Cluster_22   
#> 3 Cluster_29
```

The `prefix` argument of
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`extract_cluster_assignment()`](https://tidyclust.tidymodels.org/reference/extract_cluster_assignment.html)
and
[`extract_centroids()`](https://tidyclust.tidymodels.org/reference/extract_centroids.html)
changes the prefix of the labels (but the silhouette of tidyclust needs
the default prefix).

## Metrics

The metrics of tidyclust apply to the map: the sums of squares within
the clusters and their ratio to the total sum of squares, and the
average silhouette of the observations (which needs the cluster
package).

``` r

sse_within_total(fitted)
#> # A tibble: 1 × 3
#>   .metric          .estimator .estimate
#>   <chr>            <chr>          <dbl>
#> 1 sse_within_total standard        21.3
sse_ratio(fitted)
#> # A tibble: 1 × 3
#>   .metric   .estimator .estimate
#>   <chr>     <chr>          <dbl>
#> 1 sse_ratio standard      0.0357
silhouette_avg(fitted, new_data = measures)
#> # A tibble: 1 × 3
#>   .metric        .estimator .estimate
#>   <chr>          <chr>          <dbl>
#> 1 silhouette_avg standard       0.212
```

## The map of yasomi

[`extract_fit_engine()`](https://hardhat.tidymodels.org/reference/hardhat-extract.html)
gives the fitted map of yasomi, with its displays and quality measures,
for instance the distribution of the species over the units of the map.

``` r

map <- extract_fit_engine(fitted)
kaski_lagus_error(map)
#> [1] 1.046858
autoplot(map, type = "data", values = iris$Species)
```

![A hexagonal grid of 5 rows of 6 cells with, in each non-empty cell,
bars of the numbers of setosa (red), versicolor (green) and virginica
(blue) irises of the unit. The setosa irises are in the two left
columns, the versicolor irises in the middle columns and the virginica
irises in the right ones; a few units have both versicolor and virginica
irises.](tidyclust_files/figure-html/species-1.png)

## Tuning

The arguments of
[`som_clust()`](https://fabrice-rossi.github.io/yasomi/reference/som_clust.md)
can be tuned with
[`tune_cluster()`](https://tidyclust.tidymodels.org/reference/tune_cluster.html),
over a grid of values and on resamples of the data;
[`xdim()`](https://fabrice-rossi.github.io/yasomi/reference/xdim.md),
[`ydim()`](https://fabrice-rossi.github.io/yasomi/reference/xdim.md),
[`topology()`](https://fabrice-rossi.github.io/yasomi/reference/xdim.md),
[`neighbourhood()`](https://fabrice-rossi.github.io/yasomi/reference/xdim.md)
and
[`max_radius()`](https://fabrice-rossi.github.io/yasomi/reference/xdim.md)
give their dials parameters. Here, the dimensions of the grid are tuned
by 5-fold cross-validation.

``` r

spec_tune <- som_clust(
  xdim = tune::tune(), ydim = tune::tune(), topology = "hexagonal"
) |>
  set_engine("yasomi", steps = 40)
set.seed(1)
folds <- rsample::vfold_cv(measures, v = 5)
sizes <- expand.grid(xdim = 2:8, ydim = 2:6)
sizes <- sizes[sizes$ydim <= sizes$xdim, ]
results <- tune_cluster(
  workflows::workflow(recipe, spec_tune),
  resamples = folds,
  grid = sizes,
  metrics = cluster_metric_set(sse_within_total, sse_ratio, silhouette_avg)
)
tune::show_best(results, metric = "silhouette_avg", n = 3)
#> # A tibble: 3 × 8
#>    xdim  ydim .metric        .estimator  mean     n std_err .config         
#>   <int> <int> <chr>          <chr>      <dbl> <int>   <dbl> <chr>           
#> 1     2     2 silhouette_avg standard   0.387     5 0.00842 pre0_mod01_post0
#> 2     3     2 silhouette_avg standard   0.326     5 0.0144  pre0_mod02_post0
#> 3     3     3 silhouette_avg standard   0.281     5 0.0306  pre0_mod03_post0
autoplot(results)
```

![Three line plots of a metric against the number of columns of the
grid, from 2 to 8, with one line per number of rows, from 2 to 6. The
average silhouette decreases from 0.39 for the grid of 2 by 2 units to
about 0.13 for the largest grids. The ratio of the sums of squares and
the sum of squares within the clusters decrease as the number of units
grows, from 0.20 and 24 for the grid of 2 by 2 units to 0.05 and 7 for
the largest grids.](tidyclust_files/figure-html/tuning-1.png)

As for any clustering method, these metrics depend strongly on the
number of clusters, here the number of units: the sums of squares
decrease as the grid grows, while the silhouette favours the smallest
grids. They do not assess the topology of the map, which is what a
self-organising map adds to a clustering. To choose the parameters of a
map that represents the data faithfully,
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
in yasomi uses criteria such as Kaski and Lagus’ topographic error (see
[`vignette("yasomi", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/yasomi.md)).
