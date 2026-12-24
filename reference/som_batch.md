# Batch training algorithm of a self-organising map

`som_batch()` gives the batch training algorithm of a self-organising
map and its parameters, for
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
or those of a k-means, for
[`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md),
whose help page says how they apply. At each epoch, every observation is
assigned to its best matching unit, then every prototype is replaced by
a weighted mean of the observations, the weights being the influences of
the units of the observations on the unit of the prototype (Kohonen,
2001).

## Usage

``` r
som_batch(
  annealing = c("continuous", "stepwise"),
  max_iter = NULL,
  cut = 1e-07,
  robust = FALSE,
  adaptive = FALSE
)
```

## Arguments

- annealing:

  the annealing mode, `"continuous"` (default) or `"stepwise"`.

- max_iter:

  the maximum number of epochs for one radius in the `"stepwise"`
  annealing, 75 by default. It is not used in the `"continuous"`
  annealing, which performs one epoch for each radius. For a k-means,
  the maximum number of iterations, 75 by default, whatever the
  annealing.

- cut:

  the minimal influence taken into account by the SOM for vector data
  (the variants for dissimilarities and kernels use all the influences).

- robust:

  the robust updates: `FALSE` (default), `TRUE` (Huber's weights,
  [`som_robust()`](https://fabrice-rossi.github.io/yasomi/reference/som_robust.md))
  or a specification made by
  [`som_robust()`](https://fabrice-rossi.github.io/yasomi/reference/som_robust.md).

- adaptive:

  the adaptive weights of the variables, or of several dissimilarities:
  `FALSE` (default), `TRUE` (one weight per variable or dissimilarity,
  [`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md))
  or a specification made by
  [`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md).

## Value

An object of class `"som_batch"` and `"som_algorithm"`, a list with
components `annealing`, `max_iter` (`NULL` when it is not given in the
`"continuous"` annealing), `cut`, `robust` and `adaptive` (the
specifications of the robust updates and of the adaptive weights, `NULL`
without them).

## Details

In the `"continuous"` annealing (default), the algorithm performs one
epoch for each radius. In the `"stepwise"` annealing, it performs epochs
with the same radius until the assignment of the observations to the
units no longer changes, for at most `max_iter` epochs, then moves to
the next radius. The training always ends with an assignment: the unit
of each observation in the fitted map is its best matching unit for the
final prototypes. In the `"continuous"` annealing, a final assignment
follows the last update of the prototypes; in the `"stepwise"`
annealing, the prototypes are not updated after the last epoch, and a
final assignment, which repeats it, is recorded in the training trace
when this epoch changed the assignment.

Two options change the updates. With `robust`, they are robust to the
outliers (see
[`som_robust()`](https://fabrice-rossi.github.io/yasomi/reference/som_robust.md)).
With `adaptive`, the weights of the variables, or of several
dissimilarities, are adapted during the training (see
[`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md)).
They cannot be combined.

## References

Kohonen, T. (2001) *Self-Organizing Maps*, 3rd edition, Springer Series
in Information Sciences 30, Springer.

## See also

Other SOM fitting:
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md),
[`fit.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md),
[`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md),
[`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md),
[`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md),
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md),
[`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
[`som_median()`](https://fabrice-rossi.github.io/yasomi/reference/som_median.md),
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
[`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md),
[`som_robust()`](https://fabrice-rossi.github.io/yasomi/reference/som_robust.md),
[`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md),
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md),
[`suggest_grid()`](https://fabrice-rossi.github.io/yasomi/reference/suggest_grid.md),
[`update.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/update.som_model.md)

## Examples

``` r
som_batch()
#> Batch algorithm, continuous annealing (one epoch per radius).
model <- som_model(som_grid(6, 5), algorithm = som_batch("stepwise"))

# robust updates
som_batch(robust = TRUE)
#> Batch algorithm, continuous annealing (one epoch per radius), Huber's robust
#> weights (tuning 2).
som_batch(robust = som_robust("median"))
#> Batch algorithm, continuous annealing (one epoch per radius), coordinate-wise
#> medians.

# adaptive weights of the variables
model <- som_model(som_grid(6, 5),
  algorithm = som_batch(adaptive = TRUE),
  scaling = "unit_variance"
)
map <- fit(model, iris[1:4])
map$variable_weights
#> Sepal.Length  Sepal.Width Petal.Length  Petal.Width 
#>    0.7517867    0.3171728    2.2584705    1.8569276 
```
