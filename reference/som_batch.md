# Batch training algorithm of a self-organising map

`som_batch()` gives the batch training algorithm of a self-organising
map and its parameters, for
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md).
At each epoch, every observation is assigned to its best matching unit,
then every prototype is replaced by a weighted mean of the observations,
the weights being the influences of the units of the observations on the
unit of the prototype (Kohonen, 2001).

## Usage

``` r
som_batch(
  annealing = c("continuous", "stepwise"),
  max_iter = NULL,
  cut = 1e-07
)
```

## Arguments

- annealing:

  the annealing mode, `"continuous"` (default) or `"stepwise"`.

- max_iter:

  the maximum number of epochs for one radius in the `"stepwise"`
  annealing (75 by default; 1, its only meaningful value, in the
  `"continuous"` annealing).

- cut:

  the minimal influence taken into account by the SOM for vector data
  (the variants for dissimilarities and kernels use all the influences).

## Value

An object of class `"som_batch"` and `"som_algorithm"`, a list with
components `annealing`, `max_iter` and `cut`.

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

## References

Kohonen, T. (2001) *Self-Organizing Maps*, 3rd edition, Springer Series
in Information Sciences 30, Springer.

## See also

Other SOM fitting:
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md),
[`fit.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md),
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md),
[`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md),
[`update.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/update.som_model.md)

## Examples

``` r
som_batch()
#> Batch algorithm, continuous annealing (one epoch per radius).
model <- som_model(som_grid(6, 5), algorithm = som_batch("stepwise"))
```
