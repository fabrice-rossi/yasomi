# Change the arguments of a SOM specification

[`update()`](https://rdrr.io/r/stats/update.html) changes some arguments
of a SOM specification created by
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
and resolves again the defaults of the other ones: for instance, the
default number of radii follows a new `max_radius` or a new algorithm.

## Usage

``` r
# S3 method for class 'som_model'
update(object, ...)
```

## Arguments

- object:

  a SOM specification, created by
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md).

- ...:

  arguments of
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
  to change, by name; `NULL` restores the default value of an argument.

## Value

The updated SOM specification, an object of class `"som_model"`.

## See also

Other SOM fitting:
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md),
[`fit.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md),
[`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md),
[`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md),
[`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md),
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md),
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md),
[`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
[`som_median()`](https://fabrice-rossi.github.io/yasomi/reference/som_median.md),
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
[`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md),
[`som_robust()`](https://fabrice-rossi.github.io/yasomi/reference/som_robust.md),
[`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md),
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md),
[`suggest_grid()`](https://fabrice-rossi.github.io/yasomi/reference/suggest_grid.md)

## Examples

``` r
model <- som_model(som_grid(6, 5))
model
#> 
#> ── Self-organising map specification ──
#> 
#> • Grid: rectangular grid of 6 x 5 units, diameter 7.81.
#> • Training: batch algorithm, continuous annealing with 32 radii from 5.207 down
#> to 0.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.
#> • Initialisation: principal component analysis.
update(model, neighbourhood = "linear", max_radius = 3)
#> 
#> ── Self-organising map specification ──
#> 
#> • Grid: rectangular grid of 6 x 5 units, diameter 7.81.
#> • Training: batch algorithm, continuous annealing with 20 radii from 2 down to
#> 0.
#> • Neighbourhood: linear kernel, normalised, single assignment rule.
#> • Initialisation: principal component analysis.
```
