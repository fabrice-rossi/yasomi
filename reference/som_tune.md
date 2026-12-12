# Tune the parameters of a self-organising map

`som_tune()` selects the parameters of a self-organising map that
minimise an error criterion, with a grid search: it fits a map for each
combination of the candidate values of the arguments of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
given in `...`, and keeps the best one.

## Usage

``` r
som_tune(
  model,
  data,
  ...,
  n_init = 1,
  criterion = quantisation_error,
  weights = NULL,
  verbose = FALSE
)

# S3 method for class 'som_tune'
format(x, ...)

# S3 method for class 'som_tune'
print(x, ...)
```

## Arguments

- model:

  the specification of the map, created by
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md).

- data:

  the data to which the maps are fitted, as for
  [`fit()`](https://generics.r-lib.org/reference/fit.html): e.g. a
  matrix or data frame of observations (which should be scaled), a
  `"dist"` object or a kernel matrix.

- ...:

  the candidate values of arguments of
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
  by name (see Details).

- n_init:

  the number of fits of the configurations whose fit is random: with a
  random initialisation or the online algorithm.

- criterion:

  the error criterion, a function (see Details).

- weights:

  optional weights of the observations, as for
  [`fit()`](https://generics.r-lib.org/reference/fit.html).

- verbose:

  whether to show a progress bar during the tuning and to report the
  best configuration at its end, in a message of class
  `"yasomi_message_training"`.

- x:

  an object of class `"som_tune"`.

## Value

`som_tune()` returns an object of class `"som_tune"`, a list with
components

- `best`: the best map according to the criterion;

- `results`: a data frame with one row per fitted map, one column per
  tuned argument (the candidate values, or descriptions of them when
  they are not single numbers, strings or flags), `run` (the index of
  the fit for a configuration with a random initialisation, 1
  otherwise), `criterion` (the value of the criterion) and
  `quantisation_error`;

- `best_index`: the row of `results` of the best map;

- `parameters`: the names of the tuned arguments;

- `criterion`: the name of the criterion, and `is_quantisation`, whether
  it is
  [`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md);

- `model`: the `model` argument.

[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly and
[`format()`](https://rdrr.io/r/base/format.html) a character vector.

## Details

Each argument in `...` gives the candidate values of an argument of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md):
a vector (e.g. `max_radius = c(2, 3, 4)` or
`neighbourhood = c("gaussian", "linear")`) or a list (e.g.
`init = list(som_init_pca(), som_init_random())` or
`algorithm = list(som_batch("continuous"), som_batch("stepwise"))`).
Each combination of these values is applied to `model` with
[update()](https://fabrice-rossi.github.io/yasomi/reference/update.som_model.md),
so that the defaults of the other arguments follow (for instance, the
number of radii follows the initial radius unless `steps` is set in
`model`). Without `...`, `model` is fitted alone, which is useful with a
random initialisation and `n_init > 1`.

The configurations whose fit is random, those with a random
initialisation
([`som_init_random()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md))
or trained by the online algorithm
([`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md)),
are fitted `n_init` times; the other ones once, as their fit is
deterministic.

The criterion is a function that takes a fitted map and returns a
number: `som_tune()` selects the map with the lowest value. It must not
need new data, e.g.
[`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md)
(default),
[`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md),
[`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md)
or a combination of them. The prior structure can be tuned (with
`grid = list(...)`), but most quantisation-related criteria decrease
with the size of the grid.

## Note

This function is modelled after
[`tune()`](https://hardhat.tidymodels.org/reference/tune.html) of the
e1071 package.

## See also

[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_tune.md)
to display the results.

Other SOM fitting:
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md),
[`fit.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md),
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md),
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md),
[`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
[`som_median()`](https://fabrice-rossi.github.io/yasomi/reference/som_median.md),
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
[`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md),
[`suggest_grid()`](https://fabrice-rossi.github.io/yasomi/reference/suggest_grid.md),
[`update.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/update.som_model.md)

## Examples

``` r
X <- scale(iris[1:4])
model <- som_model(som_grid(8, 8, topology = "hexagonal"))

# choose the initial radius with Kaski and Lagus' error measure
tuned <- som_tune(model, X,
  max_radius = seq(2, 6, length.out = 5),
  criterion = kaski_lagus_error
)
tuned
#> 
#> ── Tuning of a self-organising map ──
#> 
#> • 5 fits, tuning `max_radius`.
#> • Best fit: 3, with kaski_lagus_error 0.803939 and quantisation error
#> 0.0735785.
#> • Best setting: `max_radius = 4`.
#> Best map:
#>   • Grid: hexagonal grid of 8 x 8 units, diameter 9.644.
#>   • Training: batch algorithm, continuous annealing with 20 radii from 3 down
#>   to 0.
#>   • Neighbourhood: gaussian kernel, not normalised, single assignment rule.
tuned$results
#>   max_radius run criterion quantisation_error
#> 1          2   1 0.8304094         0.06915644
#> 2          3   1 0.8496748         0.06635052
#> 3          4   1 0.8039386         0.07357850
#> 4          5   1 0.8978832         0.07508150
#> 5          6   1 0.8251828         0.06876669
head(u_matrix(tuned$best))
#>   unit x        y  distance
#> 1    1 1 7.062178 0.8699654
#> 2    2 2 7.062178 0.6740595
#> 3    3 3 7.062178 1.1092855
#> 4    4 4 7.062178 1.2453668
#> 5    5 5 7.062178 0.6414316
#> 6    6 6 7.062178 0.7073755

# compare neighbourhood kernels and initialisations, with weights
tuned <- som_tune(model, X,
  neighbourhood = c("gaussian", "linear"),
  init = list(som_init_pca(), som_init_random()),
  n_init = 3,
  weights = c(rep(3, 50), rep(1, 100))
)
tuned$results
#>   neighbourhood                         init run  criterion quantisation_error
#> 1      gaussian principal component analysis   1 0.05803108         0.05803108
#> 2        linear principal component analysis   1 0.05832446         0.05832446
#> 3      gaussian        random (observations)   1 0.05418321         0.05418321
#> 4      gaussian        random (observations)   2 0.05369628         0.05369628
#> 5      gaussian        random (observations)   3 0.05637577         0.05637577
#> 6        linear        random (observations)   1 0.06150819         0.06150819
#> 7        linear        random (observations)   2 0.05294258         0.05294258
#> 8        linear        random (observations)   3 0.05839237         0.05839237
```
