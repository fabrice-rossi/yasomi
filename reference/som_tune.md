# Tune the parameters of a self-organising map

`som_tune()` selects the parameters of a self-organising map, or of a
generative topographic mapping, that minimise an error criterion, with a
grid search: it fits a map for each combination of the candidate values
of the arguments of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
(or
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md))
given in `...`, and keeps the best one.

## Usage

``` r
som_tune(
  model,
  data,
  ...,
  n_init = 1,
  criterion = NULL,
  measures = NULL,
  weights = NULL,
  folds = NULL,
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
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
  or
  [`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md),
  or of a k-means, created by
  [`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md).

- data:

  the data to which the maps are fitted, as for
  [`fit()`](https://generics.r-lib.org/reference/fit.html): e.g. a
  matrix or data frame of observations (which should be scaled), a
  `"dist"` object or a kernel matrix.

- ...:

  the candidate values of arguments of
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
  (or of
  [`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md)
  or
  [`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md)),
  by name (see Details).

- n_init:

  the number of fits of the configurations whose fit is random: with a
  random initialisation or the online algorithm.

- criterion:

  the error criterion, a function (see Details), or `NULL` (default) for
  [`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md)
  for a self-organising map, the negative log-likelihood per observation
  for a GTM (see the section "Generative topographic mappings") and
  minus the average silhouette width for a k-means (see the section
  "k-means").

- measures:

  other measures of the maps, recorded for every fit, which define the
  Pareto front of the tuning with the criterion: a character vector of
  the names of known measures, or a list of these names and of named
  functions (see the section "Pareto front"). `NULL` (default) records
  none.

- weights:

  optional weights of the observations, as for
  [`fit()`](https://generics.r-lib.org/reference/fit.html).

- folds:

  `NULL` (default), or the folds of the cross-validation of the
  criterion: a number of folds, at least 2, into which the observations
  are split at random, or a vector giving the fold of each observation
  (see the section "Cross-validation").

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
  they are not single numbers, strings or flags:
  `"principal component analysis"`, `"random (<method>)"`,
  `"layout of the observations in the plane (<n> neighbours)"` and
  `"given prototypes"` for the initialisations, `"batch (<annealing>)"`
  (with the method of the robust updates and `"adaptive"` when they are
  used), `"online"` and `"median (<annealing>)"` for the algorithms, the
  dimensions, topology and shape of a grid, e.g.
  `"8 x 6 hexagonal torus"`, `"sphere (<size> units)"`, and `"default"`
  for `NULL`), `run` (the index of the fit for a configuration with a
  random initialisation, 1 otherwise), `criterion` (the value of the
  criterion, cross-validated with `folds`) and `quantisation_error`;
  with `measures`, one column per measure (by its name), `front` (the
  rank of the Pareto front of the fit, `NA` with a missing value) and
  `pareto` (whether the fit is on the first front);

- `best_index`: the row of `results` of the best map;

- `parameters`: the names of the tuned arguments;

- `criterion`: the name of the criterion (`"quantisation_error"` and
  `"negative_log_likelihood"` for the defaults), and `is_quantisation`,
  whether it is
  [`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md)
  without `folds` (the column `criterion` of `results` then repeats
  `quantisation_error`);

- `model`: the `model` argument;

- with `folds`, `folds`, the fold of each observation, from 1;

- with `measures`, `objectives`, the directions (`"min"` or `"max"`) of
  the objectives of the front, named by their columns in `results`
  (`criterion` first), and `front_maps`, the maps of the first front,
  named by their rows in `results`.

[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly and
[`format()`](https://rdrr.io/r/base/format.html) a character vector.

## Details

Each argument in `...` gives the candidate values of an argument of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
(or
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md)):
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

The configurations whose fit is random are fitted `n_init` times: those
with a random initialisation
([`som_init_random()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md))
or trained by the online algorithm
([`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md)).
The other ones are fitted once, as their fit is deterministic.

The criterion is a function that takes a fitted map and returns a
number: `som_tune()` selects the map with the lowest value. It must not
need new data, e.g.
[`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md)
(the default for a self-organising map),
[`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md),
[`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md)
or a combination of them. The prior structure can be tuned (with
`grid = list(...)`), but most quantisation-related criteria decrease
with the size of the grid.

## Note

This function is modelled after
[`tune()`](https://hardhat.tidymodels.org/reference/tune.html) of the
e1071 package.

## Generative topographic mappings

With a specification created by
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md),
`som_tune()` tunes its arguments, e.g. `basis`, `width` and
`regularisation`. The default criterion is then the negative
log-likelihood per observation (see
[logLik()](https://fabrice-rossi.github.io/yasomi/reference/logLik.gtm_fit.md)),
minus the log-likelihood divided by the total weight of the
observations. On the training observations, it always favours the most
flexible mapping: compare the mappings by the log-likelihood of
observations left out of their fit, with `folds` (see the section
"Cross-validation").

## k-means

With a specification created by
[`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md),
`som_tune()` tunes its arguments, chiefly the number of clusters `k`.
The quantisation error always decreases when clusters are added, also on
observations left out, so that it cannot choose their number. The
default criterion is then minus the average silhouette width: the
silhouette of an observation (Rousseeuw, 1987) compares its mean
distance \\a\\ to the other observations of its cluster with its
smallest mean distance \\b\\ to those of another cluster, as \\(b - a) /
\max(a, b)\\, from -1 to 1. Its computing time grows as the square of
the number of observations. The measures known for a k-means are
`"quantisation_error"`, `"silhouette"`, `"explained_variance"` (the
proportion of variance explained by the clusters), `"pseudo_f"` (the
statistic of Caliński and Harabasz, 1974, see
[summary()](https://fabrice-rossi.github.io/yasomi/reference/summary.kmeans_fit.md))
and `"size"` (the number of clusters): the last one is minimised, the
three before are maximised. Each configuration is fitted by
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md),
which already keeps the best of its `n_init` starts.
[`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md)
measures the stability of the clusters of a configuration by bootstrap.

## Cross-validation

With `folds`, the criterion of each configuration is cross-validated.
The observations are split into folds, given or drawn at random (call
[`set.seed()`](https://rdrr.io/r/base/Random.html) first for a
reproducible split). Each fold is left out in turn: the map is fitted to
the other observations, the left-out ones having zero weights, which is
exactly equivalent to removing them. The criterion is computed on the
left-out observations, as `criterion(map, weights = )` with their
weights, zero for the others: the criterion must accept `weights`, as
[`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md),
[`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md)
and
[`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md)
do, which then measure the left-out observations only. The criterion of
the configuration is the mean of those of the folds, weighted by the
total weights of their observations. Each configuration is then fitted
to all the observations: these maps give `best`, the measures and the
Pareto front.

The held-out criterion measures how well a map generalises, chiefly the
log-likelihood of a GTM. Held-out quantisation errors of a
self-organising map still decrease with the size of the map (see
[`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md)).

## Pareto front

A single criterion hides the trade-off between the quantisation of the
data and the organisation of the map: the final radius, for instance,
trades one for the other. `measures` gives other measures of the maps,
recorded for every fit. A fit *dominates* another one when it is at
least as good for the criterion and every measure, and better for one of
them; the fits that no other fit dominates form the *Pareto front* of
the tuning, the best compromises, among which the choice is left to the
user. Removing the front and repeating gives the following fronts, whose
rank is recorded for every fit (a fit with a missing value has none).
`som_tune()` keeps the maps of the first front.

The measures are given by name, among:

- `"quantisation_error"`, `"topographic_error"` and
  `"kaski_lagus_error"`, the errors of
  [`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md),
  [`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md)
  and
  [`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md),
  to minimise;

- `"organisation"`, the organisation of the prototypes, the area under
  the \\R\_{NX}(K)\\ curve of their co-ranking
  ([`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md)
  with `level = "prototypes"`, see
  [`glance.som_co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/tidy.som_co_ranking.md)),
  from 0 for prototypes placed at random to 1, to maximise; it does not
  depend on the quantisation of the data;

- `"size"`, the number of units of the map, to minimise, which puts the
  size of the map among the objectives when the prior structure is
  tuned: the quantisation error always decreases with the size;

- `"log_likelihood"`, for a GTM only, the log-likelihood per observation
  of the training observations, to maximise;

or as functions that take a fitted map and return a number to minimise,
named by the names of a list (e.g.
`measures = list("organisation", spread = function(map) ...)`). The
criterion counts as an objective of the front too.
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
([`autoplot.som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_tune.md))
draws the front in the plane of two objectives.

## References

Caliński, T. and Harabasz, J. (1974) A dendrite method for cluster
analysis, *Communications in Statistics*, 3(1), 1–27.

Rousseeuw, P. J. (1987) Silhouettes: a graphical aid to the
interpretation and validation of cluster analysis, *Journal of
Computational and Applied Mathematics*, 20, 53–65.

## See also

[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_tune.md)
to display the results.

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
#> • Best fit: 3, with Kaski and Lagus' error 0.803939 and quantisation error
#> 0.0735785.
#> • Best setting: `max_radius = 4`.
#> Best map:
#>   • Grid: hexagonal grid of 8 x 8 units, diameter 9.644.
#>   • Training: batch algorithm, continuous annealing with 20 radii from 3 down
#>   to 0.
#>   • Neighbourhood: gaussian kernel, normalised, single assignment rule.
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
#> 3      gaussian        random (observations)   1 0.05233327         0.05233327
#> 4      gaussian        random (observations)   2 0.06773254         0.06773254
#> 5      gaussian        random (observations)   3 0.05508218         0.05508218
#> 6        linear        random (observations)   1 0.05494395         0.05494395
#> 7        linear        random (observations)   2 0.05494395         0.05494395
#> 8        linear        random (observations)   3 0.05587856         0.05587856

# the trade-off between the quantisation and the organisation along the
# final radius: the Pareto front
X <- scale(na.omit(countries[, 8:26]))
grid <- som_grid(8, 6, topology = "hexagonal")
tuned <- som_tune(som_model(grid), X,
  min_radius = seq(0, 2, by = 0.25), measures = "organisation"
)
tuned$results
#>   min_radius run criterion quantisation_error organisation front pareto
#> 1       0.00   1  2.702000           2.702000    0.4434215     1   TRUE
#> 2       0.25   1  2.888749           2.888749    0.4838945     1   TRUE
#> 3       0.50   1  3.264833           3.264833    0.5197180     1   TRUE
#> 4       0.75   1  3.697975           3.697975    0.5294599     1   TRUE
#> 5       1.00   1  4.059043           4.059043    0.5361801     1   TRUE
#> 6       1.25   1  4.263475           4.263475    0.5372221     1   TRUE
#> 7       1.50   1  4.566084           4.566084    0.5388247     1   TRUE
#> 8       1.75   1  4.783354           4.783354    0.5386137     2  FALSE
#> 9       2.00   1  4.992971           4.992971    0.5362105     3  FALSE
names(tuned$front_maps)
#> [1] "1" "2" "3" "4" "5" "6" "7"

# the basis functions of a GTM, by the log-likelihood of the countries
# left out of the fits
set.seed(1)
tuned <- som_tune(gtm_model(som_grid(14, 10)), X,
  basis = list(som_grid(2, 2), som_grid(3, 3)), width = c(1, 2),
  folds = 3, measures = "log_likelihood"
)
tuned
#> 
#> ── Tuning of a generative topographic mapping ──
#> 
#> • 4 fits, tuning `basis` and `width`.
#> • Criterion cross-validated over 3 folds, each map refitted to all the
#> observations.
#> • Best fit: 4, with negative log-likelihood (held out) 19.9255 and quantisation
#> error 4.48589.
#> • Best setting: `basis = "3 x 3 rectangular", width = 2`.
#> • Pareto front of the negative log-likelihood (held out) and log-likelihood: 2
#> of 4 fits (fits 2 and 4).
#> Best map:
#>   • Grid: rectangular grid of 14 x 10 units, diameter 17.2.
#>   • Basis: 9 Gaussian functions and a constant, on a rectangular grid of 3 x 3
#>   units, diameter 4.243, standard deviation 11 (width 2).
#>   • Regularisation: 0.001.
tuned$results
#>               basis width run criterion quantisation_error log_likelihood front
#> 1 2 x 2 rectangular     1   1  20.33294           5.120018      -18.27368     2
#> 2 3 x 3 rectangular     1   1  20.82746           3.790263      -16.03370     1
#> 3 2 x 2 rectangular     2   1  20.46158           5.360677      -18.50308     3
#> 4 3 x 3 rectangular     2   1  19.92550           4.485893      -17.24054     1
#>   pareto
#> 1  FALSE
#> 2   TRUE
#> 3  FALSE
#> 4   TRUE

# the number of clusters of a k-means, chosen by the silhouette
som_tune(kmeans_model(2), X, k = 2:5, measures = "explained_variance")
#> 
#> ── Tuning of a k-means ──
#> 
#> • 4 fits, tuning `k`.
#> • Best fit: 1, with minus the average silhouette width -0.382681 and
#> quantisation error 11.338.
#> • Best setting: `k = 2`.
#> • Pareto front of the minus the average silhouette width and explained
#> variance: 3 of 4 fits (fits 1, 3, and 4).
#> Best clustering:
#>   • 2 clusters of 121 observations.
```
