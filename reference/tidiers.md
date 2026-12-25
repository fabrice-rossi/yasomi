# Tidy summaries of a fitted self-organising map

These methods of the generics of the broom package describe a fitted
self-organising map with data frames:

## Usage

``` r
# S3 method for class 'som_fit'
augment(x, data = NULL, ...)

# S3 method for class 'som_fit'
tidy(x, ...)

# S3 method for class 'som_fit'
glance(x, ...)

# S3 method for class 'gtm_fit'
augment(x, data = NULL, ...)

# S3 method for class 'gtm_fit'
glance(x, ...)
```

## Arguments

- x:

  a fitted map, an object of class `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)).

- data:

  the training observations, a data frame or a matrix with one row per
  observation (see Details).

- ...:

  not used.

## Value

A data frame:

- [`augment()`](https://generics.r-lib.org/reference/augment.html):
  `data` (by default the training observations in their original units,
  see Details) with the columns `.unit`, the unit of each observation,
  and `.distance`, the distance between the observation and the
  prototype of its unit, computed as by the map, on the scaled and coded
  data; for a map of a contingency table without `data`, one row per row
  and per column of the table, with columns `.label`, `.type` (`"row"`
  or `"column"`), `.unit` and `.distance`, and for a map of a
  disjunctive table, one row per individual and per level, `.type` being
  `"individual"` or `"level"`; for a GTM, also `.x` and `.y`, the
  posterior mean of the observation (see
  [`posterior_means()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)),
  and `.log_likelihood`, its log-likelihood;

- [`tidy()`](https://generics.r-lib.org/reference/tidy.html): one row
  per unit, with columns `unit` (its index), `grid_x` and `grid_y` (its
  position in the prior structure), `size` (its number of observations)
  and, for a map fitted to vector data, one column per variable, or per
  level of a factor, with the prototype of the unit in the original
  units (see Details; the names are made unique if they clash with the
  other names);

- [`glance()`](https://generics.r-lib.org/reference/glance.html): one
  row with columns `units` (the number of units), `observations` (the
  number of training observations), `empty_units` (the number of units
  without observations), `quantisation_error`, `topographic_error`,
  `kaski_lagus_error` and `energy` (see
  [`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md),
  [`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md),
  [`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md)
  and
  [`som_energy()`](https://fabrice-rossi.github.io/yasomi/reference/som_energy.md);
  the last three are `NA` when the training observations needed to
  compute them were not kept); for a GTM, `log_likelihood`, `aic` and
  `bic` (see
  [logLik()](https://fabrice-rossi.github.io/yasomi/reference/logLik.gtm_fit.md))
  instead of `energy`, then `beta` (the inverse of the variance of the
  Gaussians), `nu` (the degrees of freedom of a robust noise, see
  [`gtm_robust()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_robust.md),
  infinite for Gaussians), `prototype_step` (the median distance between
  the prototypes of neighbouring units, in standard deviations of the
  noise: the grid samples the latent space well enough when it is about
  two or less, see
  [`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md)),
  `iterations` and `converged` (whether the EM algorithm converged).
  `kaski_lagus_error` is `NA` for a GTM with multinomial factors, whose
  model does not define it (see
  [fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)).

## Details

- [`augment()`](https://generics.r-lib.org/reference/augment.html) adds
  to the training observations their unit and their distance to its
  prototype;

- [`tidy()`](https://generics.r-lib.org/reference/tidy.html) gives one
  row per unit, with its position in the prior structure, its number of
  observations and, for a map fitted to vector data, its prototype;

- [`glance()`](https://generics.r-lib.org/reference/glance.html) gives
  one row of quality measures.

[`augment()`](https://generics.r-lib.org/reference/augment.html) uses
the observations kept in a map fitted to vector data when `data` is
`NULL`. For relational and kernel maps, `data` gives the observations in
any tabular form, typically the data frame from which the
dissimilarities or the kernel were computed. To assign new observations
to the units, use
[predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md).

The observations kept in the map and the prototypes are given in the
units of the data given to
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md),
whereas the map keeps them scaled and coded (`map$data` and
`map$prototypes`): the scaling of the map is undone (the `scaling`
argument of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
and the adaptive weights of
[`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md)),
and the variables of a formula are its terms, e.g. `log(x)`. The factors
(see the section "Factors" of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md))
are given back as factors by
[`augment()`](https://generics.r-lib.org/reference/augment.html). In
[`tidy()`](https://generics.r-lib.org/reference/tidy.html), a factor
coded by indicators has one column per level, named
`<variable>_<level>`, the mean of its indicator: the proportion of the
level among the observations around the unit, weighted by the
neighbourhood. An ordered factor coded by integers has its mean code.
The prototypes of a map fitted to reduced data (see
[`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md))
are given in the original variables, its observations by their principal
coordinates.

The distances are computed as in
[predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md):
for relational and kernel maps, negative squared distances are replaced
by zero, with a warning.

For a generative topographic mapping (see
[`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)),
[`augment()`](https://generics.r-lib.org/reference/augment.html) also
gives the position of each observation on the map and its
log-likelihood, and
[`glance()`](https://generics.r-lib.org/reference/glance.html) the
log-likelihood of the map and its information criteria instead of the
energy, which needs a neighbourhood.

## See also

Other fitted map tools:
[`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md),
[`format.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/format.som_fit.md),
[`level_deviations()`](https://fabrice-rossi.github.io/yasomi/reference/level_deviations.md),
[`predict.som_numeric()`](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md),
[`project_graph()`](https://fabrice-rossi.github.io/yasomi/reference/project_graph.md),
[`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md),
[`som_association()`](https://fabrice-rossi.github.io/yasomi/reference/som_association.md),
[`som_impute()`](https://fabrice-rossi.github.io/yasomi/reference/som_impute.md),
[`split_by_unit()`](https://fabrice-rossi.github.io/yasomi/reference/split_by_unit.md),
[`variable_importance()`](https://fabrice-rossi.github.io/yasomi/reference/variable_importance.md)

## Examples

``` r
map <- fit(som_model(som_grid(5, 5, topology = "hexagonal")), iris[1:4])
head(augment(map))
#>   Sepal.Length Sepal.Width Petal.Length Petal.Width .unit .distance
#> 1          5.1         3.5          1.4         0.2     6 0.1114210
#> 2          4.9         3.0          1.4         0.2     1 0.2340863
#> 3          4.7         3.2          1.3         0.2     1 0.1839593
#> 4          4.6         3.1          1.5         0.2     1 0.1223289
#> 5          5.0         3.6          1.4         0.2     6 0.1479319
#> 6          5.4         3.9          1.7         0.4     2 0.2627432
head(tidy(map))
#>   unit grid_x   grid_y size Sepal.Length Sepal.Width Petal.Length Petal.Width
#> 1    1    1.0 4.464102   17     4.673191    3.056630     1.412102   0.2006949
#> 2    2    2.0 4.464102   12     5.387623    3.836853     1.476925   0.2769936
#> 3    3    3.0 4.464102    0     5.953816    3.492283     2.942307   0.8346194
#> 4    4    4.0 4.464102    5     6.818993    3.040310     4.831398   1.5083345
#> 5    5    5.0 4.464102    5     7.238176    2.984497     6.009300   1.8443801
#> 6    6    1.5 3.598076   13     5.000225    3.452879     1.387511   0.2091257
glance(map)
#>   units observations empty_units quantisation_error topographic_error
#> 1    25          150           3          0.1071364         0.1733333
#>   kaski_lagus_error    energy
#> 1         0.9234896 0.1482399

# a relational map: the observations are given to augment()
rmap <- fit(som_model(som_grid(5, 5)), dist(iris[1:4]))
with(augment(rmap, iris), table(.unit, Species))
#>      Species
#> .unit setosa versicolor virginica
#>    1      13          0         0
#>    2      12          0         0
#>    4       0          0         5
#>    5       0          0         7
#>    6       9          0         0
#>    7       8          0         0
#>    9       0          0         4
#>    10      0          0         8
#>    11      8          0         0
#>    13      0          8         0
#>    14      0          5         0
#>    15      0          0         8
#>    16      0          4         0
#>    17      0          5         0
#>    18      0          7         0
#>    19      0          2         5
#>    20      0          0         4
#>    21      0          8         0
#>    22      0          6         1
#>    23      0          4         0
#>    24      0          1         3
#>    25      0          0         5
```
