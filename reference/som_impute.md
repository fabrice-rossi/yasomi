# Impute missing values with a self-organising map

`som_impute()` fills the missing values of vector data with the
corresponding values of the prototype of their best matching unit
(Cottrell and Letrémy, 2005).

## Usage

``` r
som_impute(object, new_data = NULL)
```

## Arguments

- object:

  a map fitted to vector data, an object of class `"som_numeric"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)), or a
  k-means clustering of vector data (see
  [fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md)).

- new_data:

  a matrix or a data frame of observations with the variables of the
  map, or `NULL` (default) for the training data, which must have been
  kept in the map.

## Value

The data with their missing values replaced, in their original units
(when the specification scales the data, see the `scaling` argument of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
the imputed values are the prototypes in the original units): a data
frame when `new_data` is a data frame, a numeric matrix otherwise. For a
map fitted with factors or a formula (see
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md)),
a data frame of its variables (those of the formula, such as `log(x)`),
each missing factor taking the level of largest proportion in the
prototype (the indicators of the prototypes are the proportions of the
levels in the neighbourhood of the unit). The best matching units of the
training data are those of the map (its `unit` component), those of new
data are computed as by
[`predict()`](https://rdrr.io/r/stats/predict.html).

## Details

A map can be fitted to vector data with missing values: the distances
between an observation and the prototypes are computed on its observed
variables only, and each variable of a prototype is updated from the
observed values of this variable (see
[`fit()`](https://generics.r-lib.org/reference/fit.html)). The prototype
of the best matching unit of an observation then gives a value to each
of its missing variables. The imputed values are those of a weighted
mean of similar observations, the influence of the neighbouring units
decreasing with the final radius of the training.

## References

Cottrell, M. and Letrémy, P. (2005) Missing values: processing with the
Kohonen algorithm, in: *Proceedings of Applied Stochastic Models and
Data Analysis (ASMDA 2005)*, pp. 489–496.

## See also

[`fit()`](https://generics.r-lib.org/reference/fit.html) for the
training with missing values.

Other fitted map tools:
[`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md),
[`format.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/format.som_fit.md),
[`level_deviations()`](https://fabrice-rossi.github.io/yasomi/reference/level_deviations.md),
[`predict.som_numeric()`](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md),
[`project_graph()`](https://fabrice-rossi.github.io/yasomi/reference/project_graph.md),
[`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md),
[`som_association()`](https://fabrice-rossi.github.io/yasomi/reference/som_association.md),
[`split_by_unit()`](https://fabrice-rossi.github.io/yasomi/reference/split_by_unit.md),
[`tidiers`](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md),
[`variable_importance()`](https://fabrice-rossi.github.io/yasomi/reference/variable_importance.md)

## Examples

``` r
X <- scale(iris[1:4])
# remove one value in ten
set.seed(1)
missing <- matrix(runif(length(X)) < 0.1, nrow(X))
incomplete <- X
incomplete[missing] <- NA
map <- fit(som_model(som_grid(6, 5)), incomplete)
imputed <- som_impute(map)
# mean absolute error of the imputation
mean(abs(imputed[missing] - X[missing]))
#> [1] 0.3539353
# against the means of the variables
means <- matrix(colMeans(incomplete, na.rm = TRUE), nrow(X), 4,
  byrow = TRUE
)
mean(abs(means[missing] - X[missing]))
#> [1] 0.9088815
```
