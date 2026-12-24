# Importance of the variables in the assignments of a map

`variable_importance()` measures how much each variable of a map fitted
to vector data matters for the assignment of the observations to the
units, by permutation: the values of the variable are permuted at random
between the observations, which are then assigned to the units of the
map ([`predict()`](https://rdrr.io/r/stats/predict.html)). The
importance of the variable is the proportion of the observations
assigned to another unit than with the original values, the global
permutation percent change of Scholbeck et al. (2023), and the relative
increase of the quantisation error
([`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md)).

## Usage

``` r
variable_importance(object, new_data = NULL, n_perm = 10, weights = NULL)
```

## Arguments

- object:

  a map, or a k-means clustering, fitted to vector data.

- new_data:

  `NULL` (default) for the training data, or new data, in the units of
  the training data (with the variables of the data frame or of the
  formula used to fit the map).

- n_perm:

  the number of permutations of each variable.

- weights:

  `NULL` (default) for the weights of the training observations (or no
  weights with `new_data`), or the weights of the observations.

## Value

An object of class `"som_importance"`, a data frame with one row per
variable and columns `variable`, `changed` (the mean proportion of
observations assigned to another unit, weighted by the weights of the
observations), `changed_sd` (its standard deviation over the
permutations), `error_increase` (the mean relative increase of the
quantisation error) and `error_increase_sd`, sorted by decreasing
`changed`. Its
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_importance.md)
method draws them.

## Details

The two measures answer different questions. A variable that the map
represents well has a large error increase: its values vary much between
the units and little within them. But when it is correlated with other
variables, these still locate the observations once it is permuted, and
few of them change their units: the proportion of changed assignments
measures the information that the variable alone brings to the
assignment, often a distinction between neighbouring units. Use
[`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)
and the component planes
([`autoplot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md))
to see how the variables are organised on the map.

The variables are those of the user: a factor or a term of the formula
of the map, such as `poly(x, 2)`, is permuted as a whole, all its
columns together, so that each observation keeps a single level (see the
section "Factors" of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)).

The permutations use the random number generator of R: set its seed with
[`set.seed()`](https://rdrr.io/r/base/Random.html) to reproduce the
results.

## References

Scholbeck, C. A., Funk, H. and Casalicchio, G. (2023) Algorithm-agnostic
feature attributions for clustering, in: L. Longo (ed.), *Explainable
Artificial Intelligence (xAI 2023)*, vol. 1901 of Communications in
Computer and Information Science, Springer, pp. 217–240.

## See also

[`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)
to describe the units by the variables.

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
[`tidiers`](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md)

## Examples

``` r
X <- scale(iris[1:4])
map <- fit(som_model(som_grid(5, 4, topology = "hexagonal")), X)
set.seed(1)
variable_importance(map)
#>       variable   changed changed_sd error_increase error_increase_sd
#> 1  Sepal.Width 0.6873333 0.03180962       1.436802         0.1187518
#> 2 Sepal.Length 0.5906667 0.02651810       4.147529         0.4194551
#> 3  Petal.Width 0.4966667 0.02615245       5.707688         0.3397597
#> 4 Petal.Length 0.4460000 0.05120282       6.169057         0.6905329
```
