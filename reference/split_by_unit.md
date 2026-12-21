# Map additional variables to the units of a self-organising map

`split_by_unit()` maps additional variables, typically variables that
were not used to fit the map (e.g. factors), to the units of a fitted
self-organising map.

## Usage

``` r
split_by_unit(som, values)
```

## Arguments

- som:

  a fitted map, an object of class `"som_fit"`.

- values:

  a vector, a factor, a matrix or a data frame with one element or row
  per observation used to fit the map.

## Value

A list with one element per unit of the map, holding the subset of
`values` mapped to this unit.

## Details

The mapping relies only on the assignment of the training observations
to the units: if observation `k` was assigned to unit `l`, then
`values[k, ]` goes to the `l`-th element of the result. To assign new
observations to the units of a fitted map, use
[`predict()`](https://rdrr.io/r/stats/predict.html) (e.g.
[`predict.som_numeric()`](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md)).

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
[`tidiers`](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md),
[`variable_importance()`](https://fabrice-rossi.github.io/yasomi/reference/variable_importance.md)

## Examples

``` r
X <- scale(iris[1:4])
sg <- som_grid(xdim = 7, ydim = 7, topology = "hex")
som <- fit(som_model(sg), X)

# the species in each unit
species <- split_by_unit(som, iris$Species)
species[1:3]
#> [[1]]
#> [1] setosa setosa setosa setosa
#> Levels: setosa versicolor virginica
#> 
#> [[2]]
#> [1] setosa setosa setosa
#> Levels: setosa versicolor virginica
#> 
#> [[3]]
#> factor()
#> Levels: setosa versicolor virginica
#> 
```
