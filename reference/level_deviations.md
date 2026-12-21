# Deviations of the levels of a survey on its map

`level_deviations()` checks the positions of the levels of a map of a
disjunctive table (KDISJ, see the section "Disjunctive tables" of
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md)):
it compares the number of individuals of the unit (or the super-cluster)
of each level that have this level with the number expected if the level
were distributed among the units as among all the individuals (Cottrell,
Ibbou and Letrémy, 2004). A positive deviation shows an attraction
between the level and the individuals of its unit: the deviations of a
well organised map are all positive.

## Usage

``` r
level_deviations(object, clusters = NULL)
```

## Arguments

- object:

  a map fitted to a disjunctive table (see
  [`disjunctive_table()`](https://fabrice-rossi.github.io/yasomi/reference/disjunctive_table.md)).

- clusters:

  `NULL` (default) to compare the levels with the individuals of their
  units, or the super-clusters: a `"som_super_cluster"` object (see
  [`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)),
  or a vector with the cluster of each unit.

## Value

A data frame with one row per level and columns `variable`, `level`,
`group` (the unit or the super-cluster of the level), `size` (its number
of individuals), `observed` (the number of these individuals that have
the level), `expected` (the number expected, the size of the group times
the proportion of the level among all the individuals) and `deviation`
(`observed - expected`).

## References

Cottrell, M., Ibbou, S. and Letrémy, P. (2004) SOM-based algorithms for
qualitative variables, *Neural Networks*, 17(8–9), 1149–1167.

## See also

Other fitted map tools:
[`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md),
[`format.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/format.som_fit.md),
[`predict.som_numeric()`](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md),
[`project_graph()`](https://fabrice-rossi.github.io/yasomi/reference/project_graph.md),
[`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md),
[`som_association()`](https://fabrice-rossi.github.io/yasomi/reference/som_association.md),
[`som_impute()`](https://fabrice-rossi.github.io/yasomi/reference/som_impute.md),
[`split_by_unit()`](https://fabrice-rossi.github.io/yasomi/reference/split_by_unit.md),
[`tidiers`](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md),
[`variable_importance()`](https://fabrice-rossi.github.io/yasomi/reference/variable_importance.md)

## Examples

``` r
cars <- data.frame(
  cylinders = factor(mtcars$cyl),
  gears = factor(mtcars$gear),
  transmission = factor(mtcars$am, labels = c("automatic", "manual")),
  engine = factor(mtcars$vs, labels = c("V-shaped", "straight")),
  row.names = rownames(mtcars)
)
map <- fit(som_model(som_grid(4, 3)), disjunctive_table(cars))
level_deviations(map)
#>        variable     level group size observed expected deviation
#> 1     cylinders         4     9    8        8   2.7500    5.2500
#> 2     cylinders         6     1    4        4   0.8750    3.1250
#> 3     cylinders         8     4   12       12   5.2500    6.7500
#> 4         gears         3     3    0        0   0.0000    0.0000
#> 5         gears         4     5    0        0   0.0000    0.0000
#> 6         gears         5    11    2        2   0.3125    1.6875
#> 7  transmission automatic     3    0        0   0.0000    0.0000
#> 8  transmission    manual    10    0        0   0.0000    0.0000
#> 9        engine  V-shaped     8    0        0   0.0000    0.0000
#> 10       engine  straight     5    0        0   0.0000    0.0000
level_deviations(map, super_cluster(map, k = 3))
#>        variable     level group size observed expected deviation
#> 1     cylinders         4     3    9        9  3.09375   5.90625
#> 2     cylinders         6     1    6        6  1.31250   4.68750
#> 3     cylinders         8     2   17       14  7.43750   6.56250
#> 4         gears         3     2   17       12  7.96875   4.03125
#> 5         gears         4     3    9        8  3.37500   4.62500
#> 6         gears         5     2   17        5  2.65625   2.34375
#> 7  transmission automatic     2   17       12 10.09375   1.90625
#> 8  transmission    manual     3    9        6  3.65625   2.34375
#> 9        engine  V-shaped     2   17       16  9.56250   6.43750
#> 10       engine  straight     3    9        9  3.93750   5.06250
```
