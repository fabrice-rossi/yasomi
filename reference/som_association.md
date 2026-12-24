# Association of variables with the units of a map

`som_association()` measures and tests the association of variables with
the units (or the super-clusters) of a map, typically variables not used
to fit the map: is a variable organised by the map? The association of a
numerical variable is its correlation ratio \\\eta^2\\, the proportion
of its variance between the groups of observations (units or
super-clusters); that of a categorical variable is Cramér's V of its
table with the groups. Both are between 0 (no association) and 1.

## Usage

``` r
som_association(object, data, clusters = NULL, n_perm = 999, weights = NULL)
```

## Arguments

- object:

  a fitted map, or a k-means clustering (see
  [fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md)),
  whose clusters are described as the units of a map.

- data:

  a data frame, a matrix or a vector with one row (one element) per
  training observation: the variables, numerical or categorical
  (factors, character or logical vectors); `NULL` for the training
  variables of a map of vector data, as in
  [`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md).

- clusters:

  `NULL` (default) to describe the units, or the super-clusters to
  describe: a `"som_super_cluster"` object (see
  [`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)),
  or a vector with the cluster of each unit.

- n_perm:

  the number of permutations.

- weights:

  `NULL` (default) for the weights of the training observations, or new
  weights (see
  [`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md)).

## Value

A data frame with one row per variable and columns `variable`, `type`
(`"numerical"` or `"categorical"`), `association` (the correlation ratio
or Cramér's V) and `p_value`.

## Details

The p-values are those of permutation tests: the groups of the
observations are permuted at random, which breaks their association with
the variables, and the p-value is the proportion of the permutations,
the observed groups included, whose association is at least the observed
one. The permutations use the random number generator of R: set its seed
with [`set.seed()`](https://rdrr.io/r/base/Random.html) to reproduce the
results. The weights of the observations act as replication counts, and
missing values are ignored, variable by variable.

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
[`som_impute()`](https://fabrice-rossi.github.io/yasomi/reference/som_impute.md),
[`split_by_unit()`](https://fabrice-rossi.github.io/yasomi/reference/split_by_unit.md),
[`tidiers`](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md),
[`variable_importance()`](https://fabrice-rossi.github.io/yasomi/reference/variable_importance.md)

## Examples

``` r
X <- scale(iris[1:4])
map <- fit(som_model(som_grid(5, 4, topology = "hexagonal")), X)
set.seed(1)
noise <- data.frame(
  noise = rnorm(150), letter = sample(letters[1:3], 150, replace = TRUE)
)
som_association(map, cbind(iris["Species"], noise), n_perm = 199)
#>   variable        type association p_value
#> 1  Species categorical   0.9510520   0.005
#> 2    noise   numerical   0.1096551   0.525
#> 3   letter categorical   0.2944827   0.915
```
