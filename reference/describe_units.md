# Describe the units or the super-clusters of a map

`describe_units()` characterises each unit of a map, or each
super-cluster of its units, by the variables whose values in its
observations differ most from those of all the observations: the
training variables of a map of vector data, or any variables given in
`data`, numerical or categorical (not used to fit the map).

## Usage

``` r
describe_units(object, data = NULL, clusters = NULL, weights = NULL)
```

## Arguments

- object:

  a fitted map, or a k-means clustering (see
  [fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md)),
  whose clusters are described as the units of a map.

- data:

  `NULL` (default) to describe the groups by the training variables of a
  map of vector data (in their original units, the scaling of the map
  being undone, its factors described by their levels), or a data frame,
  a matrix or a vector with one row (one element) per training
  observation.

- clusters:

  `NULL` (default) to describe the units, or the super-clusters to
  describe: a `"som_super_cluster"` object (see
  [`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)),
  or a vector with the cluster of each unit.

- weights:

  `NULL` (default) for the weights of the training observations, or new
  weights (see
  [`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md)).

## Value

An object of class `"som_description"`, a data frame with one row per
non-empty group (for a GTM, per group of positive probability) and per
variable (per level for categorical variables), sorted by group and by
decreasing test value, with columns `group` (the unit, the super-cluster
or the cluster of a k-means), `size` (the total weight of its
observations), `variable`, `level` (`NA` for numerical variables),
`mean` (the mean or the proportion in the group), `overall` (over all
the observations), `deviation` (their difference in overall standard
deviations), `test_value`, `p_value` and `dispersion` (`NA` for the
levels). Its
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_description.md)
method writes the characteristic variables on the map, or draws them as
bars.

## Details

Consider a numerical variable \\x\\ and a group of observations (a unit
or a super-cluster) of total weight \\n_g\\, out of \\n\\. The *test
value* of \\x\\ in the group (Lebart et al., 2006) is the standardised
difference between the mean of the group and the overall mean, \$\$t =
\frac{\bar{x}\_g - \bar{x}}{\sqrt{\frac{s^2}{n_g} \frac{n - n_g}{n -
1}}},\$\$ where \\s^2\\ is the variance of \\x\\ over all the
observations: if the observations of the group were drawn at random,
without replacement, it would be approximately standard normal. A
categorical variable is a factor, a character or a logical vector. Each
of its levels is described by the indicator of the level: the mean of
the group and the overall mean are then the proportions of the level,
and the test value measures the over- or the under-representation of the
level in the group. A test value above 2 in absolute value is usually
considered as significant; the p-values are those of the normal
approximation. Both are descriptive only: the groups are built from the
data (at least from the training variables) and the comparisons are
many.

The test value grows with the size of the group. The `deviation` is the
same difference between the mean of the group and the overall mean, in
overall standard deviations, \\(\bar{x}\_g - \bar{x}) / s\\: it compares
groups of different sizes.

For numerical variables, `dispersion` is the ratio of the standard
deviation of the variable in the group to its overall standard
deviation. The variables of small dispersion are shared by the
observations of the group, as the labels of LabelSOM (Rauber and Merkl,
1999), the variables of small quantisation error in a unit.

The weights of the observations act as replication counts. Missing
values are ignored, variable by variable.

## Generative topographic mapping

An observation of a GTM belongs to every unit, with its
[`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md),
and to a super-cluster with the sum of the responsibilities of its
units. The groups of a GTM are described with these probabilities, not
with the most probable unit of each observation: the size of a group is
the sum of the probabilities of its observations (times their weights),
and its mean and its dispersion are weighted by them. The test value
keeps its formula, with these sizes. The grid of a GTM is fine and its
units hold few observations each: describe its super-clusters rather
than its units. The training data must have been kept
(`keep_data = TRUE`, the default).

## References

Lebart, L., Piron, M. and Morineau, A. (2006) *Statistique exploratoire
multidimensionnelle*, 4th edition, Dunod.

Rauber, A. and Merkl, D. (1999) Automatic labeling of self-organizing
maps: making a treasure-map reveal its secrets, in: N. Zhong and L. Zhou
(eds.), *Methodologies for Knowledge Discovery and Data Mining (PAKDD
1999)*, vol. 1574 of Lecture Notes in Computer Science, Springer, pp.
228–237.

## See also

[`variable_importance()`](https://fabrice-rossi.github.io/yasomi/reference/variable_importance.md)
for the importance of the variables in the assignment of the
observations,
[`som_association()`](https://fabrice-rossi.github.io/yasomi/reference/som_association.md)
to test the association of external variables with the map, and the
`"selection"` display of
[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
for the test values of the observations selected in an interactive page.

Other fitted map tools:
[`format.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/format.som_fit.md),
[`level_deviations()`](https://fabrice-rossi.github.io/yasomi/reference/level_deviations.md),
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
X <- scale(iris[1:4])
map <- fit(som_model(som_grid(5, 4, topology = "hexagonal")), X)
description <- describe_units(map, clusters = super_cluster(map, k = 3))
head(description)
#>   group size     variable level       mean       overall  deviation test_value
#> 1     1   50  Sepal.Width  <NA>  0.8504137  2.035409e-16  0.8532627   7.364799
#> 2     1   50 Sepal.Length  <NA> -1.0111914 -4.480675e-16 -1.0145790  -8.757174
#> 3     1   50  Petal.Width  <NA> -1.2507035 -3.714621e-17 -1.2548935 -10.831410
#> 4     1   50 Petal.Length  <NA> -1.3006301 -2.844947e-17 -1.3049873 -11.263787
#> 5     2   63 Sepal.Length  <NA>  0.9444457 -4.480675e-16  0.9476097   9.843131
#> 6     2   63 Petal.Length  <NA>  0.8681118 -2.844947e-17  0.8710200   9.047569
#>        p_value dispersion
#> 1 1.774142e-13  0.8638239
#> 2 2.002060e-18  0.4228116
#> 3 2.443627e-27  0.1373271
#> 4 1.980605e-29  0.0977141
#> 5 7.339048e-23  0.6140418
#> 6 1.461859e-19  0.3877071
# the species of the irises
species <- describe_units(map, iris["Species"], super_cluster(map, k = 3))
species[species$test_value > 2, c("group", "level", "mean", "test_value")]
#>   group      level      mean test_value
#> 1     1     setosa 1.0000000  12.206556
#> 4     2  virginica 0.6507937   6.995190
#> 7     3 versicolor 0.7567568   6.273876
```
