# Summarise the super-clusters of a map

[`summary()`](https://rdrr.io/r/base/summary.html) measures how well the
super-clusters of a map separate the observations used to fit it: each
observation belongs to the super-cluster of its unit.

## Usage

``` r
# S3 method for class 'som_super_cluster'
summary(object, ...)

# S3 method for class 'summary_som_super_cluster'
format(x, ...)

# S3 method for class 'summary_som_super_cluster'
print(x, ...)
```

## Arguments

- object:

  an object of class `"som_super_cluster"`, with a cut (see
  [`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)).

- ...:

  not used.

- x:

  an object of class `"summary_som_super_cluster"`.

## Value

[`summary()`](https://rdrr.io/r/base/summary.html) returns an object of
class `"summary_som_super_cluster"`, a list with components

- `clusters`: a data frame with one row per super-cluster, its number
  (`super_cluster`), its numbers of `units` and `observations` and its
  `weight` (the total weight of its observations);

- `r_squared`: the proportion of variance explained by the
  super-clusters, and `r_squared_units`, the proportion explained by the
  units of the map;

- `pseudo_f`: the pseudo-\\F\\ statistic (`NA` for a single
  super-cluster);

- `anova`: for vector data, a data frame with one row per variable, its
  `f` statistic, `p_value` and `r_squared`; `NULL` otherwise.

[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly and
[`format()`](https://rdrr.io/r/base/format.html) a character vector.

## Details

The separation is measured by the proportion of the variance (the
weighted sum of the squared distances to the mean) explained by the
super-clusters, \\R^2 = B / T\\, where \\T\\ is the total sum of squares
and \\B = T - W\\ the sum of squares between the super-clusters, \\W\\
being the sum of the sums of squares within the super-clusters. These
sums are computed from the distances between the observations, as in the
multivariate analysis of variance based on distances of Anderson (2001):
for a super-cluster \\c\\ of total weight \\w_c\\, \$\$W_c = \frac{1}{2
w_c}\sum\_{i, j \in c} w_i w_j d^2(x_i, x_j),\$\$ so that they apply to
every type of map: squared Euclidean distances for vector data, squared
dissimilarities for a relational map, squared distances in the feature
space for a kernel map. The pseudo-\\F\\ statistic compares the
separation of partitions with different numbers of super-clusters: the
larger, the better. For \\g\\ super-clusters and \\n\\ observations, it
is the index of Caliński and Harabasz (1974): \$\$F = \frac{B / (g -
1)}{W / (n - g)}.\$\$ For vector data,
[`summary()`](https://rdrr.io/r/base/summary.html) also gives the
analysis of variance of each variable, with its \\F\\ statistic and the
p-value of the Fisher test, which shows the variables that separate the
super-clusters best.

These statistics are descriptive: as the super-clusters are built from
the data, they separate them better than groups given a priori would,
and the p-values are not valid tests of the existence of the
super-clusters (nor would be the permutation test of Anderson, 2001).

The weights of the observations are those used to fit the map; the
degrees of freedom count the observations of positive weight.

## References

Anderson, M. J. (2001) A new method for non-parametric multivariate
analysis of variance, *Austral Ecology*, 26(1), 32–46.

Caliński, T. and Harabasz, J. (1974) A dendrite method for cluster
analysis, *Communications in Statistics*, 3(1), 1–27.

## See also

Other clustering:
[`autoplot.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_super_cluster.md),
[`predict.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/predict.som_super_cluster.md),
[`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)

## Examples

``` r
X <- scale(iris[1:4])
map <- fit(som_model(som_grid(8, 6, topology = "hexagonal")), X)
summary(super_cluster(map, k = 3))
#> 
#> ── Super-clusters of a self-organising map ──
#> 
#> • 3 super-clusters, with 50, 74, and 26 observations.
#> • Explained variance: 74.9% (97.7% for the units of the map).
#> • Pseudo-F: 219.
#> 
#> Analysis of variance of the variables:
#>                   F p.value    R2
#> Sepal.Length 181.60  <2e-16 0.712
#> Sepal.Width   63.97  <2e-16 0.465
#> Petal.Length 931.10  <2e-16 0.927
#> Petal.Width  599.50  <2e-16 0.891
```
