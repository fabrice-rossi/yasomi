# Super-clusters of the prototypes of a map

`super_cluster()` groups the units of a fitted self-organising map into
super-clusters, with a hierarchical clustering of their prototypes: a
map with many units is easier to interpret through a few groups of
similar units, which are often contiguous on the grid.

## Usage

``` r
super_cluster(
  object,
  k = NULL,
  h = NULL,
  method = c("ward.D2", "complete", "average", "single"),
  contiguous = FALSE,
  clusters = NULL
)

# S3 method for class 'som_super_cluster'
format(x, ...)

# S3 method for class 'som_super_cluster'
print(x, ...)
```

## Arguments

- object:

  a fitted self-organising map, or a k-means clustering (see
  [fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md)),
  whose clusters are then grouped as the units of a map.

- k:

  the number of super-clusters.

- h:

  the height at which the tree is cut (with `contiguous = TRUE`, only
  for a tree without inversion).

- method:

  the agglomeration method of the hierarchical clustering: `"ward.D2"`
  (default, Ward's criterion), `"complete"`, `"average"` or `"single"`
  linkage (see
  [`stats::hclust()`](https://rdrr.io/r/stats/hclust.html)).

- contiguous:

  whether only super-clusters of neighbouring units can be merged.

- clusters:

  `NULL` (default) or a given clustering of the units: a vector with one
  value per unit (numbers, strings or a factor).

- x:

  an object of class `"som_super_cluster"`.

- ...:

  not used.

## Value

`super_cluster()` returns an object of class `"som_super_cluster"`, a
list with components

- `map`: the fitted map;

- `tree`: the hierarchical clustering of the prototypes, an object of
  class `"hclust"` (`NULL` when `clusters` is given);

- `cluster`: the super-cluster of each unit, an integer vector (`NULL`
  without a cut), numbered by the first unit of each super-cluster;

- `k`: the number of super-clusters (`NA` without a cut);

- `method` and `contiguous`: the arguments.

[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly and
[`format()`](https://rdrr.io/r/base/format.html) a character vector.

## Details

The prototypes are clustered with
[`stats::hclust()`](https://rdrr.io/r/stats/hclust.html), from the
distances between them in the data space
([`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md)),
so that the super-clusters are available for every type of map (vector
data, dissimilarities, kernels). The tree is cut into `k`
super-clusters, or at height `h`. Without `k` and `h`, the tree is kept
without a cut: its displays (`type = "dendrogram"` and
`type = "variance"` of
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_super_cluster.md))
help to choose the number of super-clusters.

With `contiguous = TRUE`, the clustering is constrained by the grid, to
segment the map into regions (Murtagh, 1995): at every merge, only
super-clusters that contain neighbouring units can be merged (Murtagh,
1985), so that every cut of the tree gives connected regions of the map.
The merges use the Lance and Williams update of the chosen method; the
heights of a constrained tree may then decrease from one merge to the
next (an inversion), which prevents a cut at a given height. The
constrained tree is a different hierarchy, not a correction of the
unconstrained one: its super-clusters can differ even when those of the
unconstrained tree are connected, as soon as one of the merges that led
to them joined super-clusters that were not neighbours.

A clustering of the units computed otherwise is given by `clusters`.

The super-clusters partition the observations through their units:
[summary()](https://fabrice-rossi.github.io/yasomi/reference/summary.som_super_cluster.md)
measures how well they separate the observations.

## References

Murtagh, F. (1985) A survey of algorithms for contiguity-constrained
clustering and related problems, *The Computer Journal*, 28(1), 82–88.

Murtagh, F. (1995) Interpreting the Kohonen self-organizing feature map
using contiguity-constrained clustering, *Pattern Recognition Letters*,
16(4), 399–408.

## See also

[summary()](https://fabrice-rossi.github.io/yasomi/reference/summary.som_super_cluster.md)
and
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_super_cluster.md).

Other clustering:
[`autoplot.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_super_cluster.md),
[`predict.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/predict.som_super_cluster.md),
[`summary.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/summary.som_super_cluster.md)

## Examples

``` r
X <- scale(iris[1:4])
map <- fit(som_model(som_grid(8, 6, topology = "hexagonal")), X)
clusters <- super_cluster(map, k = 3)
clusters
#> 
#> ── Super-clusters of a self-organising map ──
#> 
#> • Hierarchical clustering of the prototypes: "ward.D2" method.
#> • 3 super-clusters, with 15, 27, and 6 units.
#> • Map: hexagonal grid of 8 x 6 units, diameter 8.66.
table(clusters$cluster[map$unit], iris$Species)
#>    
#>     setosa versicolor virginica
#>   1     50          0         0
#>   2      0         50        24
#>   3      0          0        26

# super-clusters made of neighbouring units
super_cluster(map, k = 3, contiguous = TRUE)
#> 
#> ── Super-clusters of a self-organising map ──
#> 
#> • Hierarchical clustering of the prototypes: "ward.D2" method, contiguous.
#> • 3 super-clusters, with 15, 13, and 20 units.
#> • Map: hexagonal grid of 8 x 6 units, diameter 8.66.
```
