# Project a graph onto a self-organising map

`project_graph()` projects a graph whose vertices are the training
observations of a map onto the map (Olteanu and Villa-Vialaneix, 2015):
the projected graph has one vertex per non-empty unit (or per
super-cluster), and an edge between two of them when edges of the graph
join their observations, weighted by the total weight of these edges.
The edges between observations of the same unit are counted in the
`internal` weight of its vertex. It shows how the map summarises the
graph, or how the observations of neighbouring units of a map of other
data are related in the graph. In the first case, the map is typically
fitted to a kernel or to dissimilarities computed from the graph.

## Usage

``` r
project_graph(object, graph, clusters = NULL)
```

## Arguments

- object:

  a fitted map, or a k-means clustering (see
  [fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md)),
  whose clusters are described as the units of a map.

- graph:

  the graph (see Details).

- clusters:

  `NULL` (default) to describe the units, or the super-clusters to
  describe: a `"som_super_cluster"` object (see
  [`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)),
  or a vector with the cluster of each unit.

## Value

An object of class `"som_graph"`, a list with components:

- `vertices`: a data frame with one row per non-empty group (unit or
  super-cluster) and columns `group`, `size` (its number of
  observations), `internal` (the total weight of the edges between its
  observations), `unit` (the unit where it is drawn: the unit itself, or
  the unit of a super-cluster closest to the centre of its units), `x`
  and `y` (the position of this unit);

- `edges`: a data frame with one row per pair of groups joined by edges,
  and columns `from`, `to` (the groups, `from` before `to`), `weight`
  (the total weight of the edges), `x`, `y`, `xend` and `yend` (the
  positions of the groups);

- `grid` and `unit_groups` (the group of each unit).

Its
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_graph.md)
method draws it on the map.

## Details

The graph can be given as:

- an igraph object (the igraph package must be installed), whose
  vertices are the training observations, in their order or matched by
  their names when the vertices and the observations have names;

- a square adjacency matrix, with one row and one column per training
  observation, whose entries are the weights of the edges: a symmetric
  matrix is an undirected graph, whose edges are counted once;

- an edge list, a matrix or a data frame whose first two columns give
  the ends of the edges, as indices or names of the training
  observations, and whose optional third column gives their weights (a
  square matrix with one row per training observation is an adjacency
  matrix, not an edge list).

The projected graph is undirected: an edge from an observation of unit
\\u\\ to an observation of unit \\v\\ and an edge from \\v\\ to \\u\\
add to the same edge.

## References

Olteanu, M. and Villa-Vialaneix, N. (2015) Using SOMbrero for clustering
and visualizing graphs, *Journal de la Société Française de
Statistique*, 156(3), 95–119.

## See also

Other fitted map tools:
[`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md),
[`format.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/format.som_fit.md),
[`level_deviations()`](https://fabrice-rossi.github.io/yasomi/reference/level_deviations.md),
[`predict.som_numeric()`](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md),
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
# the graph of the 3 nearest neighbours of each iris
D <- as.matrix(dist(X))
diag(D) <- Inf
neighbours <- t(apply(D, 1, order))[, 1:3]
edges <- cbind(rep(1:150, 3), c(neighbours))
projection <- project_graph(map, edges)
projection
#> 
#> ── Graph projected on a self-organising map ──
#> 
#> • 18 vertices, one per non-empty unit.
#> • 24 edges between them, of total weight 88; total weight of the edges within
#>   the units: 362.
head(projection$edges)
#>   from to weight x        y xend     yend
#> 1    2  6      9 2 3.598076  1.5 2.732051
#> 2    3  4      2 3 3.598076  4.0 3.598076
#> 3    3  8      5 3 3.598076  3.5 2.732051
#> 4    4  9      1 4 3.598076  4.5 2.732051
#> 5    4 14      4 4 3.598076  4.0 1.866025
#> 6    5  9     11 5 3.598076  4.5 2.732051
# on the super-clusters
project_graph(map, edges, clusters = super_cluster(map, k = 3))$edges
#>   from to weight   x        y xend yend
#> 1    1  3      2 1.5 2.732051  3.5    1
#> 2    2  3     11 4.5 2.732051  3.5    1
```
