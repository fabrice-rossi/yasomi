# Distances between the prototypes of a self-organising map

`prototype_distances()` computes the distances between all the
prototypes of a fitted self-organising map, in the data space. They are
the basis of the u-matrix (see
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)
and
[`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md))
and of Kaski and Lagus' error measure
([`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md)),
and can be used to display the prototypes with a non-linear projection
method such as Sammon's mapping
([`MASS::sammon()`](https://rdrr.io/pkg/MASS/man/sammon.html)) or to
cluster them ([`stats::hclust()`](https://rdrr.io/r/stats/hclust.html)).

## Usage

``` r
prototype_distances(object, ...)

# S3 method for class 'som_prototype_dist'
as.matrix(x, ..., path = FALSE)
```

## Arguments

- object:

  a fitted map, an object of class `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)).

- ...:

  not used.

- x:

  an object of class `"som_prototype_dist"`.

- path:

  whether to give the distances along the prior structure, the lengths
  of shortest paths between the units (see Details).

## Value

`prototype_distances()` returns an object of class
`c("som_prototype_dist", "dist")`, with the prior structure of the map
in its `"grid"` attribute.
[`as.matrix()`](https://rdrr.io/r/base/matrix.html) returns a square
matrix.

## Details

The distances are Euclidean distances for a map fitted to vector data.
For a relational map, they are given by the relational formula, which
can give negative squared distances when the dissimilarities are not
Euclidean; for a kernel map, they are computed in the feature space of
the kernel, where negative squared distances can appear when the kernel
is not positive semi-definite. Negative squared distances are replaced
by zero, with a warning.

The result is a `"dist"` object, which also holds the prior structure of
the map. With `path = TRUE`, its
[`as.matrix()`](https://rdrr.io/r/base/matrix.html) method gives instead
the distances along the prior structure: the length of the shortest path
between two units in the graph whose nodes are the units, whose edges
link direct neighbours in the prior structure and whose edge lengths are
the distances between their prototypes (the distance used by
[`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md)).

## References

Kaski, S. and Lagus, K. (1996) Comparing self-organizing maps, in: C.
von der Malsburg, W. von Seelen, J. Vorbrüggen and B. Sendhoff (eds.),
*Proceedings of the International Conference on Artificial Neural
Networks (ICANN'96, Bochum, Germany)*, vol. 1112 of Lecture Notes in
Computer Science, Springer, pp. 809–814.

## See also

[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)
and
[`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md)
for the distances between neighbouring units, and
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_dist.md)
to display them.

Other fitted map tools:
[`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md),
[`format.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/format.som_fit.md),
[`predict.som_numeric()`](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md),
[`project_graph()`](https://fabrice-rossi.github.io/yasomi/reference/project_graph.md),
[`som_association()`](https://fabrice-rossi.github.io/yasomi/reference/som_association.md),
[`som_impute()`](https://fabrice-rossi.github.io/yasomi/reference/som_impute.md),
[`split_by_unit()`](https://fabrice-rossi.github.io/yasomi/reference/split_by_unit.md),
[`tidiers`](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md),
[`variable_importance()`](https://fabrice-rossi.github.io/yasomi/reference/variable_importance.md)

## Examples

``` r
X <- scale(iris[1:4])
map <- fit(som_model(som_grid(8, 8, topology = "hexagonal")), X)
pd <- prototype_distances(map)

# a hierarchical clustering of the prototypes
plot(hclust(pd, method = "ward.D2"))


# the distances along the prior structure
image(as.matrix(pd, path = TRUE))

# display the prototypes with Sammon's mapping
proto_sam <- MASS::sammon(pd, trace = FALSE)
plot(proto_sam$points, asp = 1)

# overlay the prior structure
edges <- grid_edges(map, positions = proto_sam$points)
segments(edges$x, edges$y, edges$xend, edges$yend)
```
