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
as.matrix(x, ..., path = FALSE, diagonals = FALSE)
```

## Arguments

- object:

  a fitted map, an object of class `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)), or a
  k-means clustering (see
  [fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md)),
  whose clusters are the units of a map in a row.

- ...:

  not used.

- x:

  an object of class `"som_prototype_dist"`.

- path:

  whether to give the distances along the prior structure, the lengths
  of shortest paths between the units (see Details).

- diagonals:

  with `path = TRUE`, whether the diagonal units of a rectangular grid
  are neighbours (see
  [`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md)).

## Value

`prototype_distances()` returns an object of class
`c("som_prototype_dist", "dist")`, with the prior structure of the map
in its `"grid"` attribute. The distances of a GTM have the class
`"gtm_prototype_dist"` first: a GTM has no u-matrix, and
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md),
[`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md)
and
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_dist.md)
refuse them. [`as.matrix()`](https://rdrr.io/r/base/matrix.html) returns
a square matrix.

## Details

The distances are computed in the space where the map was trained, that
of its prototypes:

- for vector data, the Euclidean distances between the prototypes, in
  the space of the data scaled by `scaling` (see
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md))
  and, for a map with adaptive weights
  ([`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md)),
  weighted by the weights of the variables, which are folded into the
  scaling. A GTM with multinomial factors has no such distances: its
  model defines none between distant prototypes (see the section
  "Multinomial factors" of
  [fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)),
  and `prototype_distances()` stops with an error of class
  `"yasomi_error_unsupported"`;

- for a relational map, the distances given by the relational formula
  (Rossi, 2014), which can give negative squared distances when the
  dissimilarities are not Euclidean. For a map of several
  dissimilarities, the dissimilarity is their combination with the
  weights of the map (`dissimilarity_weights`, all equal to 1 without
  adaptive weights); for a median map
  ([`som_median()`](https://fabrice-rossi.github.io/yasomi/reference/som_median.md)),
  whose prototypes are observations, the distances are the
  dissimilarities between these observations;

- for a kernel map, the distances in the feature space of the kernel,
  where negative squared distances can appear when the kernel is not
  positive semi-definite;

- for a map of a contingency table (KORRESP), the distances between the
  whole prototypes, on the parts of the row and of the column profiles
  together: the rows and the columns of the table are compared with the
  prototypes on their own part only, but the prototypes describe both.

Negative squared distances are replaced by zero, with a warning. The
displays and the measures built on the distances between the prototypes
share this geometry: the u-matrix, the distance surfaces, the
projections of the prototypes of
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md),
the super-clusters of
[`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)
and
[`topographic_product()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_product.md).

The result is a `"dist"` object, which also holds the prior structure of
the map. With `path = TRUE`, its
[`as.matrix()`](https://rdrr.io/r/base/matrix.html) method gives instead
the distances along the prior structure: the length of the shortest path
between two units in the graph whose nodes are the units, whose edges
link neighbouring units in the prior structure and whose edge lengths
are the distances between their prototypes (the distance used by
[`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md)).
The neighbours are those of
[`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md):
the four direct neighbours of a unit in a rectangular grid, eight with
`diagonals = TRUE`, and six in a hexagonal grid.

## References

Kaski, S. and Lagus, K. (1996) Comparing self-organizing maps, in: C.
von der Malsburg, W. von Seelen, J. Vorbrüggen and B. Sendhoff (eds.),
*Proceedings of the International Conference on Artificial Neural
Networks (ICANN'96, Bochum, Germany)*, vol. 1112 of Lecture Notes in
Computer Science, Springer, pp. 809–814.

Rossi, F. (2014) How many dissimilarity/kernel self organizing map
variants do we need?, in: T. Villmann, F.-M. Schleif, M. Kaden and M.
Lange (eds.), *Advances in Self-Organizing Maps and Learning Vector
Quantization (WSOM 2014)*, vol. 295 of Advances in Intelligent Systems
and Computing, Springer, pp. 3–23.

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
[`level_deviations()`](https://fabrice-rossi.github.io/yasomi/reference/level_deviations.md),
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
