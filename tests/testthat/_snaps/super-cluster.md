# a constrained tree with an inversion cannot be cut at a height

    Code
      super_cluster(map, h = 5, contiguous = TRUE)
    Condition
      Error in `super_cluster()`:
      ! The tree cannot be cut at a height
      x Its heights decrease from one merge to the next.
      i Give the number of super-clusters with `k`.

# super_cluster() checks its arguments

    Code
      super_cluster(map, k = 2, h = 1)
    Condition
      Error in `super_cluster()`:
      ! Give `k` or `h`, not both.
    Code
      super_cluster(map, k = 36)
    Condition
      Error in `super_cluster()`:
      ! `k` must not exceed the number of units
      x `k` is 36, but the map has 35 units.
    Code
      super_cluster(map, k = 0)
    Condition
      Error in `super_cluster()`:
      ! `k` must be a positive integer
      x `k` is 0.
    Code
      super_cluster(map, h = "a")
    Condition
      Error in `super_cluster()`:
      ! `h` must be a non-negative number
      x `h` is "a".
    Code
      super_cluster(map, k = 2, clusters = rep(1, 35))
    Condition
      Error in `super_cluster()`:
      ! `clusters` cannot be combined with `k` or `h`.
    Code
      super_cluster(map, clusters = 1:3)
    Condition
      Error in `super_cluster()`:
      ! `clusters` must have one value per unit
      x `clusters` has length 3, expected 35.
    Code
      super_cluster(map, method = "median")
    Condition
      Error in `match.arg()`:
      ! 'arg' should be one of "ward.D2", "complete", "average", "single"
    Code
      super_cluster(map, contiguous = NA)
    Condition
      Error in `super_cluster()`:
      ! `contiguous` must be `TRUE` or `FALSE`
      x `contiguous` is NA.
    Code
      super_cluster(1:3)
    Condition
      Error in `super_cluster()`:
      ! `object` must be a fitted map
      x `object` is an integer vector.
      i Fit a map with `fit()`.

# the summary needs a cut and the training data

    Code
      summary(super_cluster(map))
    Condition
      Error in `summary()`:
      ! The tree of the super-clusters is not cut
      i Give `k` or `h` to `super_cluster()`.
    Code
      summary(super_cluster(map, k = 2), extra = 1)
    Condition
      Error in `summary()`:
      ! `...` must be empty.
      x Problematic argument:
      * extra = 1

# predict() gives the super-clusters of new observations

    Code
      predict(super_cluster(map), X)
    Condition
      Error in `predict()`:
      ! The tree of the super-clusters is not cut
      i Give `k` or `h` to `super_cluster()`.

# super-clusters are printed

    Code
      super_cluster(map, k = 3)
    Output
      
      -- Super-clusters of a self-organising map --
      
      * Hierarchical clustering of the prototypes: "ward.D2" method.
      * 3 super-clusters, with 10, 15, and 5 units.
      * Map: hexagonal grid of 6 x 5 units, diameter 6.083.
    Code
      super_cluster(map, k = 3, method = "average", contiguous = TRUE)
    Output
      
      -- Super-clusters of a self-organising map --
      
      * Hierarchical clustering of the prototypes: "average" method, contiguous.
      * 3 super-clusters, with 9, 20, and 1 units.
      * Map: hexagonal grid of 6 x 5 units, diameter 6.083.
    Code
      super_cluster(map)
    Output
      
      -- Super-clusters of a self-organising map --
      
      * Hierarchical clustering of the prototypes: "ward.D2" method.
      * Tree not cut: give `k` or `h` to `super_cluster()`.
      * Map: hexagonal grid of 6 x 5 units, diameter 6.083.
    Code
      super_cluster(map, clusters = rep(1:2, 15))
    Output
      
      -- Super-clusters of a self-organising map --
      
      * Clustering of the units given by the user.
      * 2 super-clusters, with 15 and 15 units.
      * Map: hexagonal grid of 6 x 5 units, diameter 6.083.
    Code
      summary(super_cluster(map, k = 3))
    Output
      
      -- Super-clusters of a self-organising map --
      
      * 3 super-clusters, with 50, 78, and 22 observations.
      * Explained variance: 73.7% (96.6% for the units of the map).
      * Pseudo-F: 206.2.
      
      Analysis of variance of the variables:
                        F p.value    R2
      Sepal.Length 133.00  <2e-16 0.644
      Sepal.Width   88.15  <2e-16 0.545
      Petal.Length 679.30  <2e-16 0.902
      Petal.Width  440.60  <2e-16 0.857

---

    Code
      summary(super_cluster(relational, k = 3))
    Output
      
      -- Super-clusters of a self-organising map --
      
      * 3 super-clusters, with 50, 78, and 22 observations.
      * Explained variance: 73.7% (96.6% for the units of the map).
      * Pseudo-F: 206.2.

# the displays of super-clusters check their arguments

    Code
      ggplot2::autoplot(clusters, type = "dendrogram", fill = 1)
    Condition
      Error in `ggplot2::autoplot()`:
      ! The "dendrogram" display has no option
      x Unused argument: `fill`.
    Code
      ggplot2::autoplot(given, type = "dendrogram")
    Condition
      Error in `ggplot2::autoplot()`:
      ! The "dendrogram" display needs the tree of the super-clusters
      x The super-clusters were given by the user.
    Code
      ggplot2::autoplot(super_cluster(map), type = "components")
    Condition
      Error in `ggplot2::autoplot()`:
      ! The tree of the super-clusters is not cut
      i Give `k` or `h` to `super_cluster()`.
    Code
      ggplot2::autoplot(clusters, colour = 1)
    Condition
      Error in `ggplot2::autoplot()`:
      ! The arguments of the displays of the map must be named arguments of `autoplot.som_fit()`, except `borders`
      x Unknown argument: `colour`.
    Code
      ggplot2::autoplot(clusters, borders = 1)
    Condition
      Error in `ggplot2::autoplot()`:
      ! The arguments of the displays of the map must be named arguments of `autoplot.som_fit()`, except `borders`
      x Unknown argument: `borders`.
      i The borders are those of the super-clusters.
    Code
      ggplot2::autoplot(clusters, "data", 1)
    Condition
      Error in `ggplot2::autoplot()`:
      ! The arguments of the displays of the map must be named arguments of `autoplot.som_fit()`, except `borders`
      x 1 unnamed argument.

