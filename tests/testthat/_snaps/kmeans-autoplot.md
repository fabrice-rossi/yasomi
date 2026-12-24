# the profiles are the standardised observations (#224)

    Code
      ggplot2::autoplot(d$km, data = iris["Species"], type = "profiles")
    Condition
      Error in `ggplot2::autoplot()`:
      ! The "profiles" display needs numerical variables
      x `data` holds none.
      i Use the "bars" display for categorical variables.

# the sizes of the clusters are split by a factor (#224)

    Code
      ggplot2::autoplot(d$km, type = "sizes", fill = iris$Sepal.Length)
    Condition
      Error in `ggplot2::autoplot()`:
      ! `fill` must be a categorical variable with one value per training observation
      x It is a double vector.
      i Describe the clusters by a numerical variable with the "bars" display and `data`.
    Code
      ggplot2::autoplot(d$km, type = "sizes", fill = c("a", "b"))
    Condition
      Error in `ggplot2::autoplot()`:
      ! `fill` must be a categorical variable with one value per training observation
      x It has 2 values, expected 150.

# the training and the weights of a k-means are drawn (#224)

    Code
      ggplot2::autoplot(d$km, type = "weights")
    Condition
      Error in `ggplot2::autoplot()`:
      ! The map has no adaptive weights
      i Fit it with `som_batch(adaptive = TRUE)`.

# the displays of a k-means check their arguments (#224)

    Code
      ggplot2::autoplot(d$km, threshold = "a")
    Condition
      Error in `ggplot2::autoplot()`:
      ! `threshold` must be a non-negative number
      x `threshold` is "a".
    Code
      autoplot.kmeans_fit(kmeans_map(d$km))
    Condition
      Error in `autoplot.kmeans_fit()`:
      ! `object` must be a k-means clustering
      x `object` is a <som_numeric> object.

# super-clusters have the charts of a k-means (#224)

    Code
      ggplot2::autoplot(clusters, type = "bars", fill = 1)
    Condition
      Error in `ggplot2::autoplot()`:
      ! The "bars" display takes `data` and `threshold` only
      x Unused argument: `fill`.
    Code
      ggplot2::autoplot(clusters, type = "profiles", threshold = 3)
    Condition
      Error in `ggplot2::autoplot()`:
      ! The "profiles" display takes `data` only
      x Unused argument: `threshold`.
    Code
      ggplot2::autoplot(super_cluster(map), type = "bars")
    Condition
      Error in `ggplot2::autoplot()`:
      ! The tree of the super-clusters is not cut
      i Give `k` or `h` to `super_cluster()`.

