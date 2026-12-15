# som_plotly() checks the options of the super-clusters

    Code
      som_plotly(tree, k = 36)
    Condition
      Error in `som_plotly()`:
      ! `k` must not exceed the number of units
      x The largest is 36, but the map has 35 units.
    Code
      som_plotly(tree, k = c(2, 2.5))
    Condition
      Error in `som_plotly()`:
      ! `k` must be whole numbers of super-clusters, at least 1.
    Code
      som_plotly(tree, k = 0)
    Condition
      Error in `som_plotly()`:
      ! `k` must be whole numbers of super-clusters, at least 1.
    Code
      som_plotly(tree, k = c(2, NA))
    Condition
      Error in `som_plotly()`:
      ! `k` must be whole numbers of super-clusters, at least 1.
    Code
      som_plotly(tree, k = "2")
    Condition
      Error in `som_plotly()`:
      ! `k` must be whole numbers of super-clusters, at least 1.
    Code
      som_plotly(tree, k = integer())
    Condition
      Error in `som_plotly()`:
      ! `k` must be whole numbers of super-clusters, at least 1.
    Code
      som_plotly(given, k = 2:3)
    Condition
      Error in `som_plotly()`:
      ! Several numbers of super-clusters need the tree of the super-clusters
      x The super-clusters were given by the user.
    Code
      som_plotly(tree, borders = 1)
    Condition
      Error in `som_plotly()`:
      ! The arguments of the displays of the map must be named arguments of `som_plotly.som_fit()`, except `borders`
      x Unknown argument: `borders`.
      i The borders are those of the super-clusters.
    Code
      som_plotly(tree, "hits", 2:3, colour = 1, 4)
    Condition
      Error in `som_plotly()`:
      ! The arguments of the displays of the map must be named arguments of `som_plotly.som_fit()`, except `borders`
      x Unknown argument: `colour`.
      x 1 unnamed argument.

