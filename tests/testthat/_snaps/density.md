# the densities are those of every type of map

    Code
      p_matrix(korresp)
    Condition
      Error in `p_matrix()`:
      ! `x` must not be a map of a contingency table
      x The rows and the columns of a contingency table are in two different spaces, where the density of the data is not defined.
    Code
      u_star_matrix(korresp)
    Condition
      Error in `u_star_matrix()`:
      ! `x` must not be a map of a contingency table
      x The rows and the columns of a contingency table are in two different spaces, where the density of the data is not defined.

# the densities check their arguments

    Code
      smoothed_hits(X)
    Condition
      Error in `smoothed_hits()`:
      ! `x` must be a fitted map
      x `x` is a double matrix.
      i Fit a map with `fit()`.
    Code
      smoothed_hits(map, smoothing = 0)
    Condition
      Error in `smoothed_hits()`:
      ! `smoothing` must be a positive integer
      x `smoothing` is 0.
    Code
      smoothed_hits(map, smoothing = 31)
    Condition
      Error in `smoothed_hits()`:
      ! `smoothing` must be at most the number of units
      x `smoothing` is 31, the map has 30 units.
    Code
      smoothed_hits(hidden)
    Condition
      Error in `smoothed_hits()`:
      ! `smoothed_hits()` needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Fit the map with `keep_data = TRUE`.
    Code
      p_matrix(map, radius = -1)
    Condition
      Error in `p_matrix()`:
      ! `radius` must be a non-negative number
      x `radius` is -1.
    Code
      p_matrix(map, radius = "1")
    Condition
      Error in `p_matrix()`:
      ! `radius` must be a non-negative number
      x `radius` is "1".
    Code
      p_matrix(hidden, radius = 1)
    Condition
      Error in `p_matrix()`:
      ! `p_matrix()` needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Fit the map with `keep_data = TRUE`.
    Code
      p_matrix(relational)
    Condition
      Error in `p_matrix()`:
      ! The default radius needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Give `radius`, or fit the map with `keep_data = TRUE`.
    Code
      u_star_matrix(hidden)
    Condition
      Error in `u_star_matrix()`:
      ! `u_star_matrix()` needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Fit the map with `keep_data = TRUE`.

# autoplot() displays the densities on the grid

    Code
      plot <- ggplot2::autoplot(map, type = "p_matrix", smoothing = 2)
    Condition
      Warning in `ggplot2::autoplot()`:
      The argument `smoothing` is ignored by the "p_matrix" display.
      i The "p_matrix" display uses `radius`, `values`, and `borders`.
    Code
      ggplot2::autoplot(fit(som_model(som_grid(3, 2)), margin.table(HairEyeColor, c(1,
        2))), type = "u_star_matrix")
    Condition
      Error in `ggplot2::autoplot()`:
      ! `object` must not be a map of a contingency table
      x The rows and the columns of a contingency table are in two different spaces, where the density of the data is not defined.

