# u_matrix() accepts fitted maps

    Code
      u_matrix(map$model$grid)
    Condition
      Error in `u_matrix()`:
      ! `x` must be a fitted map or the distances between its prototypes
      x `x` is a <som_grid> object.
      i Fit a map with `fit()`, or compute the distances with `prototype_distances()`.

# grid_edges() uses the given positions

    Code
      grid_edges(grid, positions = positions[, 1])
    Condition
      Error in `grid_edges()`:
      ! `positions` must be a numerical matrix or data frame
      x `positions` is a double vector.
    Code
      grid_edges(grid, positions = positions[-1, ])
    Condition
      Error in `grid_edges()`:
      ! `positions` must have one row per unit
      x `positions` has 5 rows, expected 6.
    Code
      grid_edges(grid, positions = cbind(positions, 1))
    Condition
      Error in `grid_edges()`:
      ! `positions` must have two columns
      x `positions` has 3 columns, expected 2.
    Code
      grid_edges(grid, positions = matrix("a", 6, 2))
    Condition
      Error in `grid_edges()`:
      ! `positions` must be a numerical matrix or data frame
      x `positions` is a character matrix.
    Code
      grid_edges(list())
    Condition
      Error in `grid_edges()`:
      ! `x` must be a prior structure or a fitted map
      x `x` is an empty list.
      i Create a prior structure with `som_grid()` or fit a map with `fit()`.

# grid_cells() scales the cells

    Code
      grid_cells(grid, scale = -1)
    Condition
      Error in `grid_cells()`:
      ! `scale` must contain non-negative numbers
      x `scale` is -1.
    Code
      grid_cells(grid, scale = c(1, 2))
    Condition
      Error in `grid_cells()`:
      ! `scale` must have one value or one value per unit
      x `scale` has length 2, expected 1 or 3.
    Code
      grid_cells(grid, scale = "a")
    Condition
      Error in `grid_cells()`:
      ! `scale` must contain non-negative numbers
      x `scale` is "a".

# u_matrix() and distance_surface() handle small grids

    Code
      distance_surface(pd, nx = 0)
    Condition
      Error in `distance_surface()`:
      ! `nx` must be a positive integer
      x `nx` is 0.
    Code
      distance_surface(pd, outer = NA)
    Condition
      Error in `distance_surface()`:
      ! `outer` must be `TRUE` or `FALSE`
      x `outer` is NA.
    Code
      distance_surface(pd, sigma = 0)
    Condition
      Error in `distance_surface()`:
      ! `sigma` must be a positive number
      x `sigma` is 0.

# the borders are the sides shared by cells of different groups

    Code
      grid_borders(map, 1:3)
    Condition
      Error in `grid_borders()`:
      ! `groups` must have one value per unit
      x `groups` has length 3, expected 6.

