# som_grid() checks the dimensions of a torus (#85)

    Code
      som_grid(2, 5, wrap = "both")
    Condition
      Error in `som_grid()`:
      ! The grid cannot wrap as asked.
      x The grid has 2 units per row and 5 rows.
      i A grid that wraps horizontally has at least three units per row.
    Code
      som_grid(5, 2, wrap = "both")
    Condition
      Error in `som_grid()`:
      ! The grid cannot wrap as asked.
      x The grid has 5 units per row and 2 rows.
      i A rectangular grid that wraps vertically has at least three rows.
    Code
      som_grid(5, 5, topology = "hexagonal", wrap = "both")
    Condition
      Error in `som_grid()`:
      ! The grid cannot wrap as asked.
      x The grid has 5 units per row and 5 rows.
      i A hexagonal grid that wraps vertically has an even number of rows, at least four.
    Code
      som_grid(5, 2, topology = "hexagonal", wrap = "both")
    Condition
      Error in `som_grid()`:
      ! The grid cannot wrap as asked.
      x The grid has 5 units per row and 2 rows.
      i A hexagonal grid that wraps vertically has an even number of rows, at least four.
    Code
      som_grid(1, 2, wrap = "both")
    Condition
      Error in `som_grid()`:
      ! The grid cannot wrap as asked.
      x The grid has 2 units per row and 1 row.
      i A single column is laid out as a single row, with its wrap.
      i A grid that wraps horizontally has at least three units per row.
    Code
      som_grid(5, 4, wrap = "round")
    Condition
      Error in `match.arg()`:
      ! 'arg' should be one of "none", "horizontal", "vertical", "both"

# the torus is described (#85)

    Code
      som_grid(5, 4, wrap = "both")
    Output
      Prior structure for a self-organising map: rectangular grid of 5 x 4 units,
      wrapped into a torus, diameter 3.202.
    Code
      som_grid(6, 4, topology = "hexagonal", distance = "manhattan", wrap = "both")
    Output
      Prior structure for a self-organising map: hexagonal grid of 6 x 4 units
      (Manhattan distance), wrapped into a torus, diameter 4.

# with_shift() checks its arguments (#162)

    Code
      with_shift(som_grid(6, 4), c(1, 0))
    Condition
      Error in `with_shift()`:
      ! Only rings, cylinders and tori can be shifted.
      x `x` is laid out on a sheet.
      i Create a grid that wraps with the argument `wrap` of `som_grid()`.
    Code
      with_shift(som_sphere(2), c(1, 0))
    Condition
      Error in `with_shift()`:
      ! Only rings, cylinders and tori can be shifted.
      x `x` is laid out on a sphere.
      i Turn a sphere with `with_projection()`.
    Code
      with_shift(torus)
    Condition
      Error in `with_shift()`:
      ! The shift of a prior structure must be given.
      i `with_shift()` chooses the shift of a fitted map from its prototypes.
    Code
      with_shift(torus, 1)
    Condition
      Error in `with_shift()`:
      ! `by` must be two whole numbers, of columns and rows.
      x `by` is a number.
    Code
      with_shift(torus, c(1.5, 0))
    Condition
      Error in `with_shift()`:
      ! `by` must be two whole numbers, of columns and rows.
      x `by` is a double vector.
    Code
      with_shift(torus, c(NA, 0))
    Condition
      Error in `with_shift()`:
      ! `by` must be two whole numbers, of columns and rows.
      x `by` is a double vector.
    Code
      with_shift(som_grid(6, 4, wrap = "horizontal"), c(1, 1))
    Condition
      Error in `with_shift()`:
      ! The units can only be shifted along the directions in which the grid wraps.
      x `by` shifts the rows, along which the grid does not wrap.
    Code
      with_shift(som_grid(6, 4, wrap = "vertical"), c(1, 0))
    Condition
      Error in `with_shift()`:
      ! The units can only be shifted along the directions in which the grid wraps.
      x `by` shifts the columns, along which the grid does not wrap.
    Code
      with_shift(som_grid(6, 4, "hexagonal", wrap = "vertical"), c(0, 3))
    Condition
      Error in `with_shift()`:
      ! A hexagonal cylinder that wraps vertically is shifted by an even number of rows.
      x `by` shifts it by 3 rows.
      i Its rows alternate: an odd number of rows would move the units by half a column, along which it does not wrap.
    Code
      with_shift(iris)
    Condition
      Error in `with_shift()`:
      ! `x` must be a prior structure or a fitted map
      x `x` is a data frame.
      i Create a prior structure with `som_grid()` or fit a map with `fit()`.

# som_grid() checks the dimensions of a cylinder

    Code
      som_grid(2, 5, wrap = "horizontal")
    Condition
      Error in `som_grid()`:
      ! The grid cannot wrap as asked.
      x The grid has 2 units per row and 5 rows.
      i A grid that wraps horizontally has at least three units per row.
    Code
      som_grid(5, 2, wrap = "vertical")
    Condition
      Error in `som_grid()`:
      ! The grid cannot wrap as asked.
      x The grid has 5 units per row and 2 rows.
      i A rectangular grid that wraps vertically has at least three rows.
    Code
      som_grid(5, 5, topology = "hexagonal", wrap = "vertical")
    Condition
      Error in `som_grid()`:
      ! The grid cannot wrap as asked.
      x The grid has 5 units per row and 5 rows.
      i A hexagonal grid that wraps vertically has an even number of rows, at least four.
    Code
      som_grid(1, 2, wrap = "vertical")
    Condition
      Error in `som_grid()`:
      ! The grid cannot wrap as asked.
      x The grid has 2 units per row and 1 row.
      i A single column is laid out as a single row, with its wrap.
      i A grid that wraps horizontally has at least three units per row.

# the cylinders and the rings are described

    Code
      som_grid(5, 4, wrap = "horizontal")
    Output
      Prior structure for a self-organising map: rectangular grid of 5 x 4 units,
      wrapped horizontally into a cylinder, diameter 4.717.
    Code
      som_grid(5, 4, topology = "hexagonal", wrap = "vertical")
    Output
      Prior structure for a self-organising map: hexagonal grid of 5 x 4 units,
      wrapped vertically into a cylinder, diameter 4.583.
    Code
      som_grid(6, 1, wrap = "both")
    Output
      Prior structure for a self-organising map: rectangular grid of 6 x 1 units,
      wrapped into a ring, diameter 3.162.

