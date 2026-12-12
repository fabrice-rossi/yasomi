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

