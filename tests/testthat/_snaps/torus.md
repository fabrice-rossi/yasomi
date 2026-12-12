# som_grid() checks the dimensions of a torus (#85)

    Code
      som_grid(2, 5, toroidal = TRUE)
    Condition
      Error in `som_grid()`:
      ! The grid cannot be a torus.
      x The grid has 2 units per row and 5 rows.
      i Each side of a rectangular torus has one unit or at least three.
    Code
      som_grid(5, 2, toroidal = TRUE)
    Condition
      Error in `som_grid()`:
      ! The grid cannot be a torus.
      x The grid has 5 units per row and 2 rows.
      i Each side of a rectangular torus has one unit or at least three.
    Code
      som_grid(5, 5, topology = "hexagonal", toroidal = TRUE)
    Condition
      Error in `som_grid()`:
      ! The grid cannot be a torus.
      x The grid has 5 units per row and 5 rows.
      i A hexagonal torus has one unit or at least three units per row, and one row or an even number of rows, at least four.
    Code
      som_grid(5, 2, topology = "hexagonal", toroidal = TRUE)
    Condition
      Error in `som_grid()`:
      ! The grid cannot be a torus.
      x The grid has 5 units per row and 2 rows.
      i A hexagonal torus has one unit or at least three units per row, and one row or an even number of rows, at least four.
    Code
      som_grid(1, 2, toroidal = TRUE)
    Condition
      Error in `som_grid()`:
      ! The grid cannot be a torus.
      x The grid has 1 unit per row and 2 rows.
      i Each side of a rectangular torus has one unit or at least three.
    Code
      som_grid(5, 4, toroidal = NA)
    Condition
      Error in `som_grid()`:
      ! `toroidal` must be `TRUE` or `FALSE`
      x `toroidal` is NA.

# the torus is described (#85)

    Code
      som_grid(5, 4, toroidal = TRUE)
    Output
      Prior structure for a self-organising map: toroidal rectangular grid of 5 x 4
      units, diameter 3.202.
    Code
      som_grid(6, 4, topology = "hexagonal", distance = "manhattan", toroidal = TRUE)
    Output
      Prior structure for a self-organising map: toroidal hexagonal grid of 6 x 4
      units (Manhattan distance), diameter 4.

