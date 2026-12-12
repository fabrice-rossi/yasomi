# som_grid() checks its arguments

    Code
      som_grid(0, 3)
    Condition
      Error in `som_grid()`:
      ! `xdim` must be a positive integer
      x `xdim` is 0.
    Code
      som_grid(2.5, 3)
    Condition
      Error in `som_grid()`:
      ! `xdim` must be a positive integer
      x `xdim` is 2.5.
    Code
      som_grid(3, 3, topology = "triangular")
    Condition
      Error in `match.arg()`:
      ! 'arg' should be one of "rectangular", "hexagonal"
    Code
      som_grid(3, 3, distance = "chebyshev")
    Condition
      Error in `match.arg()`:
      ! 'arg' should be one of "euclidean", "manhattan", "maximum", "letremy"
    Code
      som_grid(3, 3, topology = "hexagonal", distance = "maximum")
    Condition
      Error in `som_grid()`:
      ! The distance "maximum" is not available on a hexagonal grid
      i Use `distance = "euclidean"` or `distance = "manhattan"`.
    Code
      som_grid(3, 3, topology = "hexagonal", distance = "letremy")
    Condition
      Error in `som_grid()`:
      ! The distance "letremy" is not available on a hexagonal grid
      i Use `distance = "euclidean"` or `distance = "manhattan"`.

# print() and summary() describe the grid

    Code
      print(sg)
    Output
      Prior structure for a self-organising map: hexagonal grid of 5 x 4 units,
      diameter 5.196.

---

    Code
      summary(sg)
    Output
      Prior structure for a self-organising map: hexagonal grid of 5 x 4 units,
      diameter 5.196.

---

    Code
      som_grid(5, 4, distance = "manhattan")
    Output
      Prior structure for a self-organising map: rectangular grid of 5 x 4 units
      (Manhattan distance), diameter 9.
    Code
      som_grid(5, 4, distance = "maximum")
    Output
      Prior structure for a self-organising map: rectangular grid of 5 x 4 units
      (maximum distance), diameter 5.
    Code
      som_grid(5, 4, distance = "letremy")
    Output
      Prior structure for a self-organising map: rectangular grid of 5 x 4 units
      (Letrémy's distance), diameter 5.

