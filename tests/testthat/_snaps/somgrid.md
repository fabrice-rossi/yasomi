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

