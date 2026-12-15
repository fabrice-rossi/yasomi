# som_plotly() checks its arguments

    Code
      som_plotly(map, type = "surface", values = 1:3)
    Condition
      Error in `som_plotly()`:
      ! `values` must have one value per training observation
      x `values` has length 3, expected 150.
    Code
      som_plotly(map, type = "surface", values = matrix(1:150, 75))
    Condition
      Error in `som_plotly()`:
      ! `values` must be a vector with one value per training observation
      x `values` is an integer matrix.
    Code
      som_plotly(map, fill = 1:3)
    Condition
      Error in `som_plotly()`:
      ! `fill` must have one value per unit
      x `fill` has length 3, expected 35.
    Code
      som_plotly(map, type = "u_matrix", borders = 1:3)
    Condition
      Error in `som_plotly()`:
      ! `borders` must have one value per unit
      x `borders` has length 3, expected 35.
    Code
      som_plotly(map, type = "volume")
    Condition
      Error in `match.arg()`:
      ! 'arg' should be one of "hits", "u_matrix", "components", "prototypes", "data", "labels", "projection", "mds", "training", "surface"
    Code
      som_plotly(map, colour = "red")
    Condition
      Error in `som_plotly()`:
      ! `...` must be empty.
      x Problematic argument:
      * colour = "red"
    Code
      som_plotly(list())
    Condition
      Error in `UseMethod()`:
      ! no applicable method for 'som_plotly' applied to an object of class "list"

