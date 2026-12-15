# som_rgl() checks its arguments

    Code
      som_rgl(map, relief = 0)
    Condition
      Error in `som_rgl()`:
      ! `relief` must be a positive number
      x `relief` is 0.
    Code
      som_rgl(map, base = -1)
    Condition
      Error in `som_rgl()`:
      ! `base` must be a non-negative number
      x `base` is -1.
    Code
      som_rgl(map, observations = NA)
    Condition
      Error in `som_rgl()`:
      ! `observations` must be `TRUE` or `FALSE`
      x `observations` is NA.
    Code
      som_rgl(map, values = 1:3)
    Condition
      Error in `som_rgl()`:
      ! `values` must have one value per training observation
      x `values` has length 3, expected 150.
    Code
      som_rgl(map, glyph = "stars")
    Condition
      Error in `som_rgl()`:
      ! `...` must be empty.
      x Problematic argument:
      * glyph = "stars"

