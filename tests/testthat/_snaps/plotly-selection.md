# the selection display checks its arguments

    Code
      som_plotly(map, type = "selection")
    Condition
      Error in `som_plotly()`:
      ! The "selection" display needs `link`
      i Give the training observations as a <SharedData> object of crosstalk, shared with the views where they are selected.
    Code
      som_plotly(map, type = "selection", link = flowers, values = 1:3)
    Condition
      Error in `som_plotly()`:
      ! `values` must have one row per training observation
      x It has 3 rows, expected 150.
    Code
      som_plotly(without, type = "selection", link = flowers)
    Condition
      Error in `som_plotly()`:
      ! The description of the training variables needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Give the variables in `values`, or fit the map with `keep_data = TRUE`.

---

    Code
      figure <- som_plotly(map, type = "selection", link = flowers, borders = rep(1,
        35))
    Condition
      Warning in `som_plotly()`:
      The argument `borders` is ignored by the "selection" display.
      i The "selection" display uses `values` and `link`.

