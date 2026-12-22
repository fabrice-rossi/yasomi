# som_plotly() adds the editor of the groups

    Code
      figure <- som_plotly(map, type = "mds", edit_groups = TRUE)
    Condition
      Warning in `som_plotly()`:
      The argument `edit_groups` is ignored by the "mds" display.
      i The "mds" display uses `fill`, `tooltip`, `glyph`, `glyph_size`, `global_scale`, and `clock`.
    Code
      figure <- som_plotly(map, type = "surface", edit_groups = TRUE)
    Condition
      Warning in `som_plotly()`:
      The argument `edit_groups` is ignored by the "surface" display.
      i The "surface" display uses `values`, `sigma`, `tooltip`, `glyph`, `glyph_size`, `global_scale`, `clock`, and `link`.

---

    Code
      som_plotly(map, edit_groups = NA)
    Condition
      Error in `som_plotly()`:
      ! `edit_groups` must be `TRUE` or `FALSE`
      x `edit_groups` is NA.

