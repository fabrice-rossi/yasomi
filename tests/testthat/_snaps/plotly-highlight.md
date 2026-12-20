# som_plotly() switches the glyphs of the data

    Code
      figure <- som_plotly(map, type = "data", values = iris$Species, glyph = c(
        "bars", "lines"), clock = TRUE)
    Condition
      Warning in `som_plotly()`:
      The argument `clock` is ignored by the "bars" and "lines" glyphs.
      i `clock` applies to the "stars" glyph.

