# the glyphs of the tooltips draw the observations of the units

    Code
      som_plotly(map, tooltip = parts)
    Condition
      Error in `som_plotly()`:
      ! The "data" part of `tooltip` needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Fit the map with `keep_data = TRUE`, or leave "data" out of `tooltip`.

# the glyphs of the tooltips of wide maps draw the variables shown

    Code
      figure <- som_plotly(map, tooltip = c("glyph", "prototype"))
    Condition
      Warning in `som_plotly()`:
      The tooltips leave the glyphs of the prototypes out.
      x The prototypes have 120 variables, more than 100.
      i The component planes of at most 100 `variables` draw the glyphs of these variables.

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
    Code
      som_plotly(map, tooltip = 1)
    Condition
      Error in `som_plotly()`:
      ! `tooltip` must be a character vector.
      x `tooltip` is a number.
    Code
      som_plotly(map, clock = NA)
    Condition
      Error in `som_plotly()`:
      ! `clock` must be `TRUE` or `FALSE`
      x `clock` is NA.
    Code
      som_plotly(map, glyph_size = 0)
    Condition
      Error in `som_plotly()`:
      ! `glyph_size` must be a positive number
      x `glyph_size` is 0.

---

    Code
      figure <- som_plotly(map, glyph = "lines", clock = TRUE)
    Condition
      Warning in `som_plotly()`:
      The argument `clock` is ignored by the "lines" glyph.
      i `clock` applies to the "stars" glyph.

---

    Code
      figure <- som_plotly(map, type = "training", tooltip = "glyph", glyph_size = 100)
    Condition
      Warning in `som_plotly()`:
      The arguments `tooltip` and `glyph_size` are ignored by the "training" display.
      i The "training" display has no option.

# som_plotly() checks the link

    Code
      som_plotly(map, link = iris)
    Condition
      Error in `som_plotly()`:
      ! `link` must be a <SharedData> object of crosstalk
      x `link` is a data frame.
    Code
      som_plotly(map, link = crosstalk::SharedData$new(iris[1:10, ]))
    Condition
      Error in `som_plotly()`:
      ! `link` must have one row per training observation
      x `link` has 10 rows, expected 150.

