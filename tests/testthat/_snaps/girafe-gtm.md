# som_girafe() checks the arguments of the displays of a GTM (#157)

    Code
      som_girafe(map, tooltip = "data")
    Condition
      Error in `match.arg()`:
      ! 'arg' should be one of "observations", "group", "value", "glyph", "prototype", "responsibilities"
    Code
      som_girafe(map, glyph_size = -1)
    Condition
      Error in `som_girafe()`:
      ! `glyph_size` must be a positive number
      x `glyph_size` is -1.
    Code
      som_girafe(map, type = "components", ggplot = NA)
    Condition
      Error in `som_girafe()`:
      ! `ggplot` must be `TRUE` or `FALSE`
      x `ggplot` is NA.

