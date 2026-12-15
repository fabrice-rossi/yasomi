# som_plotly() checks the arguments of the displays of a description

    Code
      som_plotly(description, tooltip = "prototype")
    Condition
      Error in `match.arg()`:
      ! 'arg' should be one of "glyph", "values"
    Code
      som_plotly(description, tooltip = 1)
    Condition
      Error in `som_plotly()`:
      ! `tooltip` must be a character vector.
      x `tooltip` is a number.
    Code
      som_plotly(description, glyph_size = -1)
    Condition
      Error in `som_plotly()`:
      ! `glyph_size` must be a positive number
      x `glyph_size` is -1.
    Code
      som_plotly(description, n = -1)
    Condition
      Error in `som_plotly()`:
      ! `n` must be a positive integer
      x `n` is -1.
    Code
      som_plotly(description, other = 1)
    Condition
      Error in `som_plotly()`:
      ! `...` must be empty.
      x Problematic argument:
      * other = 1

# som_plotly() draws the importance of the variables

    Code
      som_plotly(importance, other = 1)
    Condition
      Error in `som_plotly()`:
      ! `...` must be empty.
      x Problematic argument:
      * other = 1

