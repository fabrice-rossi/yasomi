# som_girafe() links its units with other views (#148)

    Code
      som_girafe(map, link = flowers, ggplot = TRUE)
    Condition
      Error in `som_girafe()`:
      ! `link` needs the figure of ggiraph.
      x The selection is a script of the figure, which `ggplot = TRUE` does not draw.
      i Draw the figure with `ggplot = FALSE`.
    Code
      som_girafe(map, link = iris)
    Condition
      Error in `som_girafe()`:
      ! `link` must be a <SharedData> object of crosstalk
      x `link` is a data frame.
    Code
      som_girafe(map, link = crosstalk::SharedData$new(iris[1:10, ]))
    Condition
      Error in `som_girafe()`:
      ! `link` must have one row per training observation
      x `link` has 10 rows, expected 150.

