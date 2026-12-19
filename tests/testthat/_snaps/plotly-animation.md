# the animation needs the history of the training (#92)

    Code
      som_plotly(map, type = "projection", animate = TRUE)
    Condition
      Error in `som_plotly()`:
      ! The animation of the training needs the prototypes of each assignment
      x The map was fitted with `keep_history = FALSE`.
      i Fit the map with `keep_history = TRUE`.
    Code
      som_plotly(map, type = "projection", animate = NA)
    Condition
      Error in `som_plotly()`:
      ! `animate` must be `TRUE` or `FALSE`
      x `animate` is NA.

