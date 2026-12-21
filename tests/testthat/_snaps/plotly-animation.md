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
    Code
      som_plotly(map, type = "projection", frame_duration = 0)
    Condition
      Error in `som_plotly()`:
      ! `frame_duration` must be a positive number
      x `frame_duration` is 0.

