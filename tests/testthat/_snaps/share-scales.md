# share_scales() leaves the bands of filled contours

    Code
      shared <- share_scales(smooth)
    Condition
      Warning in `share_scales()`:
      The fill scale of filled contours is not shared
      i Plots 1 and 2 draw bands computed from their own ranges, left as they are.

# share_scales() checks its arguments

    Code
      share_scales(hits)
    Condition
      Error in `share_scales()`:
      ! `plots` must be a list of ggplot objects
      x `plots` is a <ggplot2::ggplot> object.
      i Combine the plots with patchwork after sharing their scales.
    Code
      share_scales(list(hits, 1, "a"))
    Condition
      Error in `share_scales()`:
      ! `plots` must be a list of ggplot objects
      x Elements 2 and 3 of `plots` are not ggplot objects.
    Code
      share_scales(list(hits), aesthetics = 1)
    Condition
      Error in `share_scales()`:
      ! `aesthetics` must be a character vector
      x `aesthetics` is a number.
    Code
      share_scales(list(hits), limits = c(0, 1))
    Condition
      Error in `share_scales()`:
      ! `limits` must be a named list
      x `limits` is a double vector.
      i Name the limits by aesthetic, e.g. `list(fill = c(0, 1))`.
    Code
      share_scales(list(filled, factors))
    Condition
      Error in `share_scales()`:
      ! The fill scales of the plots cannot be shared
      x Some are discrete, others continuous.

