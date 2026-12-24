# a GTM with factors draws one plane per variable

    Code
      ggplot2::fortify(map, type = "components", variables = "colour_red")
    Condition
      Error in `ggplot2::fortify()`:
      ! `variables` must select variables of the prototypes
      x Unknown: "colour_red".
      i The variables are "x", "y", "colour", and "shape".

# som_plotly() draws the planes of a GTM with factors in cells

    Code
      som_plotly(map, type = "components", form = "smooth")
    Condition
      Error in `som_plotly()`:
      ! The smooth planes of `som_plotly()` are numerical only
      x The planes include factors.
      i Draw the planes in cells (`form = "cells"`), or the factors in a figure of their own.

