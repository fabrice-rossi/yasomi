# the forms of the planes are checked

    Code
      ggplot2::autoplot(map, type = "components", form = c("smooth", "cells"))
    Condition
      Error in `ggplot2::autoplot()`:
      ! `form` gives a single form to each kind of plane
      x `form` is "smooth" and "cells".
      i Choose "cells" or "smooth" for the numerical planes, and "bars", "main" or "props" for the factors.

---

    Code
      ggplot2::autoplot(map, type = "components", form = c("bars", "main"))
    Condition
      Error in `ggplot2::autoplot()`:
      ! `form` gives a single form to each kind of plane
      x `form` is "bars" and "main".
      i Choose "cells" or "smooth" for the numerical planes, and "bars", "main" or "props" for the factors.

---

    Code
      ggplot2::autoplot(map, type = "components", form = "contours")
    Condition
      Error in `ggplot2::autoplot()`:
      ! `form` must be one of "cells", "smooth", "bars", "main", or "props", not "contours".

---

    Code
      ggplot2::autoplot(single, type = "components", form = "smooth")
    Condition
      Error in `ggplot2::autoplot()`:
      ! The smooth planes need a map with at least two units
      x The map has a single unit.

# the interactive smooth planes are heatmaps switched by a menu

    Code
      som_plotly(map, type = "components", planes = ~ mean(Sepal.Length) + main(
        Species), data = datasets::iris, form = "smooth")
    Condition
      Error in `som_plotly()`:
      ! The smooth planes of `som_plotly()` are numerical only
      x The planes include factors.
      i Draw the planes in cells (`form = "cells"`), or the factors in a figure of their own.

