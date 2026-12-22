# fortify() gives the cells of a grid

    Code
      ggplot2::autoplot(grid, fill = 1:3)
    Condition
      Error in `ggplot2::autoplot()`:
      ! `fill` must have one value per unit
      x `fill` has length 3, expected 12.
    Code
      ggplot2::autoplot(grid, fill = matrix(1:12, 3))
    Condition
      Error in `ggplot2::autoplot()`:
      ! `fill` must be a vector or a factor
      x `fill` is an integer matrix.
    Code
      ggplot2::autoplot(grid, labels = NA)
    Condition
      Error in `ggplot2::autoplot()`:
      ! `labels` must be `TRUE` or `FALSE`
      x `labels` is NA.
    Code
      ggplot2::autoplot(grid, colour = "red")
    Condition
      Error in `ggplot2::autoplot()`:
      ! `...` must be empty.
      x Problematic argument:
      * colour = "red"
    Code
      ggplot2::autoplot(list())
    Condition
      Error in `ggplot2::autoplot()`:
      ! Objects of class <list> are not supported by autoplot.
      i Have you loaded the required package?

# the smooth u-matrix takes the width of its kernel (#206)

    Code
      ggplot2::fortify(pd, form = "smooth", sigma = 0)
    Condition
      Error in `ggplot2::fortify()`:
      ! `sigma` must be a positive number
      x `sigma` is 0.
    Code
      ggplot2::autoplot(map, type = "u_matrix", form = "smooth", sigma = "a")
    Condition
      Error in `ggplot2::autoplot()`:
      ! `sigma` must be a positive number
      x `sigma` is "a".

# the component planes can be ordered by their correlations

    Code
      ggplot2::autoplot(map, type = "components", order = "random")
    Condition
      Error in `ggplot2::autoplot()`:
      ! `order` must be one of "data" or "correlation", not "random".

# the component planes rescale each variable

    Code
      ggplot2::autoplot(map, type = "components", variables = "petals")
    Condition
      Error in `ggplot2::autoplot()`:
      ! `variables` must select variables of the prototypes
      x Unknown: "petals".
      i The variables are "V1", "V2", "V3", and "V4".
    Code
      ggplot2::autoplot(map, type = "components", variables = 5)
    Condition
      Error in `ggplot2::autoplot()`:
      ! `variables` must select variables of the prototypes
      x Unknown: 5.
      i The variables are "V1", "V2", "V3", and "V4".
    Code
      ggplot2::autoplot(map, type = "components", variables = list(1))
    Condition
      Error in `ggplot2::autoplot()`:
      ! `variables` must be names or indices of variables
      x `variables` is a list.
    Code
      ggplot2::autoplot(map, type = "components", common_scale = "yes")
    Condition
      Error in `ggplot2::autoplot()`:
      ! `common_scale` must be `TRUE` or `FALSE`
      x `common_scale` is "yes".
    Code
      ggplot2::autoplot(fit_reference_map("relational"), type = "components")
    Condition
      Error in `ggplot2::autoplot()`:
      ! `object` must be a map fitted to vector data
      x `object` is a map of class <som_relational>, whose prototypes are not vectors.

# the glyph displays check their data

    Code
      ggplot2::autoplot(kmap, type = "prototypes")
    Condition
      Error in `ggplot2::autoplot()`:
      ! `object` must be a map fitted to vector data
      x `object` is a map of class <som_kernel>, whose prototypes are not vectors.
    Code
      ggplot2::autoplot(kmap, type = "data")
    Condition
      Error in `ggplot2::autoplot()`:
      ! `object` must be a map fitted to vector data
      x `object` is a map of class <som_kernel>, whose prototypes are not vectors.
    Code
      ggplot2::autoplot(lean, type = "data")
    Condition
      Error in `ggplot2::autoplot()`:
      ! The "data" display without `values` needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Give the values to display in `values`, or fit the map with `keep_data = TRUE`.
    Code
      ggplot2::autoplot(map, type = "data", glyph = "bars")
    Condition
      Error in `ggplot2::autoplot()`:
      ! The "bars" glyph is not available for numerical observations
      i Use `glyph = "lines"` or `glyph = "stars"`, or give a factor in `values`.
    Code
      ggplot2::autoplot(map, type = "data", values = 1:3)
    Condition
      Error in `ggplot2::autoplot()`:
      ! `values` must have one row per training observation
      x `values` has 3 rows, expected 50.
    Code
      ggplot2::autoplot(map, type = "data", values = factor(1:3))
    Condition
      Error in `ggplot2::autoplot()`:
      ! `values` must have one value per training observation
      x `values` has length 3, expected 50.
    Code
      ggplot2::autoplot(map, type = "data", values = list(1, 2))
    Condition
      Error in `ggplot2::autoplot()`:
      ! `values` must be a numerical vector, matrix or data frame
      x `values` is a list.
    Code
      ggplot2::autoplot(map, type = "prototypes", values = matrix(1, 3, 2))
    Condition
      Error in `ggplot2::autoplot()`:
      ! `values` must have one row per unit
      x `values` has 3 rows, expected 12.
    Code
      ggplot2::autoplot(map, type = "prototypes", values = data.frame(a = letters[1:
      12]))
    Condition
      Error in `ggplot2::autoplot()`:
      ! `values` must contain numbers
      x `values` has non-numerical columns.
    Code
      ggplot2::autoplot(map, type = "prototypes", global_scale = 1)
    Condition
      Error in `ggplot2::autoplot()`:
      ! `global_scale` must be `TRUE` or `FALSE`
      x `global_scale` is 1.
    Code
      ggplot2::autoplot(map, type = "prototypes", glyph = "stars", clock = NA)
    Condition
      Error in `ggplot2::autoplot()`:
      ! `clock` must be `TRUE` or `FALSE`
      x `clock` is NA.
    Code
      ggplot2::autoplot(map, type = "prototypes", glyph = "pies")
    Condition
      Error in `match.arg()`:
      ! 'arg' should be one of "lines", "stars", "bars"

# the projection shows the map in the data space

    Code
      ggplot2::autoplot(one, type = "projection")
    Condition
      Error in `ggplot2::autoplot()`:
      ! The "projection" display needs at least two variables
      x `object` is fitted to one variable.
    Code
      ggplot2::autoplot(fit_reference_map("relational"), type = "projection")
    Condition
      Error in `ggplot2::autoplot()`:
      ! `object` must be a map fitted to vector data
      x `object` is a map of class <som_relational>, whose prototypes are not vectors.

# the prototypes are placed by multidimensional scaling (#23)

    Code
      ggplot2::autoplot(small, type = "mds")
    Condition
      Error in `ggplot2::autoplot()`:
      ! The "mds" display needs at least three units
      x `object` has 2 units.

# the arguments of other displays are ignored with a warning

    Code
      plot <- ggplot2::autoplot(map, glyph = "stars")
    Condition
      Warning in `ggplot2::autoplot()`:
      The argument `glyph` is ignored by the "hits" display.
      i The "hits" display uses `fill`, `values`, and `borders`.
    Code
      plot <- ggplot2::autoplot(map, type = "projection", form = "full", variables = 1)
    Condition
      Warning in `ggplot2::autoplot()`:
      The arguments `form` and `variables` are ignored by the "projection" display.
      i The "projection" display has no option.
    Code
      plot <- ggplot2::autoplot(map, type = "u_matrix", fill = 1:12)
    Condition
      Warning in `ggplot2::autoplot()`:
      The argument `fill` is ignored by the "u_matrix" display.
      i The "u_matrix" display uses `form`, `sigma`, `values`, and `borders`.
    Code
      plot <- ggplot2::autoplot(map, type = "prototypes", clock = TRUE)
    Condition
      Warning in `ggplot2::autoplot()`:
      The argument `clock` is ignored by the "lines" glyph.
      i `clock` applies to the "stars" glyph.

---

    Code
      ggplot2::autoplot(map, colour = "red")
    Condition
      Error in `ggplot2::autoplot()`:
      ! `...` must be empty.
      x Problematic argument:
      * colour = "red"

# the displays on the grid draw borders between groups of units

    Code
      ggplot2::autoplot(map, borders = 1:3)
    Condition
      Error in `ggplot2::autoplot()`:
      ! `borders` must have one value per unit
      x `borders` has length 3, expected 12.

# the displays on the grid draw the observations (#153)

    Code
      ggplot2::autoplot(map, type = "u_matrix", values = 1:3)
    Condition
      Error in `ggplot2::autoplot()`:
      ! `values` must have one value per observation
      x `values` has length 3, expected 50.
    Code
      ggplot2::autoplot(map, type = "u_matrix", values = cbind(1:n, 1:n))
    Condition
      Error in `ggplot2::autoplot()`:
      ! `values` must be a vector or a factor
      x `values` is an integer matrix.

# fortify() describes the Pareto front (#110)

    Code
      ggplot2::autoplot(som_tune(model, data$train), type = "pareto")
    Condition
      Error in `ggplot2::autoplot()`:
      ! The tuning has no Pareto front
      i Tune the map with `measures`, e.g. `som_tune(model, data, ..., measures = "organisation")`.
    Code
      ggplot2::autoplot(tune, type = "pareto", objectives = "spread")
    Condition
      Error in `ggplot2::autoplot()`:
      ! `objectives` must name two distinct objectives of the tuning
      i The tuning recorded "criterion", "organisation", "kaski_lagus_error", "spread", and "quantisation_error".
    Code
      ggplot2::autoplot(tune, type = "pareto", objectives = c("spread", "size"))
    Condition
      Error in `ggplot2::autoplot()`:
      ! `objectives` must name two distinct objectives of the tuning
      i The tuning recorded "criterion", "organisation", "kaski_lagus_error", "spread", and "quantisation_error".
    Code
      ggplot2::autoplot(tune, type = "pareto", objectives = c("spread", "spread"))
    Condition
      Error in `ggplot2::autoplot()`:
      ! `objectives` must name two distinct objectives of the tuning
      i The tuning recorded "criterion", "organisation", "kaski_lagus_error", "spread", and "quantisation_error".

# the labels display writes the observations in their cells

    Code
      ggplot2::autoplot(map, type = "labels", values = 1:3)
    Condition
      Error in `ggplot2::autoplot()`:
      ! `values` must give one label per training observation
      x It has length 3, expected 40.

