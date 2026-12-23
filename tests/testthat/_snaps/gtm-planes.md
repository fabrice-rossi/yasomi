# the planes of a GTM describe new observations

    Code
      ggplot2::fortify(map, new_data = new_data, type = "components", planes = ~ratio)
    Condition
      Error in `ggplot2::fortify()`:
      ! `data` must describe the new observations
      i Give their variables in `data`, one row per new observation of `new_data`.
    Code
      ggplot2::fortify(map, new_data = new_data, type = "components", data = data,
        planes = ~ratio)
    Condition
      Error in `ggplot2::fortify()`:
      ! `data` must have one row per new observation
      x It has 50 rows, expected 25.

# the planes of a GTM check their arguments

    Code
      ggplot2::autoplot(map, type = "components", data = data, planes = ~ mean(ratio))
    Condition
      Error in `ggplot2::autoplot()`:
      ! The term `mean(ratio)` of `planes` must give one value per training observation
      x It gives 1 value for the 50 training observations.
      i A GTM shares each observation among its units: its planes are means weighted by the responsibilities, not summaries per unit such as `n()` or `median(x)`.
    Code
      ggplot2::autoplot(map, type = "components", data = data, planes = ~ n())
    Condition
      Error in `ggplot2::autoplot()`:
      ! The term `n()` of `planes` must give one value per training observation
      x It gives 1 value for the 50 training observations.
      i A GTM shares each observation among its units: its planes are means weighted by the responsibilities, not summaries per unit such as `n()` or `median(x)`.
    Code
      ggplot2::autoplot(map, type = "components", data = data, planes = ~ log(main(
        species)))
    Condition
      Error in `ggplot2::autoplot()`:
      ! `main()`, `props()`, `counts()` and `bars()` must be terms of `planes` on their own
      i Write e.g. `~ main(region) + gdp`.
    Code
      ggplot2::autoplot(map, type = "components", data = data, planes = ~ratio,
        variables = "Sepal.Length")
    Condition
      Error in `ggplot2::autoplot()`:
      ! `variables` and `planes` cannot be given together
      i Name the variables in the formula of `planes`.
    Code
      ggplot2::autoplot(map, type = "components", data = data)
    Condition
      Error in `ggplot2::autoplot()`:
      ! `data` needs `planes`
      i Choose the planes of `data` by a formula, e.g. `planes = ~ mean(gdp)`.
    Code
      ggplot2::autoplot(map, type = "components", data = data[1:10, ], planes = ~
      ratio)
    Condition
      Error in `ggplot2::autoplot()`:
      ! `data` must have one row per training observation
      x It has 10 rows, expected 50.
    Code
      ggplot2::autoplot(bare, type = "components", data = data, planes = ~ratio)
    Condition
      Error in `ggplot2::autoplot()`:
      ! A plane evaluated on the observations needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Fit the map with `keep_data = TRUE`.
    Code
      ggplot2::autoplot(map, type = "components", data = data, planes = ~ratio, form = c(
        "cells", "smooth"))
    Condition
      Error in `ggplot2::autoplot()`:
      ! `form` gives a single form to each kind of plane
      x `form` is "cells" and "smooth".
      i Choose "cells" or "smooth" for the numerical planes, and "bars", "main" or "props" for the factors.

# som_plotly() draws the numerical planes of a GTM

    Code
      som_plotly(map, type = "components", data = data, planes = ~ ratio + species)
    Condition
      Error in `som_plotly()`:
      ! The smooth planes of `som_plotly()` are numerical only
      x The planes include factors.
      i Draw the planes in cells (`form = "cells"`), or the factors in a figure of their own.

