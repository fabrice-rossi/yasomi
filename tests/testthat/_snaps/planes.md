# planes check their formula and their data (#153)

    Code
      components(planes = "Petal.Length")
    Condition
      Error in `ggplot2::fortify()`:
      ! `planes` must be a one-sided formula
      x `planes` is a string.
      i Give the planes as `~ gdp + mean(log(population))`.
    Code
      components(planes = y ~ Petal.Length)
    Condition
      Error in `ggplot2::fortify()`:
      ! `planes` must be a one-sided formula
      x `planes` is a <formula> object.
      i Give the planes as `~ gdp + mean(log(population))`.
    Code
      components(planes = ~ log(main(Species)))
    Condition
      Error in `ggplot2::fortify()`:
      ! `main()`, `props()`, `counts()` and `bars()` must be terms of `planes` on their own
      i Write e.g. `~ main(region) + gdp`.
    Code
      components(planes = ~ range(Sepal.Width))
    Condition
      Error in `ggplot2::fortify()`:
      ! The term `range(Sepal.Width)` of `planes` must give one value per observation or a summary
      x It gives 2 values for the 150 training observations.
    Code
      components(planes = ~ as.character(Species[1]))
    Condition
      Error in `ggplot2::fortify()`:
      ! The term `as.character(Species[1])` of `planes` must give a number in each unit
      x It gives a string.
      i Summarise a factor with `main()`, `props()`, `counts()` or `bars()`.
    Code
      components(planes = ~ Sepal.Width[1:3])
    Condition
      Error in `ggplot2::fortify()`:
      ! The term `Sepal.Width[1:3]` of `planes` must give one value per observation or a summary
      x It gives 3 values for the 150 training observations.
    Code
      components(planes = ~ props(Species[1:3]))
    Condition
      Error in `ggplot2::fortify()`:
      ! The term `props(Species[1:3])` of `planes` must give one value per training observation
      x It gives 3 values, expected 150.
    Code
      components(planes = ~ main(Species, weighted = TRUE))
    Condition
      Error in `ggplot2::fortify()`:
      ! The term `main(Species, weighted = TRUE)` of `planes` has wrong arguments
      i `main()` takes a factor and `balanced`, e.g. `main(region, balanced = TRUE)`.
    Code
      components(planes = ~ main())
    Condition
      Error in `ggplot2::fortify()`:
      ! The term `main()` of `planes` has wrong arguments
      i `main()` takes a factor and `balanced`, e.g. `main(region, balanced = TRUE)`.
    Code
      components(planes = ~ props(Species, balanced = NA))
    Condition
      Error in `ggplot2::fortify()`:
      ! `balanced` must be `TRUE` or `FALSE`
      x `balanced` is NA.
    Code
      components(planes = ~ mean(unknown))
    Condition
      Error in `ggplot2::fortify()`:
      ! The term `mean(unknown)` of `planes` cannot be evaluated
      Caused by error:
      ! object 'unknown' not found
    Code
      components(planes = ~Petal.Length, variables = "Petal.Length")
    Condition
      Error in `ggplot2::fortify()`:
      ! `variables` and `planes` cannot be given together
      i Name the variables in the formula of `planes`.
    Code
      ggplot2::fortify(map, type = "components", data = iris)
    Condition
      Error in `ggplot2::fortify()`:
      ! `data` needs `planes`
      i Choose the planes of `data` by a formula, e.g. `planes = ~ mean(gdp)`.
    Code
      ggplot2::fortify(map, type = "components", data = iris[1:10, ], planes = ~ n())
    Condition
      Error in `ggplot2::fortify()`:
      ! `data` must have one row per training observation
      x It has 10 rows, expected 150.

# maps fitted with factors have a plane per variable (#153)

    Code
      ggplot2::fortify(map, type = "components", variables = "Species_setosa")
    Condition
      Error in `ggplot2::fortify()`:
      ! `variables` must select variables of the prototypes
      x Unknown: "Species_setosa".
      i The variables are "Petal.Length", "Petal.Width", "Species", and "length".

