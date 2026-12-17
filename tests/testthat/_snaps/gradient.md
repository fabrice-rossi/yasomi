# gradient_field() checks its arguments

    Code
      gradient_field(X)
    Condition
      Error in `gradient_field()`:
      ! `x` must be a fitted map
      x `x` is a double matrix.
      i Fit a map with `fit()`.
    Code
      gradient_field(map, sigma = 0)
    Condition
      Error in `gradient_field()`:
      ! `sigma` must be a positive number
      x `sigma` is 0.
    Code
      gradient_field(map, sigma = "1")
    Condition
      Error in `gradient_field()`:
      ! `sigma` must be a positive number
      x `sigma` is "1".
    Code
      gradient_field(map, neighbourhood = "bubble")
    Condition
      Error in `gradient_field()`:
      ! `neighbourhood` must be one of "gaussian", "linear", or "zero_one", not "bubble".
    Code
      gradient_field(map, variables = "Petal")
    Condition
      Error in `gradient_field()`:
      ! `variables` must select variables of the prototypes
      x Unknown: "Petal".
      i The variables are "Sepal.Length", "Sepal.Width", "Petal.Length", and "Petal.Width".
    Code
      gradient_field(map, variables = list())
    Condition
      Error in `gradient_field()`:
      ! `variables` must hold at least one group of variables
      x `variables` is an empty list.
    Code
      gradient_field(map, variables = list(1:2, 2:3))
    Condition
      Error in `gradient_field()`:
      ! The groups of `variables` must be disjoint
      x In several groups: "Sepal.Width".
    Code
      gradient_field(map, variables = list(a = 1, a = 2))
    Condition
      Error in `gradient_field()`:
      ! The groups of `variables` must have distinct names
      x Repeated: "a".
    Code
      gradient_field(relational, variables = 1:2)
    Condition
      Error in `gradient_field()`:
      ! `variables` needs a map fitted to vector data
      x `x` is a map of class <som_relational>, whose prototypes are not vectors.
    Code
      gradient_field(sphere)
    Condition
      Error in `gradient_field()`:
      ! `x` must not be a map on a sphere
      x The gradient fields are not defined on spherical prior structures.

# autoplot() displays the gradient fields

    Code
      plot <- ggplot2::autoplot(map, type = "gradient", smoothing = 2)
    Condition
      Warning in `ggplot2::autoplot()`:
      The argument `smoothing` is ignored by the "gradient" display.
      i The "gradient" display uses `form`, `variables`, `sigma`, `neighbourhood`, and `borders`.
    Code
      plot <- ggplot2::autoplot(map, type = "p_matrix", sigma = 2)
    Condition
      Warning in `ggplot2::autoplot()`:
      The argument `sigma` is ignored by the "p_matrix" display.
      i The "p_matrix" display uses `radius` and `borders`.
    Code
      ggplot2::autoplot(map, type = "gradient", form = "mean")
    Condition
      Error in `match.arg()`:
      ! 'arg' should be one of "arrows", "borderlines", "both", "difference"
    Code
      ggplot2::autoplot(map, type = "gradient", neighbourhood = "bubble")
    Condition
      Error in `ggplot2::autoplot()`:
      ! `neighbourhood` must be one of "gaussian", "linear", or "zero_one", not "bubble".
    Code
      ggplot2::autoplot(map, type = "gradient", form = "difference")
    Condition
      Error in `ggplot2::autoplot()`:
      ! The "difference" form needs two groups of variables
      x `variables` gives a single field.
      i Give `variables` as a list of two groups.
    Code
      ggplot2::autoplot(map, type = "gradient", form = "difference", variables = list(
        1, 2, 3))
    Condition
      Error in `ggplot2::autoplot()`:
      ! The "difference" form needs two groups of variables
      x `variables` gives 3 groups.
      i Give `variables` as a list of two groups.

