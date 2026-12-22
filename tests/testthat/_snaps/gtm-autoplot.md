# relational and kernel GTMs have the displays of their posterior (#157)

    Code
      ggplot2::autoplot(maps[[1]], type = "components")
    Condition
      Error in `ggplot2::autoplot()`:
      ! `object` must be a map fitted to vector data
      x `object` is a map of class <gtm_relational>, whose prototypes are not vectors.
    Code
      ggplot2::autoplot(maps[[2]], type = "prototypes")
    Condition
      Error in `ggplot2::autoplot()`:
      ! `object` must be a map fitted to vector data
      x `object` is a map of class <gtm_kernel>, whose prototypes are not vectors.
    Code
      ggplot2::autoplot(maps[[1]], type = "projection")
    Condition
      Error in `ggplot2::autoplot()`:
      ! `object` must be a map fitted to vector data
      x `object` is a map of class <gtm_relational>, whose prototypes are not vectors.

