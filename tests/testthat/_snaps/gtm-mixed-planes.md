# the other displays of a generalised GTM use its geometry

    Code
      ggplot2::autoplot(map, type = "projection")
    Condition
      Error in `ggplot2::autoplot()`:
      ! The "projection" display needs distances between observations
      x The model of a GTM with multinomial factors defines no distance between two observations.
      i A GTM of coded factors compares the observations, e.g. `gtm_model(factors = "balanced")`.

