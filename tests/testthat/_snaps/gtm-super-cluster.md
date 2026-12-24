# the super-clusters of a GTM have its displays (#222)

    Code
      ggplot2::autoplot(clusters, smoothing = 2)
    Condition
      Error in `ggplot2::autoplot()`:
      ! The arguments of the displays of the map must be named arguments of `autoplot.gtm_fit()`, except `borders`
      x Unknown argument: `smoothing`.

# the interactive super-clusters of a GTM have its displays

    Code
      som_plotly(tree, k = 2:4)
    Condition
      Error in `som_plotly()`:
      ! The displays of a GTM show one number of super-clusters
      x `k` has 3 values.
      i The slider is for the super-clusters of a self-organising map.
    Code
      som_plotly(clusters, edit_groups = TRUE)
    Condition
      Error in `som_plotly()`:
      ! The arguments of the displays of the map must be named arguments of `som_plotly.gtm_fit()`, except `borders`
      x Unknown argument: `edit_groups`.

