# som_plotly() draws the displays of a GTM (#157)

    Code
      som_plotly(map, type = "hits")
    Condition
      Error in `match.arg()`:
      ! 'arg' should be one of "means", "responsibilities", "magnification", "mass", "components", "prototypes", "projection", "training", "saliency", "surface"

# the displays of plotly of a GTM link their observations (#157)

    Code
      som_plotly(map, link = shared, new_data = gtm_data()[1:5, ])
    Condition
      Error in `som_plotly()`:
      ! `link` cannot be used with `new_data`.
      i `link` links the training observations.

