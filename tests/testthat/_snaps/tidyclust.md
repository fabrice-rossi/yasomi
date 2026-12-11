# som_clust() builds a tidyclust specification

    Code
      spec
    Output
      
      -- Self-organising map cluster specification (partition) --
      
      * Main arguments: `xdim = 4`, `ydim = 3`, and `topology = "hexagonal"`.
      * Computational engine: "yasomi".
    Code
      tidyclust::set_engine(som_clust(xdim = 2, ydim = 2), "yasomi", steps = 5)
    Output
      
      -- Self-organising map cluster specification (partition) --
      
      * Main arguments: `xdim = 2` and `ydim = 2`.
      * Engine arguments: `steps = 5`.
      * Computational engine: "yasomi".
    Code
      som_clust()
    Output
      
      -- Self-organising map cluster specification (partition) --
      
      * Computational engine: "yasomi".
    Code
      update(som_clust(xdim = tune::tune(), ydim = 3), parameters = tibble::tibble(
        xdim = 6L))
    Output
      
      -- Self-organising map cluster specification (partition) --
      
      * Main arguments: `xdim = 6L` and `ydim = 3`.
      * Computational engine: "yasomi".

# the clusters are the units, in grid order

    Code
      stats::predict(fitted, data$test, prefix = 1)
    Condition
      Error in `predict()`:
      ! `prefix` must be a string
      x `prefix` is a number.

# the summary needs a numerical map with its data

    Code
      tidyclust::extract_fit_summary(lean)
    Condition
      Error in `tidyclust::extract_fit_summary()`:
      ! The summary of a map needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Fit the map with `keep_data = TRUE`.
    Code
      tidyclust::extract_fit_summary(fit_reference_map("relational"))
    Condition
      Error in `tidyclust::extract_fit_summary()`:
      ! `object` must be a map fitted to vector data
      x `object` is a map of class <som_relational>, whose prototypes are not vectors.

# fitting needs the dimensions of the grid

    Code
      generics::fit(som_clust(xdim = 3), ~., data = data$train)
    Condition
      Error in `fit()`:
      ! `som_clust()` needs the dimensions of the grid to be fitted
      x `ydim` is missing.
      i Give `xdim` and `ydim` to `som_clust()` or tune them.
    Code
      generics::fit(som_clust(), ~., data = data$train)
    Condition
      Error in `fit()`:
      ! `som_clust()` needs the dimensions of the grid to be fitted
      x `xdim` and `ydim` are missing.
      i Give `xdim` and `ydim` to `som_clust()` or tune them.

