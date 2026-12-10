# batchsom() checks its arguments

    Code
      batchsom(data$train, list(size = 12))
    Condition
      Error in `batchsom()`:
      ! `somgrid` must be a prior structure created by `som_grid()`
      x `somgrid` is a list.
    Code
      batchsom(data$train, grid, weights = 1:3)
    Condition
      Error in `batchsom()`:
      ! `weights` must have one value per observation of `data`
      x `weights` has length 3, but there are 50 observations.
    Code
      batchsom(data$train, grid, weights = -data$weights)
    Condition
      Error in `batchsom()`:
      ! `weights` must be a vector of finite non-negative numbers
      x `weights` contains missing, infinite or negative values.
    Code
      batchsom(data$train, grid, weights = 0 * data$weights)
    Condition
      Error in `batchsom()`:
      ! `weights` must have a positive sum
      x All the values of `weights` are zero.
    Code
      batchsom(data$train, grid, weights = letters)
    Condition
      Error in `batchsom()`:
      ! `weights` must be a vector of finite non-negative numbers
      x `weights` is a character vector.
    Code
      batchsom(data$train, grid, max.radius = 0)
    Condition
      Error in `batchsom()`:
      ! `max.radius` must be a positive number
      x `max.radius` is 0.
    Code
      batchsom(data$train, grid, prototypes = data$train[1:12, 1:2])
    Condition
      Error in `batchsom()`:
      ! `prototypes` must have one column per variable of `data`
      x `prototypes` has 2 columns, expected 4.
    Code
      batchsom(data$train, grid, prototypes = data$train[1:5, ])
    Condition
      Error in `batchsom()`:
      ! `prototypes` must have one row per unit of `somgrid`
      x `prototypes` has 5 rows, expected 12.
    Code
      batchsom(data$train, grid, min.radius = 3, max.radius = 2)
    Condition
      Error in `batchsom()`:
      ! `max.radius` must be larger than `min.radius`
      x `max.radius` is 2 and `min.radius` is 3.
    Code
      batchsom(data$train, grid, min.radius = -1)
    Condition
      Error in `batchsom()`:
      ! `min.radius` must be a non-negative number
      x `min.radius` is -1.
    Code
      batchsom(data$train, grid, steps = 2.5)
    Condition
      Error in `batchsom()`:
      ! `steps` must be a positive integer
      x `steps` is 2.5.
    Code
      batchsom(data$train, grid, max.iter = 0)
    Condition
      Error in `batchsom()`:
      ! `max.iter` must be a positive integer
      x `max.iter` is 0.
    Code
      batchsom(data$train, grid, normalised = NA)
    Condition
      Error in `batchsom()`:
      ! `normalised` must be `TRUE` or `FALSE`
      x `normalised` is NA.
    Code
      batchsom(data$train, grid, cut = -1)
    Condition
      Error in `batchsom()`:
      ! `cut` must be a non-negative number
      x `cut` is -1.
    Code
      batchsom(data$train, grid, verbose = "yes")
    Condition
      Error in `batchsom()`:
      ! `verbose` must be `TRUE` or `FALSE`
      x `verbose` is "yes".
    Code
      batchsom(data$train, grid, keepdata = 1)
    Condition
      Error in `batchsom()`:
      ! `keepdata` must be `TRUE` or `FALSE`
      x `keepdata` is 1.

# the relational and kernel SOMs reject Heskes' rule

    Code
      batchsom(reference_typed_data("relational", data), grid, assignment = "heskes")
    Condition
      Error in `batchsom()`:
      ! The "heskes" assignment rule is not implemented for dissimilarity data
      i Use `assignment = "single"`.
    Code
      batchsom(reference_typed_data("kernel", data), grid, assignment = "heskes")
    Condition
      Error in `batchsom()`:
      ! The "heskes" assignment rule is not implemented for kernel data
      i Use `assignment = "single"`.

# batchsom() checks the prototypes of relational and kernel SOMs

    Code
      batchsom(reference_typed_data("relational", data), grid, prototypes = selection_matrix(
        1:12, n - 1))
    Condition
      Error in `batchsom()`:
      ! `prototypes` must have one column per observation of `data`
      x `prototypes` has 49 columns, expected 50.
    Code
      batchsom(reference_typed_data("kernel", data), grid, prototypes = selection_matrix(
        1:11, n))
    Condition
      Error in `batchsom()`:
      ! `prototypes` must have one row per unit of `somgrid`
      x `prototypes` has 11 rows, expected 12.

# batchkmeans() checks its arguments

    Code
      batchkmeans(data$train, 0)
    Condition
      Error in `batchkmeans()`:
      ! `ncenters` must be a positive integer
      x `ncenters` is 0.
    Code
      batchkmeans(data$train, 3, max.iter = -1)
    Condition
      Error in `batchkmeans()`:
      ! `max.iter` must be a positive integer
      x `max.iter` is -1.
    Code
      batchkmeans(data$train, 3, prototypes = data$train[1:2, ])
    Condition
      Error in `batchkmeans()`:
      ! `prototypes` must have `ncenters` rows
      x `prototypes` has 2 rows, expected 3.
    Code
      batchkmeans(data$train, 3, weights = 1)
    Condition
      Error in `batchkmeans()`:
      ! `weights` must have one value per observation of `data`
      x `weights` has length 1, but there are 50 observations.
    Code
      batchkmeans(data$train, 3, verbose = NULL)
    Condition
      Error in `batchkmeans()`:
      ! `verbose` must be `TRUE` or `FALSE`
      x `verbose` is NULL.

# the quality measures report missing data and norms

    Code
      error.kaskilagus(nfit)
    Condition
      Error in `error.kaskilagus()`:
      ! Kaski and Lagus' error measure without `newdata` needs the training data
      x The map was fitted with `keepdata = FALSE`.
      i Give new data, or fit the map with `keepdata = TRUE`.
    Code
      error.quantisation(kfit, tcrossprod(data$train, data$test))
    Condition
      Error in `error.quantisation()`:
      ! `newdatanorms` is required with `newdata`
      i Give the squared norms of the new observations in the feature space, `K(y, y)` for each new observation `y`.
    Code
      error.quantisation(nfit, data$test[, 1:2])
    Condition
      Error in `error.quantisation()`:
      ! `newdata` must have one column per variable of the map
      x `newdata` has 2 columns, expected 4.
    Code
      error.quantisation(km, data$test)
    Condition
      Error in `error.quantisation()`:
      ! The quantisation error of a k-means clustering cannot be computed on new data
    Code
      plot(nfit, mode = "data")
    Condition
      Error in `plot()`:
      ! The "data" mode without `y` needs the training data
      x The map was fitted with `keepdata = FALSE`.
      i Give the data to display in `y`, or fit the map with `keepdata = TRUE`.

# negative squared dissimilarities give a warning

    Code
      relational.keeppositive(c(-1, 0, 2))
    Condition
      Warning:
      Negative squared dissimilarities replaced by zero
      i The smallest value is -1: the dissimilarities may not be Euclidean.
    Output
      [1] 0 0 2

---

    Code
      init <- sominit.pca(K, som_grid(2, 2))
    Condition
      Warning:
      The centred kernel matrix is not positive semi-definite
      i Its smallest eigenvalue is -1.5.

---

    Code
      abort_negative_distance(-0.5, 1, 2)
    Condition
      Error:
      ! Negative squared distance between the prototypes of units 1 and 2
      x The squared distance is -0.5.
      i Use `check = FALSE` to replace negative values by zero.

