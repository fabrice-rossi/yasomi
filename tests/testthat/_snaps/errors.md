# som_model() and som_batch() check their arguments

    Code
      som_model(list(size = 12))
    Condition
      Error in `som_model()`:
      ! `grid` must be a prior structure created by `som_grid()`
      x `grid` is a list.
    Code
      som_model(grid, max_radius = 0)
    Condition
      Error in `som_model()`:
      ! `max_radius` must be a positive number
      x `max_radius` is 0.
    Code
      som_model(grid, min_radius = 3, max_radius = 2)
    Condition
      Error in `som_model()`:
      ! `max_radius` must be larger than `min_radius`
      x `max_radius` is 2 and `min_radius` is 3.
    Code
      som_model(grid, min_radius = 3, max_radius = 3.5)
    Condition
      Error in `som_model()`:
      ! With the power decrease, `min_radius` must be at most `max_radius` - 1
      x `max_radius` is 3.5 and `min_radius` is 3.
      i The radii decrease from `max_radius` - 1 to `min_radius`: increase `max_radius`, decrease `min_radius` or use `decrease = "linear"`.
    Code
      update(som_model(grid), max_radius = 3.01, min_radius = 3)
    Condition
      Error:
      ! With the power decrease, `min_radius` must be at most `max_radius` - 1
      x `max_radius` is 3.01 and `min_radius` is 3.
      i The radii decrease from `max_radius` - 1 to `min_radius`: increase `max_radius`, decrease `min_radius` or use `decrease = "linear"`.
    Code
      som_model(grid, min_radius = -1)
    Condition
      Error in `som_model()`:
      ! `min_radius` must be a non-negative number
      x `min_radius` is -1.
    Code
      som_model(grid, steps = 2.5)
    Condition
      Error in `som_model()`:
      ! `steps` must be a positive integer
      x `steps` is 2.5.
    Code
      som_model(grid, normalised = NA)
    Condition
      Error in `som_model()`:
      ! `normalised` must be `TRUE` or `FALSE`
      x `normalised` is NA.
    Code
      som_model(grid, neighbourhood = "zeroone")
    Condition
      Error in `som_model()`:
      ! `neighbourhood` must be one of "gaussian", "linear", or "zero_one", not "zeroone".
      i Did you mean "zero_one"?
    Code
      som_model(grid, algorithm = "batch")
    Condition
      Error in `som_model()`:
      ! `algorithm` must be a training algorithm, such as `som_batch()`
      x `algorithm` is a string.
    Code
      som_model(grid, init = "pca")
    Condition
      Error in `som_model()`:
      ! `init` must be an initialisation of the prototypes
      x `init` is a string.
      i Use `som_init_pca()`, `som_init_random()`, `som_init_layout()` or `som_init_given()`, or give a matrix of prototypes.
    Code
      som_model(grid, init = matrix(0, 5, 4))
    Condition
      Error in `som_model()`:
      ! `init` must have one row per unit of `grid`
      x `init` has 5 rows, expected 12.
    Code
      som_batch(max_iter = 0)
    Condition
      Error in `som_batch()`:
      ! `max_iter` must be a positive integer
      x `max_iter` is 0.
    Code
      som_batch(cut = -1)
    Condition
      Error in `som_batch()`:
      ! `cut` must be a non-negative number
      x `cut` is -1.
    Code
      som_init_random("cluster")
    Condition
      Error in `som_init_random()`:
      ! `method` must be one of "observations", "partition", "uniform", or "kmeans++", not "cluster".
    Code
      som_init_given(list())
    Condition
      Error in `som_init_given()`:
      ! `prototypes` must be a numeric matrix, a fitted map or a k-means clustering
      x `prototypes` is an empty list.
    Code
      som_init_given(matrix(NA_real_, 12, 4))
    Condition
      Error in `som_init_given()`:
      ! `prototypes` must not contain missing values
      x `prototypes` contains 48 missing values.

# Letrémy's schedule checks its radii (#76)

    Code
      som_model(grid, decrease = "letremy", min_radius = 1)
    Condition
      Error in `som_model()`:
      ! Letrémy's schedule ends at the radius 0
      x `min_radius` is 1.
      i Leave `min_radius` at 0, or use another `decrease`.
    Code
      som_model(grid, decrease = "letremy", max_radius = 0.5)
    Condition
      Error in `som_model()`:
      ! Letrémy's schedule starts at a radius of 1 or more
      x `max_radius` is 0.5.

# update() changes only arguments of som_model()

    Code
      update(model, kernel = "linear")
    Condition
      Error in `update()`:
      ! The arguments to change must be arguments of `som_model()`
      x Unknown argument: `kernel`.
    Code
      update(model, "linear")
    Condition
      Error in `update()`:
      ! The arguments to change must be named
      i For instance, `update(model, max_radius = 3)`.

# fit() checks its arguments

    Code
      fit(model, data$train, weights = 1:3)
    Condition
      Error in `fit()`:
      ! `weights` must have one value per observation of `data`
      x `weights` has length 3, but there are 50 observations.
    Code
      fit(model, data$train, weights = -data$weights)
    Condition
      Error in `fit()`:
      ! `weights` must be a vector of finite non-negative numbers
      x `weights` contains missing, infinite or negative values.
    Code
      fit(model, data$train, weights = 0 * data$weights)
    Condition
      Error in `fit()`:
      ! `weights` must have a positive sum
      x All the values of `weights` are zero.
    Code
      fit(model, data$train, weights = letters)
    Condition
      Error in `fit()`:
      ! `weights` must be a vector of finite non-negative numbers
      x `weights` is a character vector.
    Code
      fit(model, data$train, verbose = "yes")
    Condition
      Error in `fit()`:
      ! `verbose` must be `TRUE` or `FALSE`
      x `verbose` is "yes".
    Code
      fit(model, data$train, keep_data = 1)
    Condition
      Error in `fit()`:
      ! `keep_data` must be `TRUE` or `FALSE`
      x `keep_data` is 1.
    Code
      fit(model, data$train, 2)
    Condition
      Error in `fit()`:
      ! `formula` must be a formula
      x `formula` is a number.
    Code
      fit(model, data$train, NULL, 2)
    Condition
      Error in `fit()`:
      ! `...` must be empty.
      x Problematic argument:
      * ..1 = 2
      i Did you forget to name an argument?
    Code
      fit(update(model, init = data$train[1:12, 1:2]), data$train)
    Condition
      Error in `fit()`:
      ! `init` must have one column per variable of `data`
      x `init` has 2 columns, expected 4.
    Code
      fit(model, letters)
    Condition
      Error in `fit()`:
      ! `data` must be a numeric matrix or data frame, a <dist> object or a kernel matrix
      x `data` is a character vector.
    Code
      fit(model, data.frame(x = 1:3, day = as.Date("2026-12-20") + 1:3))
    Condition
      Error in `fit()`:
      ! The variables of `data` must be numeric, factors, character or logical
      x Variable day is a <Date> object.
    Code
      fit(model, rbind(data$train, NA))
    Condition
      Error in `fit()`:
      ! Each observation of `data` must have an observed value
      x Observation 51 has only missing values.

# the relational and kernel SOMs reject Heskes' rule

    Code
      fit(model, reference_typed_data("relational", data))
    Condition
      Error in `fit()`:
      ! The "heskes" assignment rule is not implemented for dissimilarity data
      i Use `assignment = "single"`.
    Code
      fit(model, reference_typed_data("kernel", data))
    Condition
      Error in `fit()`:
      ! The "heskes" assignment rule is not implemented for kernel data
      i Use `assignment = "single"`.

# fit() checks the given prototypes of relational and kernel SOMs

    Code
      fit(som_model(grid, init = selection_matrix(1:12, n - 1)), reference_typed_data(
        "relational", data))
    Condition
      Error in `fit()`:
      ! `init` must have one column per observation of `data`
      x `init` has 49 columns, expected 50.
    Code
      fit(som_model(grid, init = numeric_map), reference_typed_data("kernel", data))
    Condition
      Error in `fit()`:
      ! The initial prototypes must come from a map fitted to the same type of data
      x They come from a map fitted to vector data, but `data` holds a kernel matrix.

# kmeans_model() and its fit() check their arguments

    Code
      kmeans_model(0)
    Condition
      Error in `kmeans_model()`:
      ! `k` must be a positive integer
      x `k` is 0.
    Code
      kmeans_model(3, n_init = 0)
    Condition
      Error in `kmeans_model()`:
      ! `n_init` must be a positive integer
      x `n_init` is 0.
    Code
      kmeans_model(3, algorithm = "batch")
    Condition
      Error in `kmeans_model()`:
      ! `algorithm` must be a training algorithm, such as `som_batch()`
      x `algorithm` is a string.
    Code
      kmeans_model(3, algorithm = som_online())
    Condition
      Error in `kmeans_model()`:
      ! The online algorithm is not available for a k-means
      i Use the batch algorithm, `som_batch()`.
    Code
      kmeans_model(3, algorithm = som_median())
    Condition
      Error in `kmeans_model()`:
      ! The median algorithm is not available for a k-means
      i Use the batch algorithm, `som_batch()`.
    Code
      kmeans_model(3, algorithm = som_batch(adaptive = som_adaptive(sparse = TRUE)))
    Condition
      Error in `kmeans_model()`:
      ! The sparse adaptive weights are not available for a k-means
      x After a random start, they keep noise variables.
      i Use `som_batch(adaptive = TRUE)`, or select the variables with a map.
    Code
      kmeans_model(3, algorithm = som_batch(cut = 0.1))
    Condition
      Error in `kmeans_model()`:
      ! `cut` does not apply to a k-means
      x It is 0.1 in `algorithm`.
      i Leave it to its default in `som_batch()`: the clusters have no neighbourhood whose small influences could be ignored.
    Code
      kmeans_model(3, init = data$train[1:2, ])
    Condition
      Error in `kmeans_model()`:
      ! `init` must have one row per cluster
      x `init` has 2 rows, expected 3.
    Code
      kmeans_model(3, init = som_init_pca())
    Condition
      Error in `kmeans_model()`:
      ! The k-means cannot use the PCA initialisation
      i It needs a prior structure: use `som_init_random()` or give the initial prototypes.
    Code
      kmeans_model(3, init = "random")
    Condition
      Error in `kmeans_model()`:
      ! `init` must be an initialisation of the prototypes
      x `init` is a string.
      i Use `som_init_pca()`, `som_init_random()`, `som_init_layout()` or `som_init_given()`, or give a matrix of prototypes.
    Code
      fit(kmeans_model(3, init = data$train[1:3, 1:2]), data$train)
    Condition
      Error in `fit()`:
      ! `init` must have one column per variable of `data`
      x `init` has 2 columns, expected 4.
    Code
      fit(kmeans_model(3, init = data$train[1:3, ]), reference_typed_data("kernel",
        data))
    Condition
      Error in `fit()`:
      ! `init` must have one column per observation of `data`
      x `init` has 4 columns, expected 50.
    Code
      fit(model, data$train, weights = 1)
    Condition
      Error in `fit()`:
      ! `weights` must have one value per observation of `data`
      x `weights` has length 1, but there are 50 observations.
    Code
      fit(model, data$train, verbose = NULL)
    Condition
      Error in `fit()`:
      ! `verbose` must be `TRUE` or `FALSE`
      x `verbose` is NULL.
    Code
      fit(model, data$train, 3)
    Condition
      Error in `fit()`:
      ! `formula` must be a formula
      x `formula` is a number.
    Code
      fit(update(model, scaling = "centre"), stats::dist(data$train))
    Condition
      Error in `fit()`:
      ! Only vector data can be scaled
      x `scaling` is "centre", but the data are dissimilarities.
      i Use `scaling = "none"`.
    Code
      fit.kmeans_model(som_model(reference_grids()$hex), data$train)
    Condition
      Error in `fit.kmeans_model()`:
      ! `object` must be a k-means specification created by `kmeans_model()`
      x `object` is a <som_model> object.

# predict() and prototype_distances() check their arguments

    Code
      predict(nfit, data$test[, 1:2])
    Condition
      Error in `predict()`:
      ! `new_data` must have one column per variable of the map
      x `new_data` has 2 columns, expected 4.
    Code
      predict(nfit, stats::dist(data$test))
    Condition
      Error in `predict()`:
      ! `new_data` must be a numeric matrix or data frame
      x `new_data` is a <dist> object.
    Code
      predict(rfit, stats::dist(data$train))
    Condition
      Error in `predict()`:
      ! `new_data` must be a matrix of dissimilarities between the training and the new observations
      x `new_data` is a <dist> object.
      i Give one row per observation used to fit the map and one column per new observation.
    Code
      predict(rfit, as.matrix(stats::dist(data$test)))
    Condition
      Error in `predict()`:
      ! `new_data` must have one row per observation used to fit the map
      x `new_data` has 25 rows, expected 50.
    Code
      predict(kfit, tcrossprod(data$train, data$test))
    Condition
      Error in `predict()`:
      ! `new_data_norms` is required with `new_data`
      i Give the squared norms of the new observations in the feature space, `K(y, y)` for each new observation `y`.
    Code
      predict(kfit, tcrossprod(data$train, data$test), 1:3)
    Condition
      Error in `predict()`:
      ! `new_data_norms` must have one value per new observation (column of `new_data`)
      x `new_data_norms` has length 3, expected 25.
    Code
      prototype_distances(unclass(nfit))
    Condition
      Error in `prototype_distances()`:
      ! `object` must be a fitted map
      x `object` is a list.
      i Fit a map with `fit()`.
    Code
      u_matrix(unclass(nfit))
    Condition
      Error in `u_matrix()`:
      ! `x` must be a fitted map or the distances between its prototypes
      x `x` is a list.
      i Fit a map with `fit()`, or compute the distances with `prototype_distances()`.

# the quality measures report missing data and norms

    Code
      kaski_lagus_error(nfit)
    Condition
      Error in `kaski_lagus_error()`:
      ! Kaski and Lagus' error measure without `new_data` needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Give new data, or fit the map with `keep_data = TRUE`.
    Code
      quantisation_error(kfit, tcrossprod(data$train, data$test))
    Condition
      Error in `quantisation_error()`:
      ! `new_data_norms` is required with `new_data`
      i Give the squared norms of the new observations in the feature space, `K(y, y)` for each new observation `y`.
    Code
      quantisation_error(nfit, data$test[, 1:2])
    Condition
      Error in `quantisation_error()`:
      ! `new_data` must have one column per variable of the map
      x `new_data` has 2 columns, expected 4.
    Code
      quantisation_error(km, data$test[, 1:2])
    Condition
      Error in `quantisation_error()`:
      ! `new_data` must have one column per variable of the map
      x `new_data` has 2 columns, expected 4.

# negative squared dissimilarities give a warning

    Code
      relational_keep_positive(c(-1, 0, 2))
    Condition
      Warning:
      Negative squared dissimilarities replaced by zero
      i The smallest value is -1: the dissimilarities may not be Euclidean.
    Output
      [1] 0 0 2

---

    Code
      init <- initial_prototypes(som_init_pca(), K, som_grid(2, 2))
    Condition
      Warning in `initial_prototypes()`:
      The centred kernel matrix is not positive semi-definite
      i Its smallest eigenvalue is -1.5.

# the k-means needs prototypes fitted to the same type of data

    Code
      fit(model, data$train)
    Condition
      Error in `fit()`:
      ! The initial prototypes must come from a map fitted to the same type of data
      x They come from a map fitted to dissimilarities, but `data` holds vector data.

# kernel matrices must be numeric

    Code
      as_kernel_matrix(matrix("a", 2, 2))
    Condition
      Error in `as_kernel_matrix()`:
      ! `data` must be a numeric matrix
      x `data` is a character matrix.

