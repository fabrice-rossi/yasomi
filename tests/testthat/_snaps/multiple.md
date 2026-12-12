# groups of dissimilarities share their weights (#16)

    Code
      fit(update(model, algorithm = som_batch(adaptive = 1:2)), blocks)
    Condition
      Error in `fit()`:
      ! The adaptive weights must give the group of each of the dissimilarities
      x `adaptive` has length 2, for 3 dissimilarities.

# maps fitted to several dissimilarities predict new data (#16)

    Code
      predict(map, new_data[[1]])
    Condition
      Error in `predict()`:
      ! `new_data` must be a list of 2 matrices of dissimilarities
      x The map was fitted to 2 dissimilarities: "first" and "second".
      i Give one matrix per dissimilarity, between the training and the new observations.

---

    Code
      predict(map, new_data[1])
    Condition
      Error in `predict()`:
      ! `new_data` must be a list of 2 matrices of dissimilarities
      x The map was fitted to 2 dissimilarities: "first" and "second".
      i Give one matrix per dissimilarity, between the training and the new observations.

---

    Code
      predict(map, list(new_data[[1]], new_data[[2]][1:5, ]))
    Condition
      Error in `predict()`:
      ! `new_data` must have one row per observation used to fit the map
      x `new_data` has 5 rows, expected 60.

# several dissimilarities are checked (#16)

    Code
      fit(model, list(d$blocks$first, stats::dist(d$X[1:10, ])))
    Condition
      Error in `fit()`:
      ! The dissimilarities of `data` must describe the same observations
      x They describe 60 and 10 observations.

---

    Code
      fit(update(model, assignment = "heskes"), d$blocks)
    Condition
      Error in `fit()`:
      ! The "heskes" assignment rule is not implemented for several dissimilarities
      i Use `assignment = "single"`.

---

    Code
      fit(update(model, scaling = "centre"), d$blocks)
    Condition
      Error in `fit()`:
      ! Only vector data can be scaled
      x The specification scales the data, which are several dissimilarities.
      i Use `scaling = "none"`, or normalise a kernel with `as_kernel_matrix(cosine = TRUE)`.

---

    Code
      fit(model, d$blocks$first)
    Condition
      Error in `fit()`:
      ! The adaptive weights are not implemented for dissimilarity data
      i They weight the variables of vector data, or several dissimilarities given as a list of <dist> objects.
      i Use `som_batch(adaptive = FALSE)`.

