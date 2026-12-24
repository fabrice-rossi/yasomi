# missing values are checked

    Code
      fit(som_model(som_grid(2, 2)), X)
    Condition
      Error in `fit()`:
      ! Each observation of `data` must have an observed value
      x Observation 2 has only missing values.

---

    Code
      fit(som_model(som_grid(2, 2)), Y)
    Condition
      Error in `fit()`:
      ! Each variable of `data` must have an observed value
      x Variable Petal.Length has only missing values.

---

    Code
      predict(map, X)
    Condition
      Error in `predict()`:
      ! Each observation of `new_data` must have an observed value
      x Observation 2 has only missing values.

---

    Code
      fit(kmeans_model(2), Y)
    Condition
      Error in `fit()`:
      ! Each variable of `data` must have an observed value
      x Variable Petal.Length has only missing values.

---

    Code
      som_impute(relational)
    Condition
      Error in `som_impute()`:
      ! `object` must be a map fitted to vector data
      x `object` is a map of class <som_relational>, whose prototypes are not vectors.

---

    Code
      fit(som_model(som_grid(2, 2)), unname(Y))
    Condition
      Error in `fit()`:
      ! Each variable of `data` must have an observed value
      x Variable 3 has only missing values.

---

    Code
      som_impute(fit(som_model(som_grid(2, 2)), Y[, -3], keep_data = FALSE))
    Condition
      Error in `som_impute()`:
      ! `som_impute()` without `new_data` needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Give new data, or fit the map with `keep_data = TRUE`.

