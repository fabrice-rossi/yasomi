# the number of threads is checked

    Code
      predict(map, scale(iris[1:4]))
    Condition
      Error:
      ! The option `yasomi.threads` must be a positive integer
      x It is 0.
      i Set it with `options(yasomi.threads = 2)`, for instance.

---

    Code
      fit(som_model(som_grid(3, 2)), scale(iris[1:4]))
    Condition
      Error:
      ! The option `yasomi.threads` must be a positive integer
      x It is "a".
      i Set it with `options(yasomi.threads = 2)`, for instance.

---

    Code
      fit(som_model(som_grid(3, 2)), scale(iris[1:4]))
    Condition
      Error:
      ! The option `yasomi.threads` must be a positive integer
      x It is an integer vector.
      i Set it with `options(yasomi.threads = 2)`, for instance.

