# The relational SOM on Euclidean distances and the kernel SOM on the linear
# kernel must give the same maps as the numerical SOM fitted from the same
# initial prototypes. The numerical SOM is fitted with cut = 0, as the other
# variants do not implement the cutting of small updates.

for (mode in c("continuous", "stepwise")) {
  for (weighted in c(FALSE, TRUE)) {
    test_that(paste(
      "relational and kernel SOMs match the numerical SOM:", mode,
      ifelse(weighted, "weighted", "unweighted")
    ), {
      withr::local_seed(if (weighted) 2 else 1)
      d <- equivalence_data()
      rows <- sample(nrow(d$X), d$grid$size)
      weights <- if (weighted) d$weights
      ref <- fit(equivalence_model(d, mode, d$X[rows, ], cut = 0), d$X,
        weights = weights
      )
      coefs <- selection_matrix(rows, nrow(d$X))
      model <- equivalence_model(d, mode, coefs)
      rsom <- fit(model, d$D, weights = weights)
      expect_s3_class(rsom, "som_relational")
      expect_equivalent_maps(rsom, ref, d$X)
      ksom <- fit(model, d$K, weights = weights)
      expect_s3_class(ksom, "som_kernel")
      expect_equivalent_maps(ksom, ref, d$X)
    })
  }
}

# Short annealings: the last radius ends with an unstable partition, the
# radii may have a single epoch, and the schedule a single radius (#53).
short_annealings <- list(
  "stepwise, one epoch per radius" = list(annealing = "stepwise", max_iter = 1),
  "stepwise, two epochs per radius" = list(annealing = "stepwise", max_iter = 2),
  "stepwise, one radius, one epoch" = list(
    annealing = "stepwise", max_iter = 1, steps = 1
  ),
  "continuous, one radius" = list(annealing = "continuous", steps = 1)
)

for (case in names(short_annealings)) {
  for (weighted in c(FALSE, TRUE)) {
    test_that(paste(
      "relational and kernel SOMs match the numerical SOM:", case,
      ifelse(weighted, "weighted", "unweighted"), "(#53)"
    ), {
      short <- short_annealings[[case]]
      withr::local_seed(if (weighted) 2 else 1)
      d <- equivalence_data()
      if (!is.null(short$steps)) {
        d$steps <- short$steps
      }
      rows <- sample(nrow(d$X), d$grid$size)
      weights <- if (weighted) d$weights
      ref <- fit(
        equivalence_model(d, short$annealing, d$X[rows, ],
          cut = 0, max_iter = short$max_iter
        ),
        d$X,
        weights = weights
      )
      model <- equivalence_model(d, short$annealing,
        selection_matrix(rows, nrow(d$X)),
        max_iter = short$max_iter
      )
      expect_equivalent_maps(fit(model, d$D, weights = weights), ref, d$X)
      expect_equivalent_maps(fit(model, d$K, weights = weights), ref, d$X)
    })
  }
}

test_that("a single epoch keeps the initial prototypes (#53)", {
  data <- reference_data()
  grid <- reference_grids()$hex
  # a single epoch: no update
  model <- som_model(grid,
    steps = 1, algorithm = som_batch("stepwise", max_iter = 1)
  )
  # the PCA initialisation of dissimilarities gives coefficients that sum to
  # one, as the relational formula needs: they are kept, as in the numerical
  # SOM, and the observations are assigned to them
  D <- stats::dist(data$train)
  for (weights in list(NULL, data$weights)) {
    rsom <- fit(model, D, weights = weights)
    expect_equal(
      rsom$prototypes, initial_prototypes(som_init_pca(), D, grid, weights)
    )
    expect_equal(rowSums(rsom$prototypes), rep(1, grid$size))
    expect_equal(predict(rsom, as.matrix(D))$.unit, rsom$unit)
    # the epoch, then the stable final assignment of the compiled loop
    expect_identical(nrow(rsom$trace), 2L)
    expect_identical(rsom$trace$stable, c(FALSE, TRUE))
    expect_equal(rsom$trace$error[2], quantisation_error(rsom))
  }
  # the kernel ones too
  K <- reference_typed_data("kernel", data)
  ksom <- fit(model, K)
  expect_equal(ksom$prototypes, initial_prototypes(som_init_pca(), K, grid))
  expect_equal(
    predict(ksom, unclass(K), new_data_norms = diag(K))$.unit,
    ksom$unit
  )
})

test_that("som_init_random() picks the same points for all data types", {
  withr::local_seed(3)
  d <- equivalence_data()
  init <- som_init_random("observations")
  withr::local_seed(4)
  kinit <- initial_prototypes(init, d$K, d$grid)
  withr::local_seed(4)
  rinit <- initial_prototypes(init, d$D, d$grid)
  withr::local_seed(4)
  ninit <- initial_prototypes(init, d$X, d$grid)
  expect_equal(kinit, rinit)
  expect_equal(kinit %*% d$X, ninit)
})

for (weighted in c(FALSE, TRUE)) {
  test_that(paste(
    "the kernel k-means matches the numerical k-means:",
    ifelse(weighted, "weighted", "unweighted")
  ), {
    withr::local_seed(if (weighted) 6 else 5)
    d <- equivalence_data()
    ncenters <- 4
    rows <- sample(nrow(d$X), ncenters)
    weights <- if (weighted) d$weights
    km <- fit(kmeans_model(ncenters, init = d$X[rows, ]), d$X,
      weights = weights
    )
    kkm <- fit(
      kmeans_model(ncenters, init = selection_matrix(rows, nrow(d$X))), d$K,
      weights = weights
    )
    expect_equal(quantisation_error(kkm), quantisation_error(km))
    expect_equal(kkm$trace$error, km$trace$error)
    expect_identical(kkm$cluster, km$cluster)
    expect_equal(kkm$prototypes %*% d$X, km$prototypes, ignore_attr = TRUE)
  })
}

# Empty and singleton units and clusters (#26, #27).

test_that("relational and kernel SOMs keep the prototypes of empty units (#26)", {
  # the zero-one neighbourhood empties units of these maps during the
  # training (see also reference_empty_units(), which compares such maps
  # with the numerical SOM)
  for (type in c("relational", "kernel")) {
    for (weighted in c(FALSE, TRUE)) {
      fit <- fit_reference_map(type, kernel = "zeroone", weighted = weighted)
      expect_false(anyNA(fit$prototypes))
      expect_equal(rowSums(fit$prototypes), rep(1, nrow(fit$prototypes)),
        ignore_attr = TRUE
      )
      expect_false(anyNA(as.matrix(prototype_distances(fit))))
    }
  }
})

test_that("the k-means accepts clusters with a single point (#27)", {
  X <- rbind(matrix(0, nrow = 5, ncol = 2), c(10, 10))
  km <- fit(kmeans_model(2, init = X[c(1, 6), ]), X)
  expect_equal(km$prototypes, rbind(c(0, 0), c(10, 10)))
})

test_that("the k-means keep the prototypes of empty clusters (#27)", {
  X <- rbind(matrix(0, nrow = 5, ncol = 2), c(10, 10), c(10, 12))
  far <- c(100, -100)
  for (weights in list(NULL, seq_len(nrow(X)))) {
    km <- fit(
      kmeans_model(3, init = rbind(X[1, ], X[6, ], far)), X,
      weights = weights
    )
    expect_equal(km$prototypes[3, ], far)
    expect_equal(tabulate(km$cluster, 3), c(5, 2, 0))
    # the kernel k-means with the coefficients of the same prototypes
    coefs <- rbind(
      replace(numeric(7), 1, 1), replace(numeric(7), 6, 1),
      c(MASS::ginv(t(X)) %*% far)
    )
    expect_equal(coefs %*% X, rbind(X[1, ], X[6, ], far), ignore_attr = TRUE)
    kkm <- fit(
      kmeans_model(3, init = coefs), as_kernel_matrix(tcrossprod(X)),
      weights = weights
    )
    expect_identical(kkm$cluster, km$cluster)
    expect_equal(kkm$prototypes[3, ], coefs[3, ])
    expect_equal(kkm$prototypes %*% X, km$prototypes, ignore_attr = TRUE)
  }
})
