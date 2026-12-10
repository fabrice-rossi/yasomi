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
      args <- list(
        somgrid = d$grid, max.radius = d$max_radius, steps = d$steps,
        mode = mode
      )
      if (weighted) {
        args$weights <- d$weights
      }
      ref <- do.call(batchsom, c(
        list(d$X, prototypes = d$X[rows, ], cut = 0), args
      ))
      coefs <- selection_matrix(rows, nrow(d$X))
      rsom <- do.call(batchsom, c(list(d$D, prototypes = coefs), args))
      expect_s3_class(rsom, "relationalsom")
      expect_equivalent_maps(rsom, ref, d$X)
      ksom <- do.call(batchsom, c(list(d$K, prototypes = coefs), args))
      expect_s3_class(ksom, "kernelsom")
      expect_equivalent_maps(ksom, ref, d$X)
    })
  }
}

test_that("sominit.random() picks the same points for all data types", {
  withr::local_seed(3)
  d <- equivalence_data()
  withr::local_seed(4)
  kinit <- sominit.random(d$K, d$grid, method = "prototypes")
  withr::local_seed(4)
  rinit <- sominit.random(d$D, d$grid, method = "prototypes")
  withr::local_seed(4)
  init <- sominit.random(d$X, d$grid, method = "prototypes")
  expect_equal(kinit, rinit)
  expect_equal(kinit %*% d$X, init)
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
    args <- if (weighted) list(weights = d$weights) else list()
    km <- do.call(batchkmeans, c(
      list(d$X, ncenters, prototypes = d$X[rows, ]), args
    ))
    kkm <- do.call(batchkmeans, c(
      list(d$K, ncenters, prototypes = selection_matrix(rows, nrow(d$X))),
      args
    ))
    expect_equal(error.quantisation(kkm), error.quantisation(km))
    expect_equal(kkm$errors, km$errors)
    expect_equal(kkm$classif, km$classif)
    expect_equal(kkm$prototypes %*% d$X, km$prototypes, ignore_attr = TRUE)
  })
}

# Known bugs: these tests describe the expected behaviour and are skipped
# until the bugs are fixed.

test_that("relational and kernel SOMs keep the prototypes of empty units", {
  skip("empty units get NaN prototypes (#26)")
  fit <- fit_reference_map("relational", kernel = "zeroone")
  expect_false(anyNA(fit$prototypes))
  expect_false(anyNA(as.matrix(prototype.distances(fit))))
})

test_that("batchkmeans() accepts clusters with a single point", {
  skip("batchkmeans() fails on clusters with one point (#27)")
  X <- rbind(matrix(0, nrow = 5, ncol = 2), c(10, 10))
  km <- batchkmeans(X, 2, prototypes = X[c(1, 6), ])
  expect_equal(km$prototypes, rbind(c(0, 0), c(10, 10)))
})
