# A GTM fitted to a formula and to factors (#226): the coding of the
# self-organising maps (see test-coding.R), the fit of the coded matrix, new
# data, the tidiers and the functions that describe a map.

#' A GTM of the mixed data of the tests of the coding, on a small grid
#' @noRd
mixed_gtm <- function(data = mixed_data(), ..., formula = NULL,
                      weights = NULL, grid = som_grid(5, 4)) {
  model <- gtm_model(grid, scaling = "unit_variance", ...)
  without_coarse_warning(
    fit(model, data, formula = formula, weights = weights)
  )
}

test_that("a GTM specification holds the coding of the factors", {
  model <- gtm_model(som_grid(5, 4))
  expect_identical(model$factors, "balanced")
  expect_identical(model$ordered, "indicators")
  coded <- update(model, factors = "famd", ordered = "integer")
  expect_identical(coded$factors, "famd")
  expect_identical(coded$ordered, "integer")
  expect_identical(update(coded, factors = NULL)$factors, "balanced")
  expect_snapshot(coded)
  expect_error(gtm_model(som_grid(5, 4), factors = "dummy"), "factors")
  expect_error(gtm_model(som_grid(5, 4), ordered = "ranks"), "ordered")
})

test_that("a GTM with factors is the GTM of its coded matrix", {
  data <- mixed_data()
  for (factors in c("balanced", "raw", "standardised", "famd")) {
    gtm <- mixed_gtm(data, factors = factors)
    # the coding of a self-organising map of the same data
    som <- fit(
      som_model(som_grid(4, 3),
        steps = 2, scaling = "unit_variance", factors = factors
      ),
      data
    )
    expect_equal(gtm$data, som$data)
    expect_equal(gtm$scaling, som$scaling)
    expect_equal(gtm$coding, som$coding)
    expect_identical(gtm$dimension, ncol(som$data))
    direct <- without_coarse_warning(
      fit(gtm_model(som_grid(5, 4)), gtm$data)
    )
    expect_equal(gtm$prototypes, direct$prototypes)
    expect_equal(gtm$mapping, direct$mapping)
    expect_equal(gtm$beta, direct$beta)
    expect_equal(gtm$trace, direct$trace)
    expect_null(direct$coding)
  }
  expect_s3_class(gtm, c("gtm_numeric", "gtm_fit", "som_numeric", "som_fit"),
    exact = TRUE
  )
  expect_equal(colnames(gtm$mapping), colnames(som$data))
})

test_that("a GTM codes ordered factors, weights and missing factors", {
  data <- mixed_data()
  weights <- rep(c(1, 3, 0.5), length.out = nrow(data))
  data$colour[c(3, 8)] <- NA
  gtm <- mixed_gtm(data, ordered = "integer", weights = weights)
  som <- fit(
    som_model(som_grid(4, 3),
      steps = 2, scaling = "unit_variance", ordered = "integer"
    ),
    data,
    weights = weights
  )
  expect_true("size" %in% colnames(gtm$prototypes))
  expect_equal(gtm$data, som$data)
  expect_equal(gtm$scaling, som$scaling)
  # a missing factor is integrated out
  colours <- c("colour_red", "colour_blue", "colour_green")
  expect_true(all(is.na(gtm$data[c(3, 8), colours])))
  expect_false(anyNA(gtm$prototypes))
  direct <- without_coarse_warning(
    fit(gtm_model(som_grid(5, 4)), gtm$data, weights = weights)
  )
  expect_equal(gtm$prototypes, direct$prototypes)
  expect_equal(gtm$beta, direct$beta)
})

test_that("a GTM is fitted to a formula", {
  data <- mixed_data()
  formula <- ~ log(2 + x) + y + colour
  gtm <- mixed_gtm(data, formula = formula)
  expect_equal(
    colnames(gtm$prototypes),
    c("log(2 + x)", "y", "colour_red", "colour_blue", "colour_green")
  )
  # the formula first, as tidyclust
  model <- gtm_model(som_grid(5, 4), scaling = "unit_variance")
  first <- without_coarse_warning(fit(model, formula, data))
  expect_equal(first$prototypes, gtm$prototypes)
  named <- without_coarse_warning(fit(model, formula, data = data))
  expect_equal(named$prototypes, gtm$prototypes)
  # the variables of the formula, transformed
  frame <- data.frame(
    `log(2 + x)` = log(2 + data$x), y = data$y, colour = data$colour,
    check.names = FALSE
  )
  direct <- mixed_gtm(frame)
  expect_equal(direct$prototypes, gtm$prototypes)
  expect_equal(direct$beta, gtm$beta)
  expect_snapshot(print(gtm), transform = function(lines) {
    lines[!grepl("iteration|Variance", lines)]
  })
  expect_snapshot(print(summary(gtm)), transform = function(lines) {
    lines[grepl("Formula|Factors", lines)]
  })
  expect_snapshot(error = TRUE, {
    fit(model, formula)
    fit(model, dist(data[1:2]), formula = ~x)
  })
})

test_that("a GTM with factors takes new data as the training data", {
  data <- mixed_data()
  gtm <- mixed_gtm(data, formula = ~ log(2 + x) + y + colour + shape)
  new_data <- data[c(5, 12, 20, 33), ]
  coded <- gtm$data[c(5, 12, 20, 33), ]
  plain <- without_coding(gtm)
  # the scaled columns of the map, which a map without coding rescales
  raw <- undo_scaling(coded, gtm$scaling)
  expect_equal(predict(gtm, new_data), predict(plain, raw))
  expect_equal(
    unname(responsibilities(gtm, new_data)),
    unname(responsibilities(plain, raw))
  )
  expect_equal(
    unname(posterior_means(gtm, new_data)),
    unname(posterior_means(plain, raw))
  )
  expect_equal(
    as.numeric(logLik(gtm, new_data)), as.numeric(logLik(plain, raw))
  )
  # the training data given again are the training data
  expect_equal(
    predict(gtm, data)[c(".unit", ".x", ".y")],
    augment(gtm)[c(".unit", ".x", ".y")],
    ignore_attr = TRUE
  )
  expect_equal(as.numeric(logLik(gtm, data)), as.numeric(logLik(gtm)))
  # an unknown level and a missing factor are integrated out
  novel <- new_data
  novel$colour <- as.character(novel$colour)
  novel$colour[2] <- "purple"
  # one warning for the units and the responsibilities
  expect_snapshot(unknown <- predict(gtm, novel))
  missing <- new_data
  missing$colour[2] <- NA
  expect_equal(unknown, predict(gtm, missing))
  expect_false(anyNA(unknown))
  expect_true(unknown$.log_likelihood[2] != predict(gtm, new_data)$
    .log_likelihood[2])
  expect_equal(unknown[-2, ], predict(gtm, new_data)[-2, ])
})

test_that("the tidiers of a GTM with factors use the units of the data", {
  data <- mixed_data()
  data$colour[c(3, 8)] <- NA
  rownames(data) <- paste0("o", seq_len(nrow(data)))
  gtm <- mixed_gtm(data, formula = ~ log(2 + x) + y + colour + size)
  augmented <- augment(gtm)
  expect_named(augmented, c(
    "log(2 + x)", "y", "colour", "size", ".unit", ".distance", ".x", ".y",
    ".log_likelihood"
  ))
  expect_equal(augmented[["log(2 + x)"]], log(2 + data$x))
  expect_equal(augmented$y, data$y)
  expect_equal(augmented$colour, droplevels(data$colour))
  expect_equal(augmented$size, data$size)
  expect_equal(rownames(augmented), rownames(data))
  tidied <- tidy(gtm)
  expect_equal(
    as.matrix(tidied[colnames(gtm$prototypes)]),
    undo_scaling(gtm$prototypes, gtm$scaling),
    ignore_attr = TRUE
  )
  # the proportions of the levels of a factor sum to 1 over the levels of
  # a factor without missing values, and can leave [0, 1]
  sizes <- c("size_small", "size_medium", "size_large")
  expect_equal(rowSums(tidied[sizes]), rep(1, 20))
  glanced <- glance(gtm)
  expect_identical(glanced$observations, 60L)
  expect_equal(glanced$log_likelihood, as.numeric(logLik(gtm)))
})

test_that("a GTM with factors is described as a map", {
  data <- mixed_data()
  gtm <- mixed_gtm(data[c("x", "y", "colour", "shape")])
  description <- describe_units(gtm)
  expect_setequal(description$variable, c("x", "y", "colour", "shape"))
  expect_setequal(
    stats::na.omit(description$level),
    c("red", "blue", "green", "circle", "square")
  )
  importance <- withr::with_seed(
    3, variable_importance(gtm, n_perm = 3)
  )
  expect_setequal(importance$variable, c("x", "y", "colour", "shape"))
  # a missing factor takes the main level of its unit
  incomplete <- data[1:6, c("x", "y", "colour", "shape")]
  incomplete$colour[2] <- NA
  incomplete$y[4] <- NA
  imputed <- som_impute(gtm, incomplete)
  expect_false(anyNA(imputed))
  expect_true(imputed$colour[2] %in% c("red", "blue", "green"))
  expect_equal(imputed$x, incomplete$x)
  expect_equal(imputed$y[-4], incomplete$y[-4])
  expect_identical(
    as.character(imputed$colour[-2]), as.character(incomplete$colour[-2])
  )
})

test_that("a GTM with factors is tuned", {
  data <- mixed_data()
  model <- gtm_model(som_grid(5, 4), scaling = "unit_variance")
  tuned <- without_coarse_warning(withr::with_seed(
    4, som_tune(model, data[c("x", "y", "colour")], width = c(1, 2), folds = 2)
  ))
  expect_identical(nrow(tuned$results), 2L)
  expect_false(is.null(tuned$best$coding))
  direct <- without_coarse_warning(fit(
    update(model, width = tuned$best$model$width), data[c("x", "y", "colour")]
  ))
  expect_equal(tuned$best$prototypes, direct$prototypes)
})
