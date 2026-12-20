#' Mixed data for the tests of the coding of factors
#'
#' @param n the number of observations.
#' @returns A data frame with two numerical variables, a factor with an
#'   unused level, an ordered factor, a character and a logical column.
#' @noRd
mixed_data <- function(n = 60) {
  data.frame(
    x = sin(seq_len(n)),
    y = 2 * cos(seq_len(n) / 3),
    colour = factor(rep(c("red", "blue", "green", "blue"), length.out = n),
      levels = c("red", "blue", "green", "white")
    ),
    size = factor(rep(c("small", "large", "medium"), length.out = n),
      levels = c("small", "medium", "large"), ordered = TRUE
    ),
    shape = rep(c("square", "circle"), length.out = n),
    flag = rep(c(TRUE, FALSE, FALSE), length.out = n)
  )
}

#' Indicators of the levels of a factor, computed naively
#'
#' @param x a factor, character or logical vector.
#' @param levels the levels.
#' @returns The 0/1 matrix of the indicators, `NA` for a missing value.
#' @noRd
naive_indicators <- function(x, levels) {
  values <- as.character(x)
  sapply(levels, function(level) as.double(values == level))
}

#' Weighted unbiased variances of the columns of a matrix
#'
#' @param x a numeric matrix without missing values.
#' @param weights the weights of the rows.
#' @returns The variances of the columns, as `data_scaling()` computes them.
#' @noRd
weighted_variances <- function(x, weights) {
  diag(stats::cov.wt(x, wt = weights / sum(weights))$cov)
}

test_that("factors, characters and logicals are coded by indicators", {
  data <- mixed_data()
  map <- fit(som_model(som_grid(4, 3), steps = 5, factors = "raw"), data)
  expect_equal(colnames(map$prototypes), c(
    "x", "y", "colour_red", "colour_blue", "colour_green",
    "size_small", "size_medium", "size_large",
    "shape_circle", "shape_square", "flag_FALSE", "flag_TRUE"
  ))
  # the unused level is dropped, the strings sorted as in the C locale
  expected <- cbind(
    data$x, data$y,
    naive_indicators(data$colour, c("red", "blue", "green")),
    naive_indicators(data$size, c("small", "medium", "large")),
    naive_indicators(data$shape, c("circle", "square")),
    naive_indicators(data$flag, c("FALSE", "TRUE"))
  )
  expect_equal(unname(map$data), unname(expected))
  expect_equal(map$coding$assign, c(1, 2, 3, 3, 3, 4, 4, 4, 5, 5, 6, 6))
  expect_null(map$coding$terms)
  # a data frame of numerical variables is not coded
  expect_null(fit(som_model(som_grid(4, 3)), data[1:2])$coding)
})

test_that("the codings weigh the factors as documented", {
  data <- mixed_data()
  weights <- rep(c(1, 3, 0.5), length.out = nrow(data))
  colour <- naive_indicators(data$colour, c("red", "blue", "green"))
  proportions <- colSums(weights * colour) / sum(weights)
  columns <- c("colour_red", "colour_blue", "colour_green")
  coded <- function(factors) {
    model <- som_model(som_grid(4, 3), steps = 5, factors = factors)
    map <- fit(model, data, weights = weights)
    list(map = map, scaling = lapply(map$scaling, `[`, columns))
  }
  raw <- coded("raw")$scaling
  expect_equal(unname(raw$centre), rep(0, 3))
  expect_equal(unname(raw$scale), rep(1, 3))
  # balanced: a total variance of 1, every pair of levels at the same
  # distance
  balanced <- coded("balanced")
  expect_equal(unname(balanced$scaling$centre), rep(0, 3))
  expect_equal(
    sum(weighted_variances(balanced$map$data[, columns], weights)), 1
  )
  expect_equal(
    unname(balanced$scaling$scale)^2,
    rep(sum(weighted_variances(colour, weights)), 3)
  )
  # standardised: every indicator of unit variance
  standardised <- coded("standardised")
  expect_equal(unname(standardised$scaling$centre), unname(proportions))
  expect_equal(
    unname(weighted_variances(standardised$map$data[, columns], weights)),
    rep(1, 3)
  )
  # famd: (I - p) / sqrt(p)
  famd <- coded("famd")$scaling
  expect_equal(unname(famd$centre), unname(proportions))
  expect_equal(unname(famd$scale), unname(sqrt(proportions)))
})

test_that("a map with factors is the map of its coded matrix", {
  data <- mixed_data()
  for (scaling in c("none", "unit_variance")) {
    model <- som_model(som_grid(4, 3), steps = 6, scaling = scaling)
    map <- fit(model, data)
    raw <- fit(update(model, factors = "raw", scaling = "none"), data)$data
    scaled <- sweep(sweep(raw, 2, map$scaling$centre), 2, map$scaling$scale,
      FUN = "/"
    )
    direct <- fit(update(model, scaling = "none"), scaled)
    expect_equal(map$prototypes, direct$prototypes)
    expect_equal(map$unit, direct$unit)
    expect_equal(map$data, scaled)
  }
  # the numerical variables are scaled, the indicators keep their weights
  expect_equal(
    unname(map$scaling$scale[1:2]),
    c(stats::sd(data$x), stats::sd(data$y))
  )
})

test_that("ordered factors can be coded by their integer codes", {
  data <- mixed_data()
  data$size <- factor(as.character(data$size),
    levels = c("small", "medium", "large", "huge"), ordered = TRUE
  )
  data$size[data$size == "medium"] <- NA
  model <- som_model(som_grid(4, 3),
    steps = 5, ordered = "integer", scaling = "unit_variance"
  )
  map <- fit(model, data)
  expect_true("size" %in% colnames(map$prototypes))
  # the codes of the declared levels, missing levels included
  codes <- c(small = 1, medium = 2, large = 3)[as.character(data$size)]
  expect_equal(
    unname(map$scaling$centre["size"]), mean(codes, na.rm = TRUE)
  )
  expect_equal(
    unname(map$scaling$scale["size"]), stats::sd(codes, na.rm = TRUE)
  )
  # the labels of new data are matched, whatever the order of their levels
  new_data <- data[c(1, 2, 4), ]
  new_data$size <- factor(as.character(new_data$size),
    levels = c("large", "small")
  )
  expect_equal(predict(map, new_data), predict(map, data[c(1, 2, 4), ]))
})

test_that("a formula selects and transforms the variables", {
  data <- mixed_data()
  data$z <- exp(data$y)
  model <- som_model(som_grid(4, 3), steps = 6, scaling = "unit_variance")
  map <- fit(model, ~ log(z) + x + colour, data = data)
  expect_equal(colnames(map$prototypes), c(
    "log(z)", "x", "colour_red", "colour_blue", "colour_green"
  ))
  frame <- data.frame(
    `log(z)` = log(data$z), x = data$x, colour = data$colour,
    check.names = FALSE
  )
  direct <- fit(model, frame)
  expect_equal(map$prototypes, direct$prototypes)
  expect_s3_class(map$coding$terms, "terms")
  # the other orders of the arguments
  expect_equal(
    fit(model, ~ log(z) + x + colour, data)$prototypes,
    map$prototypes
  )
  expect_equal(
    fit(model, data, ~ log(z) + x + colour)$prototypes,
    map$prototypes
  )
  expect_equal(
    fit(model, ~., data = data[1:3])$prototypes,
    fit(model, data[1:3])$prototypes
  )
  # new data are transformed by the formula
  new_data <- data[c(2, 7, 30), ]
  expect_equal(predict(map, new_data), predict(direct, frame[c(2, 7, 30), ]))
  expect_equal(
    quantisation_error(map, new_data = data),
    quantisation_error(map)
  )
  # a matrix with column names is a data frame
  numeric_map <- fit(model, ~ x + y, data = as.matrix(data[1:2]))
  expect_equal(
    predict(numeric_map, as.matrix(data[1:5, 1:2])),
    predict(numeric_map, data[1:5, ])
  )
})

test_that("functions of the formula are predicted safely", {
  data <- mixed_data()
  model <- som_model(som_grid(4, 3), steps = 6)
  map <- fit(model, ~ poly(x, 2) + cbind(y, x), data = data)
  expect_equal(colnames(map$prototypes), c(
    "poly(x, 2)1", "poly(x, 2)2", "cbind(y, x)y", "cbind(y, x)x"
  ))
  # poly() keeps the coefficients of the training data (predvars)
  expect_equal(predict(map, data[c(4, 9), ]), predict(map, data)[c(4, 9), ],
    ignore_attr = TRUE
  )
  # a matrix column without names in a data frame
  frame <- data.frame(x = data$x)
  frame$m <- cbind(data$y, data$x)
  expect_equal(
    colnames(fit(model, frame)$prototypes), c("x", "m1", "m2")
  )
})

test_that("unknown levels of new data are coded as missing values", {
  data <- mixed_data()
  map <- fit(som_model(som_grid(4, 3), steps = 6), data)
  new_data <- data[c(1, 2, 5), ]
  new_data$colour <- as.character(new_data$colour)
  new_data$colour[2] <- "purple"
  new_data$shape[3] <- "triangle"
  expect_snapshot(predicted <- predict(map, new_data))
  expect_warning(predict(map, new_data), class = "yasomi_warning_novel_level")
  missing <- new_data
  missing$colour[2] <- NA
  missing$shape[3] <- NA
  expect_equal(predicted, predict(map, missing))
  expect_equal(predicted$.unit[1], predict(map, data[1, ])$.unit)
  # the level unused in the training data is unknown too
  new_data <- data[1, ]
  new_data$colour <- "white"
  expect_warning(predict(map, new_data), class = "yasomi_warning_novel_level")
})

test_that("missing values of factors are kept", {
  data <- mixed_data()
  data$colour[c(3, 8)] <- NA
  data$flag[5] <- NA
  map <- fit(som_model(som_grid(4, 3), steps = 6), data)
  columns <- c("colour_red", "colour_blue", "colour_green")
  expect_true(all(is.na(map$data[c(3, 8), columns])))
  expect_false(anyNA(map$data[-c(3, 8, 5), ]))
  expect_equal(predict(map, data)$.unit, map$unit)
})

test_that("the coding is described", {
  data <- mixed_data()
  model <- som_model(som_grid(4, 3), steps = 6, ordered = "integer")
  expect_snapshot({
    model
    update(model, ordered = NULL, factors = "famd")
    update(model, ordered = NULL, factors = "raw")
    fit(model, ~ x + colour + size, data = data)
    summary(fit(update(model, factors = "standardised"), data[2:3]))
  })
})

test_that("the formula and the variables of new data are checked", {
  data <- mixed_data()
  model <- som_model(som_grid(4, 3), steps = 5)
  map <- fit(model, ~ log(abs(x)) + colour, data = data)
  frame_map <- fit(model, data)
  new_data <- data
  new_data$colour <- as.numeric(new_data$colour)
  numeric <- data
  numeric$x <- as.character(numeric$x)
  expect_snapshot(error = TRUE, {
    fit(model, ~x, data = dist(data[1:2]))
    fit(model, ~x)
    fit(model, data, formula = "x")
    fit(model, y ~ x, data = data)
    fit(model, ~ x * y, data = data)
    fit(model, ~ x + offset(y), data = data)
    fit(model, ~1, data = data)
    fit(model, data.frame(x = 1:4, day = as.Date("2026-12-20") + 1:4))
    fit(model, data.frame(x = 1:4, f = factor(rep(NA, 4), levels = "a")))
    predict(map, data[c("colour")])
    predict(frame_map, data[c("x", "y", "size", "shape", "flag")])
    predict(frame_map, as.list(data))
    predict(frame_map, new_data)
    predict(frame_map, numeric)
  })
  expect_error(predict(map, data["colour"]),
    class = "yasomi_error_dimension"
  )
  expect_error(fit(model, ~ x * y, data = data),
    class = "yasomi_error_unsupported"
  )
  expect_error(predict(frame_map, new_data), class = "yasomi_error_unsupported")
})

test_that("the indicators of a constant factor or an empty level weigh 1", {
  data <- mixed_data(12)
  data$constant <- factor("a")
  data$colour <- factor(rep(c("red", "blue"), 6))
  for (factors in c("balanced", "standardised", "famd")) {
    model <- som_model(som_grid(3, 2), steps = 4, factors = factors)
    map <- fit(model, data[c("x", "constant", "colour")])
    expect_equal(unname(map$scaling$scale["constant_a"]), 1)
  }
  # a level of zero weight (e.g. out of a bootstrap sample)
  coded <- fit(som_model(som_grid(3, 2), factors = "raw"), data["colour"])
  weights <- as.double(data$colour == "red")
  famd <- data_scaling(
    coded$data, weights, "none",
    list(
      variables = coded$coding$variables, assign = coded$coding$assign,
      factors = "famd"
    )
  )
  expect_equal(unname(famd$scale), c(1, 1))
})

test_that("the reliability takes data frames with factors", {
  data <- mixed_data()
  model <- som_model(som_grid(3, 2), steps = 5)
  set.seed(1)
  reliability <- som_reliability(model, data, n_boot = 3)
  expect_s3_class(reliability, "som_reliability")
})

test_that("the coded data are decoded into the variables", {
  data <- mixed_data()
  data$colour[c(3, 8)] <- NA
  map <- fit(som_model(som_grid(4, 3), steps = 5, factors = "famd"), data)
  decoded <- decode_frame(map$coding, undo_scaling(map$data, map$scaling))
  expected <- data
  expected$colour <- droplevels(expected$colour)
  expected$shape <- factor(expected$shape)
  expected$flag <- factor(expected$flag)
  expect_equal(decoded, expected)
  # integer codes, and a matrix variable whose columns stay apart
  model <- som_model(som_grid(4, 3), steps = 5, ordered = "integer")
  map <- fit(model, ~ poly(x, 2) + size, data = data)
  decoded <- decode_frame(map$coding, undo_scaling(map$data, map$scaling))
  expect_equal(names(decoded), c("poly(x, 2)1", "poly(x, 2)2", "size"))
  expect_equal(decoded$size, data$size)
  # values between the codes go to the nearest level, within the levels
  codes <- cbind(0, 0, c(-1, 1.4, 1.6, 7))
  expect_equal(
    as.character(decode_frame(map$coding, codes)$size),
    c("small", "small", "medium", "large")
  )
})

test_that("tidy() and augment() give the variables in their units", {
  data <- mixed_data()
  data$colour[c(3, 8)] <- NA
  rownames(data) <- paste0("o", seq_len(nrow(data)))
  model <- som_model(som_grid(4, 3), steps = 5, scaling = "unit_variance")
  map <- fit(model, ~ log(2 + x) + y + colour + size, data = data)
  augmented <- augment(map)
  expect_named(augmented, c(
    "log(2 + x)", "y", "colour", "size", ".unit", ".distance"
  ))
  expect_equal(augmented[["log(2 + x)"]], log(2 + data$x))
  expect_equal(augmented$y, data$y)
  expect_equal(augmented$colour, droplevels(data$colour))
  expect_equal(augmented$size, data$size)
  expect_equal(rownames(augmented), rownames(data))
  expect_equal(augmented$.distance, predict(map, data)$.distance)
  tidied <- tidy(map)
  expect_equal(
    as.matrix(tidied[colnames(map$prototypes)]),
    undo_scaling(map$prototypes, map$scaling),
    ignore_attr = TRUE
  )
  # a factor by the proportions of its levels
  colours <- c("colour_red", "colour_blue", "colour_green")
  expect_equal(rowSums(tidied[colours]), rep(1, 12))
  expect_true(all(tidied[colours] >= 0))
})

test_that("the indicators of a factor share an adaptive weight", {
  data <- mixed_data()
  model <- som_model(som_grid(3, 2), steps = 5, scaling = "unit_variance")
  plain <- fit(model, data)
  adaptive <- fit(update(model, algorithm = som_batch(adaptive = TRUE)), data)
  expect_equal(
    adaptive$scaling$scale, plain$scaling$scale /
      sqrt(adaptive$variable_weights)
  )
  for (columns in split(names(plain$scaling$scale), plain$coding$assign)) {
    expect_length(unique(adaptive$variable_weights[columns]), 1)
  }
  # the map of the coded data, the columns grouped by variable
  raw <- fit(update(model, factors = "raw", scaling = "none"), data)$data
  scaled <- sweep(sweep(raw, 2, plain$scaling$centre), 2,
    plain$scaling$scale,
    FUN = "/"
  )
  direct <- fit(
    update(model,
      scaling = "none",
      algorithm = som_batch(adaptive = plain$coding$assign)
    ),
    scaled
  )
  expect_equal(adaptive$prototypes, direct$prototypes)
  expect_equal(adaptive$variable_weights, direct$variable_weights)
  # groups of the variables, not of the columns
  groups <- c("numbers", "numbers", "colour", "levels", "levels", "levels")
  grouped <- fit(update(model, algorithm = som_batch(adaptive = groups)), data)
  direct <- fit(
    update(model,
      scaling = "none",
      algorithm = som_batch(adaptive = groups[plain$coding$assign])
    ),
    scaled
  )
  expect_equal(grouped$prototypes, direct$prototypes)
  columns <- rep(1:2, length.out = ncol(scaled))
  expect_error(
    fit(update(model, algorithm = som_batch(adaptive = columns)), data),
    class = "yasomi_error_dimension"
  )
})

test_that("the importance of a factor permutes it as a whole", {
  data <- mixed_data()
  map <- fit(som_model(som_grid(4, 3), steps = 6), data)
  set.seed(3)
  importance <- variable_importance(map, n_perm = 4)
  # the same permutations of the variables of the data frame
  set.seed(3)
  reference <- predict(map, data)$.unit
  error <- quantisation_error(map)
  naive <- lapply(names(data), function(name) {
    scores <- vapply(1:4, function(r) {
      permuted <- data
      permuted[[name]] <- data[[name]][sample.int(nrow(data))]
      c(
        mean(predict(map, permuted)$.unit != reference),
        quantisation_error(map, new_data = permuted) / error - 1
      )
    }, numeric(2))
    data.frame(
      variable = name, changed = mean(scores[1, ]),
      error_increase = mean(scores[2, ])
    )
  })
  naive <- do.call(rbind, naive)
  naive <- naive[order(-naive$changed), ]
  expect_equal(importance$variable, naive$variable)
  expect_equal(importance$changed, naive$changed)
  expect_equal(importance$error_increase, naive$error_increase)
  # new data, and a term of the formula as a whole
  formula_map <- fit(som_model(som_grid(4, 3), steps = 6), ~ poly(x, 2) + colour,
    data = data
  )
  set.seed(4)
  importance <- variable_importance(formula_map, new_data = data[1:30, ])
  expect_setequal(importance$variable, c("poly(x, 2)", "colour"))
})

test_that("the factors of a map are described by their levels", {
  data <- mixed_data()
  data$colour[c(3, 8)] <- NA
  model <- som_model(som_grid(4, 3), steps = 6, scaling = "unit_variance")
  for (ordered in c("indicators", "integer")) {
    map <- fit(update(model, ordered = ordered), data)
    clusters <- super_cluster(map, k = 3)
    # the map does not know the level absent from the training data
    expect_equal(
      describe_units(map, clusters = clusters),
      describe_units(map, droplevels(data), clusters)
    )
  }
  expect_setequal(
    describe_units(map)$variable,
    c("x", "y", "colour", "size", "shape", "flag")
  )
  set.seed(5)
  association <- som_association(map, NULL, n_perm = 9)
  set.seed(5)
  expect_equal(association, som_association(map, droplevels(data),
    n_perm = 9
  ))
  expect_equal(
    association$type,
    c("numerical", "numerical", rep("categorical", 4))
  )
})

test_that("missing factors are imputed by their most frequent level", {
  data <- mixed_data()
  data$colour[c(3, 8)] <- NA
  data$size[c(4, 8)] <- NA
  data$x[5] <- NA
  for (ordered in c("indicators", "integer")) {
    map <- fit(som_model(som_grid(4, 3), steps = 6, ordered = ordered), data)
    imputed <- som_impute(map)
    prototypes <- undo_scaling(map$prototypes, map$scaling)
    columns <- c("colour_red", "colour_blue", "colour_green")
    expected <- columns[max.col(prototypes[map$unit[c(3, 8)], columns])]
    expect_equal(
      as.character(imputed$colour[c(3, 8)]), sub("colour_", "", expected)
    )
    expect_equal(imputed$x[5], unname(prototypes[map$unit[5], "x"]))
    expect_false(anyNA(imputed))
    expect_equal(imputed[-c(3, 4, 5, 8), "y"], data[-c(3, 4, 5, 8), "y"])
    # new data keep their row names
    new_data <- data[c(3, 4, 9), ]
    imputed_new <- som_impute(map, new_data)
    expect_equal(imputed_new, imputed[c(3, 4, 9), ], ignore_attr = "row.names")
    expect_equal(rownames(imputed_new), c("3", "4", "9"))
  }
  expect_true(is.ordered(imputed$size))
})

test_that("the grid is suggested from the coded data", {
  data <- mixed_data()
  for (factors in c("balanced", "famd")) {
    map <- fit(som_model(som_grid(3, 2),
      steps = 2, scaling = "unit_variance", factors = factors
    ), data)
    expect_equal(
      suggest_grid(data, scaling = "unit_variance", factors = factors),
      suggest_grid(map$data)
    )
  }
  map <- fit(som_model(som_grid(3, 2), steps = 2, ordered = "integer"), data)
  expect_equal(
    suggest_grid(data, ordered = "integer", units = 20),
    suggest_grid(map$data, units = 20)
  )
})
