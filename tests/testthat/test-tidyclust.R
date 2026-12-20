skip_if_not_installed("tidyclust")

#' Training and test data for the tidyclust tests
#'
#' @returns A list of two data frames with named columns.
#' @noRd
tidyclust_data <- function() {
  data <- reference_data()
  names <- c("sepal_length", "sepal_width", "petal_length", "petal_width")
  lapply(data[c("train", "test")], function(x) {
    stats::setNames(as.data.frame(x), names)
  })
}

test_that("som_clust() builds a tidyclust specification", {
  spec <- som_clust(xdim = 4, ydim = 3, topology = "hexagonal")
  expect_s3_class(spec, c("som_clust", "cluster_spec"))
  expect_equal(spec$engine, "yasomi")
  expect_equal(rlang::eval_tidy(spec$args$xdim), 4)
  expect_snapshot({
    spec
    tidyclust::set_engine(som_clust(xdim = 2, ydim = 2), "yasomi", steps = 5)
    som_clust()
    # tune sets values, not quosures
    update(som_clust(xdim = tune::tune(), ydim = 3),
      parameters = tibble::tibble(xdim = 6L)
    )
  })
  expect_output(expect_invisible(print(spec)))
})

test_that("update() changes the arguments of the specification", {
  spec <- som_clust(xdim = 4, ydim = 3) |>
    tidyclust::set_engine("yasomi", steps = 5)
  updated <- update(spec,
    ydim = 5, wrap = "both", neighbourhood = "linear", steps = 8
  )
  expect_equal(rlang::eval_tidy(updated$args$xdim), 4)
  expect_equal(rlang::eval_tidy(updated$args$ydim), 5)
  expect_equal(rlang::eval_tidy(updated$args$wrap), "both")
  expect_equal(rlang::eval_tidy(updated$args$neighbourhood), "linear")
  expect_equal(rlang::eval_tidy(updated$eng_args$steps), 8)
  # as in parsnip, new engine arguments are given by set_engine()
  expect_error(update(spec, min_radius = 1), "will be ignored")
  fresh <- update(spec, xdim = 2, fresh = TRUE)
  expect_equal(rlang::eval_tidy(fresh$args$xdim), 2)
  expect_true(rlang::quo_is_null(fresh$args$ydim))
  expect_length(fresh$eng_args, 0)
  tuned <- update(som_clust(xdim = tune::tune()),
    parameters = tibble::tibble(xdim = 6L)
  )
  expect_equal(rlang::eval_tidy(tuned$args$xdim), 6L)
})

test_that("the yasomi engine fits the map of som_model()", {
  data <- tidyclust_data()
  spec <- som_clust(
    xdim = 4, ydim = 3, topology = "hexagonal",
    neighbourhood = "linear", max_radius = 3
  ) |>
    tidyclust::set_engine("yasomi", steps = 10, min_radius = 0.5)
  fitted <- generics::fit(spec, ~., data = data$train)
  expect_s3_class(fitted, "cluster_fit")
  map <- tidyclust::extract_fit_engine(fitted)
  expect_s3_class(map, "som_numeric")
  model <- som_model(som_grid(4, 3, topology = "hexagonal"),
    neighbourhood = "linear", max_radius = 3, steps = 10, min_radius = 0.5
  )
  direct <- generics::fit(model, data$train)
  expect_equal(map$prototypes, direct$prototypes)
  expect_equal(map$unit, direct$unit)
  expect_equal(map$model, direct$model)
})

test_that("the engine codes the factors by the indicators of their levels", {
  data <- tidyclust_data()$train
  data$group <- factor(rep(c("a", "b", "c"), length.out = nrow(data)))
  spec <- som_clust(xdim = 3, ydim = 2) |>
    tidyclust::set_engine("yasomi", steps = 5)
  # all the levels (no reference level, #154), coded by yasomi (#152)
  expected <- c(
    "I(2 * sepal_length)", "petal_width", "group_a", "group_b", "group_c"
  )
  formula <- ~ I(2 * sepal_length) + petal_width + group
  fitted <- generics::fit(spec, formula, data = data)
  map <- tidyclust::extract_fit_engine(fitted)
  expect_equal(colnames(map$prototypes), expected)
  direct <- generics::fit(som_model(som_grid(3, 2), steps = 5), formula,
    data = data
  )
  expect_equal(map$prototypes, direct$prototypes)
  expect_equal(map$scaling, direct$scaling)
  # the coding of the factors is an engine argument
  famd <- generics::fit(
    tidyclust::set_engine(spec, "yasomi", steps = 5, factors = "famd"),
    formula,
    data = data
  )
  direct <- generics::fit(
    som_model(som_grid(3, 2), steps = 5, factors = "famd"), formula,
    data = data
  )
  expect_equal(
    tidyclust::extract_fit_engine(famd)$prototypes,
    direct$prototypes
  )
  # the levels are replayed on new data, whatever their order
  new_data <- data[c(3, 1, 2), ]
  new_data$group <- factor(as.character(new_data$group),
    levels = c("c", "b", "a")
  )
  expect_equal(
    predict(fitted, new_data)$.pred_cluster,
    predict(fitted, data[c(3, 1, 2), ])$.pred_cluster
  )
  skip_if_not_installed("workflows")
  wflow <- workflows::workflow(
    ~ I(2 * sepal_length) + petal_width + group, spec
  )
  map <- tidyclust::extract_fit_engine(generics::fit(wflow, data))
  expect_equal(colnames(map$prototypes), expected)
})

test_that("a workflow fits a map to mixed data through a recipe", {
  skip_if_not_installed("workflows")
  skip_if_not_installed("recipes")
  ## a factor of two frequent levels and a rare one, merged by the recipe,
  ## and an ordered factor
  mixed <- lapply(tidyclust_data(), function(x) {
    n <- nrow(x)
    x$colour <- factor(rep(c("blue", "red", "blue"), length.out = n))
    x$size <- factor(rep(c("small", "medium", "large"), length.out = n),
      levels = c("small", "medium", "large"), ordered = TRUE
    )
    x
  })
  mixed$train$colour <- factor(
    replace(as.character(mixed$train$colour), 7, "white")
  )
  recipe <- recipes::recipe(~., data = mixed$train) |>
    recipes::step_other(colour, threshold = 0.1) |>
    recipes::step_dummy(recipes::all_nominal_predictors(), one_hot = TRUE) |>
    recipes::step_normalize(recipes::all_numeric_predictors())
  spec <- som_clust(xdim = 4, ydim = 3) |>
    tidyclust::set_engine("yasomi", steps = 10)
  fitted <- generics::fit(workflows::workflow(recipe, spec), mixed$train)
  map <- tidyclust::extract_fit_engine(fitted)
  ## the map of the baked data, whose rare level joined "other"
  prepared <- recipes::prep(recipe, mixed$train)
  baked <- recipes::bake(prepared, new_data = NULL)
  expect_setequal(
    grep("^colour", names(baked), value = TRUE),
    c("colour_blue", "colour_red", "colour_other")
  )
  expect_equal(colnames(map$prototypes), names(baked))
  direct <- generics::fit(
    som_model(som_grid(4, 3), steps = 10), as.matrix(baked)
  )
  expect_equal(map$prototypes, direct$prototypes)
  expect_equal(map$unit, direct$unit)
  ## new data go through the same recipe, a level unknown to the training
  ## data included
  test <- mixed$test
  test$colour <- factor(
    replace(as.character(test$colour), 2, "green")
  )
  clusters <- function(data) {
    baked <- recipes::bake(prepared, new_data = data)
    units <- stats::predict(direct, as.matrix(baked))$.unit
    factor(paste0("Cluster_", units), levels = paste0("Cluster_", 1:12))
  }
  ## the workflow turns the unknown level into a missing value before the
  ## recipe, with a warning, and the map assigns the observation by its
  ## other variables
  warnings <- testthat::capture_warnings(
    predicted <- stats::predict(fitted, test)$.pred_cluster
  )
  expect_match(warnings, "green", all = FALSE)
  missing <- test
  missing$colour[2] <- NA
  testthat::capture_warnings(expected <- clusters(missing))
  expect_equal(predicted, expected)
  ## with novel levels allowed, the recipe puts it in "other"
  skip_if_not_installed("hardhat")
  blueprint <- hardhat::default_recipe_blueprint(allow_novel_levels = TRUE)
  novel <- workflows::workflow() |>
    workflows::add_recipe(recipe, blueprint = blueprint) |>
    workflows::add_model(spec)
  novel <- generics::fit(novel, mixed$train)
  expect_equal(stats::predict(novel, test)$.pred_cluster, clusters(test))
  expect_false(identical(clusters(test), expected))
})

test_that("the yasomi engine fits maps on wrapped grids", {
  data <- tidyclust_data()
  for (wrap in c("horizontal", "vertical", "both")) {
    spec <- som_clust(xdim = 4, ydim = 4, topology = "hexagonal", wrap = wrap) |>
      tidyclust::set_engine("yasomi", steps = 10)
    map <- tidyclust::extract_fit_engine(
      generics::fit(spec, ~., data = data$train)
    )
    model <- som_model(som_grid(4, 4, topology = "hexagonal", wrap = wrap),
      steps = 10
    )
    direct <- generics::fit(model, data$train)
    expect_equal(map$model$grid$wrap, wrap)
    expect_equal(map$prototypes, direct$prototypes)
    expect_equal(map$unit, direct$unit)
  }
  # the grids that cannot wrap fail as in som_grid()
  expect_error(
    generics::fit(som_clust(xdim = 2, ydim = 3, wrap = "horizontal"), ~.,
      data = data$train
    ),
    class = "yasomi_error_unsupported"
  )
})

test_that("the clusters are the units, in grid order", {
  data <- tidyclust_data()
  fitted <- generics::fit(som_clust(xdim = 4, ydim = 3), ~., data = data$train)
  map <- tidyclust::extract_fit_engine(fitted)
  labels <- paste0("Cluster_", 1:12)
  assignment <- tidyclust::extract_cluster_assignment(fitted)
  expect_equal(assignment$.cluster, factor(labels[map$unit], levels = labels))
  predicted <- stats::predict(fitted, data$test)
  expect_equal(
    predicted$.pred_cluster,
    factor(labels[stats::predict(map, data$test)$.unit], levels = labels)
  )
  units <- stats::predict(fitted, data$test, prefix = "Unit_")$.pred_cluster
  expect_equal(levels(units), paste0("Unit_", 1:12))
  assignment <- tidyclust::extract_cluster_assignment(fitted, prefix = "Unit_")
  expect_equal(
    levels(assignment$.cluster),
    paste0("Unit_", 1:12)
  )
  centroids <- tidyclust::extract_centroids(fitted)
  expect_equal(as.character(centroids$.cluster), labels)
  expect_equal(unname(as.matrix(centroids[-1])), unname(map$prototypes))
  expect_named(centroids, c(".cluster", names(data$train)))
  augmented <- generics::augment(fitted, data$test)
  expect_equal(augmented$.pred_cluster, predicted$.pred_cluster)
  expect_equal(generics::glance(fitted), generics::glance(map))
  expect_snapshot(error = TRUE, {
    stats::predict(fitted, data$test, prefix = 1)
  })
})

test_that("the metrics of tidyclust work, with empty units", {
  data <- tidyclust_data()
  fitted <- generics::fit(som_clust(xdim = 6, ydim = 6), ~., data = data$train)
  map <- tidyclust::extract_fit_engine(fitted)
  expect_gt(sum(tabulate(map$unit, 36) == 0), 0)
  train <- as.matrix(data$train)
  residuals <- rowSums((train - map$prototypes[map$unit, ])^2)
  expect_equal(tidyclust::sse_within_total_vec(fitted), sum(residuals))
  expect_equal(
    tidyclust::sse_total_vec(fitted),
    sum(sweep(train, 2, colMeans(train))^2)
  )
  within <- tidyclust::sse_within(fitted)
  expect_equal(nrow(within), 36)
  expect_equal(within$n_members, tabulate(map$unit, 36))
  expect_equal(
    tidyclust::sse_within_total_vec(fitted, new_data = data$test),
    sum(stats::predict(map, data$test)$.distance^2)
  )
})

test_that("the centroids and sums of squares are in the units of the data", {
  data <- tidyclust_data()
  spec <- som_clust(xdim = 3, ydim = 2) |>
    tidyclust::set_engine("yasomi", steps = 5, scaling = "unit_variance")
  fitted <- generics::fit(spec, ~., data = data$train)
  map <- tidyclust::extract_fit_engine(fitted)
  prototypes <- sweep(
    sweep(map$prototypes, 2, map$scaling$scale, "*"), 2,
    map$scaling$centre, "+"
  )
  centroids <- tidyclust::extract_centroids(fitted)
  expect_equal(unname(as.matrix(centroids[-1])), unname(prototypes))
  train <- as.matrix(data$train)
  summary <- tidyclust::extract_fit_summary(fitted)
  residuals <- rowSums((train - prototypes[map$unit, ])^2)
  expect_equal(sum(summary$sse_within_total_total), sum(residuals))
  expect_equal(summary$sse_total, sum(sweep(train, 2, colMeans(train))^2))
  # tidyclust assigns new data to the closest centroid
  test <- as.matrix(data$test)
  closest <- apply(test, 1, function(x) min(colSums((t(prototypes) - x)^2)))
  expect_equal(
    tidyclust::sse_within_total_vec(fitted, new_data = data$test),
    sum(closest)
  )
})

test_that("the silhouette of tidyclust works, with empty units", {
  # tidyclust computes it with cluster, which it only suggests
  skip_if_not_installed("cluster")
  data <- tidyclust_data()
  fitted <- generics::fit(som_clust(xdim = 6, ydim = 6), ~., data = data$train)
  map <- tidyclust::extract_fit_engine(fitted)
  expect_gt(sum(tabulate(map$unit, 36) == 0), 0)
  # the silhouette parses the labels Cluster_k back into the units k
  distances <- stats::dist(data$train)
  expect_equal(
    tidyclust::silhouette_avg_vec(fitted, dists = distances),
    mean(cluster::silhouette(map$unit, distances)[, "sil_width"])
  )
  silhouette <- tidyclust::silhouette_avg_vec(fitted, new_data = data$test)
  expect_true(is.finite(silhouette))
})

test_that("the summary needs a numerical map with its data", {
  data <- reference_data()
  lean <- generics::fit(som_model(reference_grids()$rect), data$train,
    keep_data = FALSE
  )
  expect_snapshot(error = TRUE, {
    tidyclust::extract_fit_summary(lean)
    tidyclust::extract_fit_summary(fit_reference_map("relational"))
  })
  expect_error(tidyclust::extract_fit_summary(lean),
    class = "yasomi_error_missing_data"
  )
  # the assignment works for every map
  relational <- fit_reference_map("relational")
  expect_equal(
    as.integer(tidyclust::extract_cluster_assignment(relational)$.cluster),
    relational$unit
  )
})

test_that("fitting needs the dimensions of the grid", {
  data <- tidyclust_data()
  expect_snapshot(error = TRUE, {
    generics::fit(som_clust(xdim = 3), ~., data = data$train)
    generics::fit(som_clust(), ~., data = data$train)
  })
})

test_that("the tuning parameters are dials parameters", {
  skip_if_not_installed("dials")
  expect_s3_class(xdim(), "quant_param")
  expect_equal(xdim()$range, list(lower = 2L, upper = 15L))
  expect_equal(ydim(c(3L, 8L))$range, list(lower = 3L, upper = 8L))
  expect_equal(max_radius()$type, "double")
  expect_s3_class(topology(), "qual_param")
  expect_equal(topology()$values, c("rectangular", "hexagonal"))
  expect_equal(neighbourhood()$values, c("gaussian", "linear", "zero_one"))
  expect_s3_class(wrap(), "qual_param")
  expect_equal(wrap()$values, c("none", "horizontal", "vertical", "both"))
  expect_equal(wrap(c("none", "both"))$values, c("none", "both"))
  spec <- som_clust(
    xdim = tune::tune(), ydim = tune::tune(), topology = tune::tune(),
    wrap = tune::tune(), neighbourhood = tune::tune(),
    max_radius = tune::tune()
  )
  parameters <- tidyclust::extract_parameter_set_dials(spec)
  expect_equal(
    parameters$id,
    c("xdim", "ydim", "topology", "wrap", "neighbourhood", "max_radius")
  )
  expect_equal(parameters$object[[4]]$values, wrap()$values)
  expect_equal(parameters$object[[5]]$values, neighbourhood()$values)
})

test_that("a map is tuned in a workflow", {
  skip_if_not_installed("tune")
  skip_if_not_installed("workflows")
  skip_if_not_installed("rsample")
  data <- tidyclust_data()
  spec <- som_clust(
    xdim = tune::tune(), ydim = 3, neighbourhood = tune::tune()
  ) |>
    tidyclust::set_engine("yasomi", steps = 5)
  wflow <- workflows::workflow(~., spec)
  folds <- withr::with_seed(1, rsample::vfold_cv(data$train, v = 2))
  grid <- expand.grid(
    xdim = c(2L, 3L), neighbourhood = c("gaussian", "linear"),
    stringsAsFactors = FALSE
  )
  results <- tidyclust::tune_cluster(wflow,
    resamples = folds, grid = grid,
    metrics = tidyclust::cluster_metric_set(tidyclust::sse_within_total)
  )
  metrics <- tune::collect_metrics(results)
  expect_equal(nrow(metrics), 4)
  expect_true(all(metrics$n == 2))
  best <- tune::select_best(results, metric = "sse_within_total")
  final <- generics::fit(tune::finalize_workflow(wflow, best), data$train)
  map <- tidyclust::extract_fit_engine(final)
  expect_equal(map$model$grid$xdim, best$xdim)
  expect_equal(map$model$neighbourhood, best$neighbourhood)
})

test_that("the wrap of the grid is tuned", {
  skip_if_not_installed("tune")
  skip_if_not_installed("workflows")
  skip_if_not_installed("rsample")
  data <- tidyclust_data()
  spec <- som_clust(xdim = 4, ydim = 3, wrap = tune::tune()) |>
    tidyclust::set_engine("yasomi", steps = 5)
  wflow <- workflows::workflow(~., spec)
  folds <- withr::with_seed(2, rsample::vfold_cv(data$train, v = 2))
  results <- tidyclust::tune_cluster(wflow,
    resamples = folds, grid = data.frame(wrap = c("none", "both")),
    metrics = tidyclust::cluster_metric_set(tidyclust::sse_within_total)
  )
  metrics <- tune::collect_metrics(results)
  expect_setequal(metrics$wrap, c("none", "both"))
  best <- tune::select_best(results, metric = "sse_within_total")
  final <- generics::fit(tune::finalize_workflow(wflow, best), data$train)
  map <- tidyclust::extract_fit_engine(final)
  expect_equal(map$model$grid$wrap, best$wrap)
})
