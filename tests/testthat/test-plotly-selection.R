## Skipped on CRAN, to keep its check short: CI and devtools::test() run
## these tests, and the examples and the vignettes draw the displays there.
skip_on_cran()

test_that("the selection display embeds the observations and the variables", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("crosstalk")
  map <- plotly_map()
  flowers <- crosstalk::SharedData$new(iris, group = "flowers")
  figure <- som_plotly(map, type = "selection", link = flowers)
  data <- plotly_built(figure)
  expect_length(data$data, 1L)
  trace <- data$data[[1]]
  expect_identical(trace$type, "bar")
  expect_identical(trace$orientation, "h")
  expect_length(trace$x, 0L)
  setup <- trace$meta$selection
  expect_identical(setup$group, "flowers")
  expect_identical(setup$keys, as.character(flowers$key()))
  expect_identical(setup$weights, rep(1, 150))
  ## the training variables, in their original units
  training <- description_data(map, NULL, rlang::current_env())
  expect_identical(
    vapply(setup$columns, `[[`, "", "variable"), names(training)
  )
  for (j in seq_along(training)) {
    expect_identical(setup$columns[[j]]$values, unname(training[[j]]))
  }
  ## the threshold of the test values, the title, the height
  expect_identical(
    vapply(data$layout$shapes, `[[`, 1, "x0"), c(-2, 2)
  )
  expect_match(data$layout$title$text, "Select observations")
  expect_identical(figure$height, 400L)
  ## crosstalk, and the script that draws the selections
  expect_true("crosstalk" %in% vapply(figure$dependencies, `[[`, "", "name"))
  expect_identical(figure_scripts(figure), selection_script())
  expect_match(selection_script(), "el.yasomiSelection", fixed = TRUE)
})

test_that("the selection display describes any variables", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("crosstalk")
  weights <- rep(1:3, length.out = 150)
  map <- fit(som_model(som_grid(5, 4)), scale(iris[1:4]), weights = weights)
  flowers <- crosstalk::SharedData$new(
    data.frame(id = paste0("f", 1:150)),
    key = ~id, group = "flowers"
  )
  values <- data.frame(
    species = iris$Species, petal = iris$Petal.Length,
    wide = iris$Sepal.Width > 3
  )
  values$petal[c(3, 50)] <- NA
  values$species[7] <- NA
  figure <- som_plotly(map, type = "selection", link = flowers, values = values)
  data <- plotly_built(figure)
  setup <- data$data[[1]]$meta$selection
  expect_identical(setup$keys, paste0("f", 1:150))
  expect_identical(setup$weights, weights)
  columns <- setup$columns
  expect_identical(
    vapply(columns, `[[`, "", "variable"), c("species", "petal", "wide")
  )
  ## the levels of the factors, and the code of the level of each
  ## observation
  expect_identical(columns[[1]]$levels, levels(iris$Species))
  expect_identical(columns[[1]]$codes, as.integer(values$species))
  expect_identical(columns[[2]]$values, values$petal)
  expect_identical(columns[[3]]$levels, c("FALSE", "TRUE"))
  expect_identical(columns[[3]]$codes, as.integer(values$wide) + 1L)
  ## a bar per numerical variable and per level
  expect_identical(figure$height, 400L)
  many <- data.frame(level = factor(seq_len(150) %% 30), x = 1)
  figure <- som_plotly(map, type = "selection", link = flowers, values = many)
  expect_identical(figure$height, 18L * 31L + 120L)
  ## a single variable
  figure <- som_plotly(map,
    type = "selection", link = flowers, values = iris$Petal.Width
  )
  setup <- plotly_built(figure)$data[[1]]$meta$selection
  expect_identical(setup$columns[[1]]$variable, "variable")
  expect_identical(setup$columns[[1]]$values, iris$Petal.Width)
})

test_that("the selection display checks its arguments", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("crosstalk")
  map <- plotly_map()
  flowers <- crosstalk::SharedData$new(iris, group = "flowers")
  without <- plotly_map(keep_data = FALSE)
  expect_snapshot(error = TRUE, {
    som_plotly(map, type = "selection")
    som_plotly(map, type = "selection", link = flowers, values = 1:3)
    som_plotly(without, type = "selection", link = flowers)
  })
  expect_snapshot({
    figure <- som_plotly(map,
      type = "selection", link = flowers, borders = rep(1, 35)
    )
  })
  ## the training variables of maps of vector data only
  relational <- fit(som_model(som_grid(3, 3)), stats::dist(iris[1:20, 1:4]))
  few <- crosstalk::SharedData$new(iris[1:20, ], group = "few")
  expect_error(
    som_plotly(relational, type = "selection", link = few),
    class = "yasomi_error_unsupported"
  )
  figure <- som_plotly(relational,
    type = "selection", link = few, values = iris$Species[1:20]
  )
  expect_s3_class(figure, "plotly")
})
