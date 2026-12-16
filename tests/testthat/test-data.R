test_that("the codebook of the départements describes their columns", {
  expect_identical(departements_variables$variable, names(departements))
  expect_identical(nrow(departements), 96L)
  expect_identical(anyDuplicated(departements$code), 0L)
  expect_identical(nlevels(departements_variables$group), 13L)
  expect_false(anyNA(departements))
  ## numerical columns except the identification
  numerical <- departements_variables$group != "identification"
  expect_true(all(vapply(departements[numerical], is.numeric, logical(1))))
})

test_that("the votes of the départements add up", {
  election <- departements_variables$variable[
    departements_variables$group == "election"
  ]
  candidates <- setdiff(
    election, c("registered", "abstentions", "blank", "invalid")
  )
  expect_length(candidates, 12)
  votes <- rowSums(departements[c(
    "abstentions", "blank", "invalid", candidates
  )])
  expect_identical(votes, departements$registered)
})

test_that("the shares of the partitions of the départements sum to 100", {
  partitions <- list(
    c(
      "age_0_14", "age_15_24", "age_25_39", "age_40_54", "age_55_64",
      "age_65_79", "age_80"
    ),
    c(
      "no_diploma", "lower_secondary", "vocational", "baccalaureate",
      "higher_2", "higher_3_4", "higher_5"
    ),
    c(
      "farmers", "craftsmen", "executives", "intermediate", "employees",
      "workers"
    ),
    grep("^jobs_", names(departements), value = TRUE)
  )
  for (columns in partitions) {
    ## the indicators are rounded to four significant digits
    expect_equal(rowSums(departements[columns]), rep(100, 96),
      tolerance = 1e-3
    )
  }
})

test_that("the pairs of neighbouring départements are valid", {
  pairs <- departements_adjacency
  expect_true(all(pairs$from %in% departements$code))
  expect_true(all(pairs$to %in% departements$code))
  expect_true(all(
    match(pairs$from, departements$code) < match(pairs$to, departements$code)
  ))
  expect_identical(anyDuplicated(pairs[c("from", "to")]), 0L)
  sea <- pairs$link == "sea"
  expect_identical(sum(sea), 5L)
  expect_true(all(pairs$from[sea] %in% c("06", "13", "2A", "2B")))
  expect_true(all(pairs$passengers[sea] > 0))
  expect_true(all(is.na(pairs$passengers[!sea])))
  ## the graph is connected
  graph <- matrix(0, 96, 96, dimnames = list(departements$code, NULL))
  colnames(graph) <- departements$code
  graph[cbind(pairs$from, pairs$to)] <- 1
  graph <- graph + t(graph)
  reached <- 1
  repeat {
    more <- union(reached, which(colSums(graph[reached, , drop = FALSE]) > 0))
    if (length(more) == length(reached)) break
    reached <- more
  }
  expect_length(reached, 96)
})
