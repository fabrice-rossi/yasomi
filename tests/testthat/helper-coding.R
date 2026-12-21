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
