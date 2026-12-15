## Helpers of the tests of the plotly displays (test-plotly.R and
## test-plotly-explain.R).

## a map of iris with named observations, and some empty units
plotly_map <- function(..., keep_data = TRUE) {
  X <- scale(iris[1:4])
  rownames(X) <- paste0("flower ", seq_len(nrow(X)), "&")
  fit(som_model(som_grid(7, 5, topology = "hexagonal"), ...), X,
    keep_data = keep_data
  )
}

## the built figure, without warning, and without the marks of plotly R
plotly_built <- function(figure) {
  expect_s3_class(figure, "plotly")
  expect_no_warning(built <- plotly::plotly_build(figure))
  plain <- function(x) {
    if (is.list(x)) {
      x[] <- lapply(x, plain)
    }
    attr(x, "apiSrc") <- NULL
    if (inherits(x, "AsIs")) {
      class(x) <- setdiff(class(x), "AsIs")
    }
    x
  }
  plain(built$x)
}
