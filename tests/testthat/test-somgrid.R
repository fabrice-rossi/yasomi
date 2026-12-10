test_that("som_grid() creates grids of the requested sizes", {
  withr::local_seed(20)
  xd <- ceiling(stats::runif(50, min = 0.1, max = 30))
  yd <- ceiling(stats::runif(50, min = 0.1, max = 30))
  for (i in seq_along(xd)) {
    for (topology in c("rectangular", "hexagonal")) {
      sg <- som_grid(xd[i], yd[i], topology = topology)
      expect_s3_class(sg, "som_grid")
      # a grid with xdim = 1 is transposed
      if (xd[i] == 1) {
        expect_equal(c(sg$xdim, sg$ydim), c(yd[i], xd[i]))
      } else {
        expect_equal(c(sg$xdim, sg$ydim), c(xd[i], yd[i]))
      }
      expect_equal(sg$size, xd[i] * yd[i])
      expect_equal(dim(sg$pts), c(xd[i] * yd[i], 2))
      expect_equal(dim(sg$dist), c(sg$size, sg$size))
    }
  }
})

test_that("som_grid() places the units on a regular lattice", {
  rect <- som_grid(3, 2, topology = "rectangular")
  expect_equal(unname(rect$pts), cbind(rep(1:3, 2), rep(2:1, each = 3)))
  expect_equal(rect$diam, sqrt(3^2 + 2^2))
  expect_equal(unname(rect$dist), as.matrix(stats::dist(rect$pts)),
    ignore_attr = TRUE
  )
  hex <- som_grid(3, 3, topology = "hexagonal")
  # every other row is shifted by half a unit, rows are sqrt(3) / 2 apart
  expect_equal(unname(hex$pts[, 1]), c(1:3, 1:3 + 0.5, 1:3))
  expect_equal(unname(hex$pts[, 2]), rep(1 + c(2, 1, 0) * sqrt(3) / 2,
    each = 3
  ))
  # each inner unit has six neighbours at distance 1
  expect_equal(sum(abs(hex$dist[5, ] - 1) < 1e-12), 6)
  expect_equal(hex$diam, sqrt(sum((hex$pts[1, ] - hex$pts[9, ])^2)))
})

test_that("som_grid() checks its arguments", {
  expect_snapshot(error = TRUE, {
    som_grid(0, 3)
    som_grid(2.5, 3)
    som_grid(3, 3, topology = "triangular")
  })
})

test_that("print() and summary() describe the grid", {
  sg <- som_grid(5, 4, topology = "hexagonal")
  expect_snapshot(print(sg))
  expect_snapshot(summary(sg))
  expect_output(expect_invisible(print(sg)))
})

test_that("plot() keeps the aspect ratio of the cells (#45)", {
  # user units per inch along each axis
  units_per_inch <- function() {
    usr <- graphics::par("usr")
    pin <- graphics::par("pin")
    c((usr[2] - usr[1]) / pin[1], (usr[4] - usr[3]) / pin[2])
  }
  withr::local_pdf(NULL, width = 7, height = 3)
  # plot() restores the margins on exit: start with those it uses without a
  # title, so that the plot region stays the one used for drawing
  withr::local_par(mar = rep(0.5, 4))
  for (topology in c("hexagonal", "rectangular")) {
    sg <- som_grid(6, 6, topology = topology)
    plot(sg)
    ratio <- units_per_inch()
    expect_equal(ratio[1], ratio[2])
    plot(sg, asp = 2)
    ratio <- units_per_inch()
    expect_equal(ratio[2] / ratio[1], 1 / 2)
  }
})
