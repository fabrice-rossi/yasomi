\name{somgrid}
\alias{somgrid}
\alias{print.som_grid}
\alias{summary.som_grid}
\title{Create a prior structure for a self-organising map}
\description{Create a prior structure (a.k.a., a grid) for a
  self-organising map.  In essence this is simple a list of points in two
  dimensions. 
}
\usage{
somgrid(xdim, ydim, topo = c("rectangular", "hexagonal"),with.dist = TRUE)
\method{print}{som_grid}(x, \dots)
\method{summary}{som_grid}(object, \dots)
}
\arguments{
  \item{xdim}{the horizontal dimension of the grid}
  \item{ydim}{the vertical dimension of the grid}
  \item{topo}{the topology of the grid}
  \item{with.dist}{logical. If \code{TRUE} the result object will
    contain a \code{dist} component (see below for details)}
  \item{x,object}{an object of class \code{"som_grid"}}
  \item{\dots}{not used}
}
\value{
  \code{somgrid} returns an object of class \code{"som_grid"}, a list
  with components:
  \item{pts}{a two-column matrix giving locations for the points of the
    prior structure}
  \item{dist}{if called with \code{with.dist=TRUE}, a matrix containing
    the distances between all pairs of points in the grid}
  \item{diam}{the diameter of the grid, i.e., the largest distance
    between to points in the grid}
  \item{size}{the number of points of the prior structure, i.e. \code{xdim}\code{ydim}}
  \item{xdim,ydim,topo}{as in the arguments to \code{somgrid}}

}
\author{Fabrice Rossi}
\note{
  A short description of the prior structure can be obtained via the
  \code{print} or the \code{summary} methods. The
  \code{\link{plot.som_grid}} method provides graphical representation. 
  }
\seealso{ \code{\link{plot.som_grid}} for graphical representation.}
\examples{
# display a rectangular grid
plot(somgrid(10,7))

# and a hexagonal one
plot(somgrid(9,11,topo="hexa"))
}
\keyword{cluster}

