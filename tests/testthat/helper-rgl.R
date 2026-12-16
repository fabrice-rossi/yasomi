## the null device of rgl, and the devices opened by the test closed at its
## end
local_rgl <- function(env = parent.frame()) {
  withr::local_options(rgl.useNULL = TRUE, .local_envir = env)
  before <- rgl::rgl.dev.list()
  withr::defer(
    for (device in setdiff(rgl::rgl.dev.list(), before)) {
      rgl::close3d(device)
    },
    envir = env
  )
}

## the faces of a mesh, a list of vectors of vertex indices
mesh_faces <- function(mesh) {
  faces <- function(m) {
    if (!is.null(m)) lapply(seq_len(ncol(m)), function(k) m[, k])
  }
  c(faces(mesh$it), faces(mesh$ib))
}

## whether each edge of a mesh is shared by two faces in opposite directions
is_closed <- function(mesh) {
  edges <- do.call(rbind, lapply(mesh_faces(mesh), function(face) {
    cbind(face, c(face[-1], face[1]))
  }))
  forward <- paste(edges[, 1], edges[, 2])
  !anyDuplicated(forward) && setequal(forward, paste(edges[, 2], edges[, 1]))
}

## the signed volume enclosed by a mesh, positive when its faces are turned
## outwards
mesh_volume <- function(mesh) {
  v <- t(mesh$vb[1:3, ])
  sum(vapply(mesh_faces(mesh), function(face) {
    sum(vapply(seq(2, length(face) - 1), function(k) {
      det(v[face[c(1, k, k + 1)], ])
    }, numeric(1)))
  }, numeric(1))) / 6
}

## rgl stores the coordinates in single precision
rgl_eps <- 1e-6

## the red, green and blue components of colours, between 0 and 1
rgb_of <- function(colours) unname(t(grDevices::col2rgb(colours))) / 255
