opar <- par(ask = dev.interactive(orNone = TRUE))

data <- scale(iris[1:4])

# building the grid

sg <- som_grid(xdim = 15, ydim = 15, topology = "hexagonal")

# training the SOM

somT <- som_tune(som_model(sg, steps = 30), data,
                 max_radius = seq(2, sg$diam, length.out = 20),
                 criterion = kaski_lagus_error, verbose = TRUE)

# and displaying the results

plot(somT)

som <- somT$best

plot(som)

code <- colorCode(data,50)
pairs(data,bg=rainbow(50)[code],pch=21)

plot(som)

plot(som,mapToUnit(som, iris[[5]]), mode = "data", type = "barplot")

spar <- par(mfrow=c(2,2))
for(i in 1:ncol(data)) {
  componentPlane(som,i)
}
par(spar)

hitMap(som,col="blue")

umatrix(som)

pdist <- prototype_distances(som)

pgrid <- distance.grid(pdist)

filled.contour(pgrid)

par(opar)
