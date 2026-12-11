library(ggplot2)
oask <- devAskNewPage(dev.interactive(orNone = TRUE))

data <- scale(iris[1:4])

# building the grid

sg <- som_grid(xdim = 15, ydim = 15, topology = "hexagonal")

# training the SOM

somT <- som_tune(som_model(sg, steps = 30), data,
                 max_radius = seq(2, sg$diam, length.out = 20),
                 criterion = kaski_lagus_error, verbose = TRUE)

# and displaying the results

autoplot(somT)

som <- somT$best

# the hit map
autoplot(som)

code <- colour_code(data, 50)
pairs(data, bg = rainbow(50)[code], pch = 21)

autoplot(som, type = "prototypes")

autoplot(som, type = "data", values = iris$Species)

autoplot(som, type = "components")

autoplot(som, type = "u_matrix")

autoplot(som, type = "u_matrix", form = "smooth")

autoplot(som, type = "projection")

devAskNewPage(oask)
