library(ggplot2)
oask <- devAskNewPage(dev.interactive(orNone = TRUE))

# preparing the data
set.seed(42)
X <- cbind(rnorm(200,mean=2,sd=0.35),rnorm(200,mean=-1,sd=0.35))
Y <- cbind(runif(200,min=-1.5,max=-0.75),runif(200,min=0,max=0.5))
Z <- cbind(rnorm(200,sd=0.15),rnorm(200,sd=0.5))
M <- matrix(c(sin(pi/4),cos(pi/4),-cos(pi/4),sin(pi/4)),ncol=2)
data <- rbind(X,Y,Z%*%M+c(rep(0.25,200),rep(-0.5,200)))
data <- scale(data)

# building the grid
sg <- som_grid(xdim = 15, ydim = 15, topology = "rectangular")

# training the SOM

somT <- som_tune(som_model(sg, steps = 30), data,
                 max_radius = seq(2, sg$diam, length.out = 20),
                 criterion = kaski_lagus_error, verbose = TRUE)

# and displaying the results

autoplot(somT)

som <- somT$best

plot(som$trace$error, type = "l")

# the map in the data space
autoplot(som, type = "projection")

code <- colour_code(data,50)
plot(data,col=rainbow(50)[code],pch=20)

autoplot(som, type = "components")

# the hit map
autoplot(som)

autoplot(som, type = "u_matrix")

devAskNewPage(oask)
