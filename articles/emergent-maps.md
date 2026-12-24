# Emergent maps, UMAP, t-SNE and PCA

An emergent self-organising map has about as many units as observations,
or more (see
[`vignette("large-maps", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/large-maps.md)):
most of its units hold one observation or none, and the map becomes a
projection of the data onto its grid, as those of t-SNE (van der Maaten
and Hinton, 2008) and UMAP (McInnes, Healy and Melville, 2018), two of
the most used nonlinear projections. Its u-matrix draws the groups of
the data as valleys, separated by ridges of empty units.

This article compares a torus of 4000 units with UMAP, t-SNE and the
principal component analysis (PCA), on two data sets of about 5000
images: what their displays show, how well they preserve the
neighbourhoods of the observations, how well their groups match the
classes of the data, and how long they take; a last section starts the
map from the layout of UMAP. UMAP and t-SNE are computed by the uwot and
Rtsne packages.

``` r

library(yasomi)
library(ggplot2)
```

## The data

### Handwritten digits

The data on the optical recognition of handwritten digits (Alpaydin and
Kaynak, 1998) hold 5620 digits written by 43 people, scanned as bitmaps
of 32 by 32 pixels, then reduced to 8 by 8 counts of the black pixels of
blocks of 4 by 4 pixels, from 0 to 16. Their 1797 test digits,
distributed by scikit-learn, are a common benchmark of projections, used
for instance by McInnes, Healy and Melville (2018). They come from the
UCI machine learning repository (licence CC BY 4.0): the chunk below
reads them from a copy saved beside this article, and downloads them
when there is none.

``` r

optdigits_file <- "optdigits.rds"
if (!file.exists(optdigits_file)) {
  uci <- "https://archive.ics.uci.edu/ml/machine-learning-databases/optdigits/"
  parts <- lapply(paste0(uci, c("optdigits.tra", "optdigits.tes")),
    utils::read.csv,
    header = FALSE
  )
  digits <- do.call(rbind, parts)
  pixels <- as.matrix(digits[, 1:64])
  colnames(pixels) <- paste0("r", rep(1:8, each = 8), "c", rep(1:8, 8))
  saveRDS(
    list(pixels = pixels, digit = factor(digits[[65]], levels = 0:9)),
    optdigits_file,
    compress = "xz"
  )
}
optdigits <- readRDS(optdigits_file)
dim(optdigits$pixels)
#> [1] 5620   64
table(optdigits$digit)
#> 
#>   0   1   2   3   4   5   6   7   8   9 
#> 554 571 557 572 568 558 558 566 554 562
```

### Clothes

Fashion-MNIST (Xiao, Rasul and Vollgraf, 2017) replaces the handwritten
digits of MNIST by pictures of the articles of Zalando: 70000 images of
28 by 28 pixels in grey levels, of ten kinds of clothes, shoes and bags.
We keep the first 5000 of its 10000 test images (licence MIT), about 500
of each kind, saved beside this article in the same way.

``` r

fashion_file <- "fashion-mnist.rds"
if (!file.exists(fashion_file)) {
  github <- paste0(
    "https://github.com/zalandoresearch/fashion-mnist/",
    "raw/master/data/fashion/"
  )
  ## the values of a file of the IDX format, after its dimensions
  read_idx <- function(file, dimensions) {
    path <- tempfile(fileext = ".gz")
    utils::download.file(paste0(github, file), path, mode = "wb", quiet = TRUE)
    connection <- gzfile(path, "rb")
    on.exit(close(connection))
    header <- readBin(connection, "integer",
      n = dimensions + 1, size = 4, endian = "big"
    )
    readBin(connection, "integer",
      n = prod(header[-1]), size = 1, signed = FALSE
    )
  }
  n <- 5000
  images <- read_idx("t10k-images-idx3-ubyte.gz", 3)
  labels <- read_idx("t10k-labels-idx1-ubyte.gz", 1)
  kinds <- c(
    "T-shirt/top", "Trouser", "Pullover", "Dress", "Coat", "Sandal",
    "Shirt", "Sneaker", "Bag", "Ankle boot"
  )
  saveRDS(
    list(
      pixels = matrix(images, ncol = 28 * 28, byrow = TRUE)[seq_len(n), ],
      kind = factor(kinds[labels[seq_len(n)] + 1], levels = kinds)
    ),
    fashion_file,
    compress = "xz"
  )
}
fashion <- readRDS(fashion_file)
dim(fashion$pixels)
#> [1] 5000  784
table(fashion$kind)
#> 
#> T-shirt/top     Trouser    Pullover       Dress        Coat      Sandal 
#>         507         481         521         500         521         485 
#>       Shirt     Sneaker         Bag  Ankle boot 
#>         482         500         526         477
```

As is usual before t-SNE, we reduce the 784 pixels, scaled to \\\[0,
1\]\\, to their first 50 principal components; all the methods work on
them, and the rotation of the PCA turns the prototypes of the map back
into images.

``` r

fashion_pca <- prcomp(fashion$pixels / 255, rank. = 50)
## the share of the variance kept
summary(fashion_pca)$importance[3, 50]
#> [1] 0.86392
```

## Four projections

The map is a hexagonal torus of 80 by 50 units, as the emergent maps of
Ultsch and Mörchen (2005), with a final radius of 1, the choice of
[`vignette("large-maps", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/large-maps.md),
and its displays are shifted along its highest ridges by
[`with_shift()`](https://fabrice-rossi.github.io/yasomi/reference/with_shift.md).
UMAP and t-SNE keep the defaults of uwot and Rtsne (15 neighbours for
UMAP, a perplexity of 30 for t-SNE), except the reduction of Rtsne to 50
principal components, so that all the methods see the same data. The
map, UMAP and t-SNE run on four threads; PCA keeps the first two
principal components.

``` r

options(yasomi.threads = 4)
torus <- som_grid(80, 50, topology = "hexagonal", wrap = "both")
## the map and the three projections of x, with their computing times in
## seconds
project <- function(x) {
  set.seed(1)
  times <- c(
    SOM = system.time(
      map <- fit(som_model(torus, min_radius = 1), x)
    )[["elapsed"]],
    UMAP = system.time(
      umap <- uwot::umap(x, n_threads = 4)
    )[["elapsed"]],
    `t-SNE` = system.time(
      tsne <- Rtsne::Rtsne(x, pca = FALSE, num_threads = 4)$Y
    )[["elapsed"]],
    PCA = system.time(
      pca <- stats::prcomp(x, rank. = 2)$x
    )[["elapsed"]]
  )
  list(
    map = with_shift(map),
    coordinates = list(UMAP = umap, `t-SNE` = tsne, PCA = pca),
    times = times
  )
}
digits <- project(optdigits$pixels)
clothes <- project(fashion_pca$x)
```

Two functions draw the results: the three projections side by side, and
the u-matrix of the map, over which `values` draws the observations
around the centres of their units, its cells in grey levels from light
(the closest neighbouring prototypes) to dark (the most distant), with,
optionally, the borders of groups of units (`borders`).

``` r

draw_projections <- function(coordinates, label) {
  points <- do.call(rbind, lapply(names(coordinates), function(method) {
    data.frame(
      method = method, x = coordinates[[method]][, 1],
      y = coordinates[[method]][, 2], label = label
    )
  }))
  points$method <- factor(points$method, names(coordinates))
  ggplot(points, aes(.data$x, .data$y, colour = .data$label)) +
    geom_point(size = 0.3) +
    facet_wrap(vars(.data$method), nrow = 1, scales = "free") +
    guides(colour = guide_legend(NULL, override.aes = list(size = 2))) +
    theme_void() +
    theme(
      aspect.ratio = 1, legend.position = "bottom",
      strip.text = element_text(margin = margin(4, 4, 4, 4))
    )
}
## groups: the group of each unit, whose borders are drawn
draw_map <- function(map, label, groups = NULL) {
  autoplot(map, type = "u_matrix", values = label, borders = groups) +
    labs(colour = NULL)
}
```

## What the displays show

### Digits

UMAP gathers each digit into a tight group, the groups far apart from
each other; t-SNE separates the digits too, into wider groups closer to
each other, with a few small groups of a single digit apart. In both,
the distances between the groups mean little. PCA, a linear projection,
separates the 0s, 4s and 6s from the others, which overlap.

``` r

draw_projections(digits$coordinates, optdigits$digit)
```

![Three scatter plots of the 5620 digits, coloured by digit. UMAP: ten
small, dense groups, one per digit, far apart, some with a tail or a
small satellite group. t-SNE: ten larger groups of points, closer to
each other and filling the plot, with a few small groups apart. PCA: a
single round cloud in which the 6s, the 0s and the 4s occupy three
sides, while the other digits overlap in the
middle.](emergent-maps_files/figure-html/digits-projections-1.png)

The map lays each digit in a region of its own, a light valley of close
prototypes, and dark ridges of distant prototypes separate most of the
regions: the u-matrix shows the groups without their labels. As the map
is a torus, a region cut by an edge of the display continues on the
opposite edge, such as the 0s on the left and right edges or the 7s on
the top and bottom ones. A few digits have a second, small region, such
as the 9s between the 7s, the 1s and the 8s.

``` r

draw_map(digits$map, optdigits$digit)
```

![The u-matrix of the torus of 80 by 50 units fitted on the digits, in
grey levels from light to dark, with the digits as coloured points
around the centres of their units. The map is divided into about ten
light regions of points of a single colour, separated by dark grey
lines: the 0s at the top left, continued on the right edge, the 4s next
to them, the 7s at the top, continued at the bottom, the 5s and the 2s
at the top right, the 9s and the 3s on the right, the 6s at the bottom
left, the 1s and the 8s at the bottom in the middle, and the 2s again at
the bottom right.](emergent-maps_files/figure-html/digits-map-1.png)

UMAP and t-SNE place the observations; the map also has prototypes,
which here are images.
[`prototype_images()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_images.md)
gives them, and
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
draws them at their units: they show what the map has learnt: the shapes
of each digit, and the passages from one to another. The 1s, for
instance, go from thick and upright in the middle of the bottom half to
thin and slanted on its right edge, next to the 2s.

``` r

digit_images <- prototype_images(digits$map, 8)
autoplot(digit_images, range = c(0, 16))
```

![The 4000 prototypes of the map, drawn as small images of digits at the
positions of their units. Large areas of the same digit, corresponding
to the regions of the u-matrix, follow each other: 0, 6, 4, 7, 5, 2
along the top, 9 and 3 on the right, 6, 1, 8, 3 and 2 at the bottom, the
digits changing gradually from one area to the
next.](emergent-maps_files/figure-html/digits-images-1.png)

The top left quarter of the map shows how the digits change: the 0s,
round or narrow; the 6s, whose loop shrinks at the top of the map, where
they turn into 1s; the 4s, which close their top and become 9s, then 9s
whose loop opens into 7s.

``` r

autoplot(digit_images, columns = 1:40, rows = 1:25, range = c(0, 16))
```

![The prototypes of the units of the top left quarter of the map, 40 by
25 units, as images of digits. On the left, columns of 0s; at the top,
6s followed by thick vertical strokes and 7s; in the middle, 4s, whose
top closes progressively into 9s towards the right, then 9s turning into
7s at the right edge; at the bottom right,
1s.](emergent-maps_files/figure-html/digits-window-1.png)

### Clothes

UMAP separates the trousers and the bags, and groups the shoes, the
sneakers and sandals next to the ankle boots. The five kinds of tops
form one large group: T-shirts, pullovers, coats, shirts and dresses, of
which only the dresses and the T-shirts gather into parts of their own.
t-SNE draws the same structure, its large group of tops mixing the
pullovers, the coats and the shirts. PCA separates the shoes from the
clothes, and the trousers at the bottom.

``` r

draw_projections(clothes$coordinates, fashion$kind)
```

![Three scatter plots of the 5000 images, coloured by kind. UMAP: a
compact group of trousers apart, an elongated group of bags, a group of
shoes mixing sandals, sneakers and ankle boots, and a large group of
tops in which T-shirts, pullovers, coats, shirts and dresses mix, the
dresses and T-shirts forming parts of it. t-SNE: the trousers and the
bags apart, the shoes in groups at the bottom right, and a large mixed
group of tops at the top. PCA: a round cloud, the sneakers and sandals
along its left edge, the ankle boots and bags at the top, the trousers
at the bottom, and the tops mixed on the
right.](emergent-maps_files/figure-html/clothes-projections-1.png)

On the map, dark ridges enclose the trousers and separate the shoes from
the clothes; the ankle boots, the sneakers, the sandals and the bags
take light regions on the left of the map, the trousers and the dresses
the middle. On the right, the tops take a large region whose ridges are
faint: the T-shirts have regions of their own, at the top and the
bottom, but the pullovers, the coats and the shirts mix, as in UMAP and
t-SNE.

``` r

draw_map(clothes$map, fashion$kind)
```

![The u-matrix of the torus of 80 by 50 units fitted on the clothes, in
grey levels from light to dark, with the images as coloured points
around the centres of their units. On the left, the ankle boots at the
top, the sneakers in a very light region in the middle, the sandals
around them and the bags at the bottom; a dark ridge runs from top to
bottom between them and the middle of the map, where the trousers lie in
a light region enclosed by dark lines, and the dresses above them. The
right half is light grey with faint ridges: T-shirts at the top right
and at the bottom, pullovers, coats and shirts mixed in
between.](emergent-maps_files/figure-html/clothes-map-1.png)

The prototypes are turned back into images by the rotation of the PCA.
They draw a catalogue of the clothes: the shoes, the bags, with handles
or without, the trousers, the dresses, the short-sleeved and
long-sleeved tops, each kind changing gradually.

``` r

clothes_images <- prototype_images(clothes$map, 28, rebuild = function(p) {
  sweep(p %*% t(fashion_pca$rotation), 2, fashion_pca$center, "+")
})
autoplot(clothes_images, range = c(0, 1))
```

![The 4000 prototypes of the map fitted on the clothes, drawn as small
grey images at the positions of their units: ankle boots, bags and
sandals at the top left, sneakers below them, bags at the bottom left,
trousers and dresses in the middle, T-shirts at the top right,
long-sleeved tops on the right and at the bottom
right.](emergent-maps_files/figure-html/clothes-images-1.png)

In the top left quarter, the ankle boots lose their shafts and turn into
sneakers, and the shoes open into sandals.

``` r

autoplot(clothes_images, columns = 1:40, rows = 1:25, range = c(0, 1))
```

![The prototypes of the units of the top left quarter of the map fitted
on the clothes, 40 by 25 units: ankle boots at the top left, a few bags
at the top, sandals at the top right, sneakers filling the lower part,
dresses and trousers on the right edge and pullovers on the lower left
edge. From left to right, the ankle boots become lower and turn into
sneakers, and the sneakers into sandals, the open shapes of the sandals
appearing
gradually.](emergent-maps_files/figure-html/clothes-window-1.png)

### Gradient fields and densities

The gradient field of Pölzlbauer, Dittenbach and Rauber (2006) gives
each unit a vector that points towards the units whose prototypes are
the closest to its own, in a Gaussian neighbourhood whose standard
deviation is by default one sixth of the shorter side of the map, about
8 units here. Turned by a right angle, the vectors draw borderlines,
longest where the prototypes change fastest (see
[`vignette("large-maps", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/large-maps.md)):
averaged over many units, they show the map at a coarser scale than the
u-matrix. On the digits, they line up along the ridges, and draw arcs
around the middle of the regions, most clearly those of the 0s and the
6s.

``` r

autoplot(digits$map, type = "gradient", form = "borderlines")
```

![The borderlines of the gradient field of the map fitted on the digits:
orange segments on the cells of the units, over the u-matrix in light
grey levels. Along the ridges, long segments line up with them; inside
the regions, the segments draw arcs around their middle, most clearly in
the region of the 0s at the top left, continued on the right edge, and
in that of the 6s at the bottom
left.](emergent-maps_files/figure-html/digits-gradient-1.png)

On the clothes, the longest borderlines lie along the few ridges:
between the shoes and the trousers, below the trousers, and between the
bags and the sandals. On the right, where the u-matrix is almost flat,
they draw arcs around the coats and the pullovers, mixed with shirts:
the gradient field shows as one region a part of the map that the
u-matrix leaves flat.

``` r

autoplot(clothes$map, type = "gradient", form = "borderlines")
```

![The borderlines of the gradient field of the map fitted on the
clothes, over its u-matrix in light grey levels. Long orange segments
run along a diagonal ridge in the middle of the map, from its top edge
down to the middle, along a horizontal line below it, and along a
diagonal at the bottom left; on the right half, the segments draw large
arcs around a point in the middle of the right
half.](emergent-maps_files/figure-html/clothes-gradient-1.png)

Ultsch’s displays combine the density of the data with the distances,
but the density does not help on the digits. The P-matrix of Ultsch
(2003) (`type = "p_matrix"`) counts the observations within the Pareto
radius of each prototype, the 18th percentile of the distances between
observations. In 64 dimensions, these distances concentrate: the radius
is larger than the mean distance of the digits to the centre of the
data, and a sphere holds about a quarter of the digits. The P-matrix
then measures how close a prototype is to the centre of the data, rather
than the density of its group: it is highest on the 8s and the 3s, the
digits closest to the centre, lowest on the 4s and the 7s, the farthest,
and higher on the empty units of the ridges, between two groups, than on
the others.

``` r

density <- p_matrix(digits$map)
centre <- colMeans(optdigits$pixels)
## the Pareto radius, the mean distance of the digits to their centre, the
## mean share of the digits within the radius of a prototype
c(
  radius = attr(density, "radius"),
  distance = mean(sqrt(rowSums(sweep(optdigits$pixels, 2, centre)^2))),
  share = mean(density$density) / nrow(optdigits$pixels)
)
#>     radius   distance      share 
#> 41.5331193 34.4812319  0.2689927
## the mean density at the units of the digits, and their mean distance to
## the centre, by digit
round(rbind(
  density = tapply(density$density[digits$map$unit], optdigits$digit, mean),
  distance = tapply(
    sqrt(rowSums(sweep(optdigits$pixels, 2, centre)^2)), optdigits$digit,
    mean
  )
), 1)
#>               0      1      2      3     4      5      6     7      8      9
#> density  1403.4 1089.8 1202.5 1932.4 873.6 1633.3 1149.5 973.7 2302.2 1762.1
#> distance   33.1   35.9   35.5   32.4  37.8   33.1   35.6  37.4   30.2   33.8
## the correlation of the density with the distance of the prototype to the
## centre, and the mean density of the empty and occupied units
cor(
  density$density, sqrt(rowSums(sweep(digits$map$prototypes, 2, centre)^2))
)
#> [1] -0.9613014
hits <- tabulate(digits$map$unit, nrow(digits$map$prototypes))
tapply(density$density, ifelse(hits == 0, "empty", "occupied"), mean)
#>    empty occupied 
#> 1668.844 1460.205
autoplot(digits$map, type = "p_matrix")
```

![The P-matrix of the map fitted on the digits, coloured from dark
purple (about 250 digits within the radius) to yellow (about 3750). The
density is highest where the 8s and the 3s lie, in the middle of the map
and below it, and on a few ridges, such as the one between the 5s and
the 2s at the top right and one on the left edge, between the 0s and the
6s; it is lowest in the regions of the 4s, of the 7s and of the
2s.](emergent-maps_files/figure-html/digits-density-1.png)

The U\*-matrix (`type = "u_star_matrix"`) scales the distances of the
u-matrix down where the P-matrix is high: it inherits this bias. With
their default smoothing, the smoothed data histograms
(`type = "smoothed_hits"`) mostly show the empty units of the ridges, as
on the large maps of
[`vignette("large-maps", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/large-maps.md).

## Preserving the neighbourhoods

The co-ranking matrix of Lee and Verleysen (2009) compares, for each
pair of observations, the rank of the second among the neighbours of the
first in the data and in the projection. \\Q\_{NX}(K)\\ is the mean
share of the \\K\\ nearest neighbours of an observation in the data that
are also among its \\K\\ nearest in the projection; \\R\_{NX}(K)\\
rescales it so that a random projection gets 0 and a perfect one 1, and
the area under \\R\_{NX}\\ against \\\log K\\ (Lee and Verleysen, 2010)
summarises it, weighting the small neighbourhoods more. The
trustworthiness and the continuity of Venna and Kaski (2001), for the
\\K = 10\\ nearest neighbours, penalise the observations that the
projection brings among the neighbours of an observation although they
are far from it in the data, and those it moves away although they are
close.

[`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md)
and
[`trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/trustworthiness.md)
compute them for a map, each observation being placed at its unit: the
observations of a unit are at the same distance from each other, their
ties are broken at random and the measures are their expected values
(see
[`vignette("quality", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/quality.md)).
They measure any other projection in the same way, from the coordinates
of the observations and the data.

``` r

## the curve R_NX(K), its area and the trustworthiness and continuity for
## K = 10 of a map, measure_quality(map), or of the coordinates of a
## projection of the data x, measure_quality(coordinates, x)
measure_quality <- function(..., k = 10) {
  ranks <- co_ranking(...)
  neighbours <- trustworthiness(..., k = k)
  list(
    curves = tidy(ranks)[c("k", "r_nx")], area = glance(ranks)$auc,
    trustworthiness = neighbours$trustworthiness,
    continuity = neighbours$continuity
  )
}
compare <- function(projections, x) {
  c(
    list(SOM = measure_quality(projections$map)),
    lapply(projections$coordinates, measure_quality, x)
  )
}
summarise_quality <- function(quality) {
  t(sapply(quality, function(q) {
    c(
      area = q$area, trustworthiness = q$trustworthiness,
      continuity = q$continuity
    )
  }))
}
```

``` r

quality <- list(
  digits = compare(digits, optdigits$pixels),
  clothes = compare(clothes, fashion_pca$x)
)
lapply(quality, function(q) round(summarise_quality(q), 3))
#> $digits
#>        area trustworthiness continuity
#> SOM   0.390           0.994      0.973
#> UMAP  0.364           0.988      0.988
#> t-SNE 0.453           0.995      0.988
#> PCA   0.202           0.813      0.958
#> 
#> $clothes
#>        area trustworthiness continuity
#> SOM   0.435           0.993      0.975
#> UMAP  0.425           0.989      0.986
#> t-SNE 0.511           0.994      0.987
#> PCA   0.320           0.924      0.979
```

``` r

curves <- do.call(rbind, lapply(names(quality), function(data) {
  do.call(rbind, lapply(names(quality[[data]]), function(method) {
    data.frame(data = data, method = method, quality[[data]][[method]]$curves)
  }))
}))
curves$data <- factor(curves$data, names(quality))
curves$method <- factor(curves$method, names(quality$digits))
ggplot(curves, aes(.data$k, .data$r_nx, colour = .data$method)) +
  geom_line(na.rm = TRUE) +
  facet_wrap(vars(.data$data)) +
  scale_x_log10() +
  labs(x = "K", y = expression(R[NX](K)), colour = NULL)
```

![R_NX against K on a logarithmic scale, from 1 to about 5000, for the
four methods, in two panels, digits and clothes. In both, t-SNE is the
highest for K up to about 50, starting at about 0.4; the map comes next,
above UMAP, both starting below 0.2. UMAP and t-SNE peak at about 0.6
for a few hundred neighbours, above the map, at about 0.55. Beyond about
1000 neighbours, the map is above UMAP and t-SNE on the digits. PCA
starts near 0 and rises with K, until it is the highest for the largest
neighbourhoods, at about 0.8 on the clothes and 0.5 on the digits. All
the curves fall to 0 at the largest
K.](emergent-maps_files/figure-html/measures-plot-1.png)

On both data sets, t-SNE preserves the small neighbourhoods best, and
has the largest area. The map comes second for neighbourhoods of up to
about 50 observations, before UMAP, and is as trustworthy as t-SNE: the
observations it places close together are close in the data. But it is
less continuous than UMAP and t-SNE: it separates more of the
observations that are close in the data, which a grid folded into the
data cannot avoid. UMAP and t-SNE preserve better the neighbourhoods of
a few hundred observations, the size of a group; the map preserves
better the largest neighbourhoods of the digits, those of several
groups, as its regions are laid next to each other on the grid. PCA
preserves only the largest neighbourhoods, the global shape of the data.

## Super-clusters

The u-matrix shows the groups to the eye;
[`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)
turns them into groups of units, by a hierarchical clustering of the
prototypes. Its default, Ward’s criterion, groups the prototypes as
k-means groups observations, into compact groups. Single linkage
restricted to neighbouring units (`contiguous = TRUE`) grows its groups
along the valleys, and merges last the empty units of the ridges, whose
prototypes are far from all the others: as in
[`vignette("large-maps", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/large-maps.md),
its tree must be cut into many groups before the valleys separate. We
keep as valleys the groups that hold at least 1% of the observations,
gather the other units as the ridges, and cut the tree into the smallest
number of groups that gives ten valleys, or the most valleys.

``` r

## the valley of each unit, 0 for the ridges
valleys <- function(map, k = 10, cuts = 2:1500) {
  tree <- super_cluster(map, method = "single", contiguous = TRUE)$tree
  groups <- cutree(tree, cuts)
  large <- function(group) {
    tabulate(group[map$unit], max(group)) >= 0.01 * length(map$unit)
  }
  counts <- apply(groups, 2, function(group) sum(large(group)))
  group <- groups[, which(counts >= min(k, max(counts)))[1]]
  match(group, which(large(group)), nomatch = 0)
}
```

With UMAP, the groups are commonly found by HDBSCAN (Campello, Moulavi
and Sander, 2013) on its coordinates, here with the dbscan package: a
clustering by density, which chooses the number of groups (of at least
25 observations here) and leaves the isolated observations aside as
noise. k-means and Ward’s hierarchical clustering of the data
themselves, into ten groups, complete the comparison. The adjusted Rand
index (Hubert and Arabie, 1985) compares each partition with the
classes, the digits or the kinds of clothes: it is 1 when they are the
same, and 0 on average for random groups. The observations of the ridges
and the noise count as one more group (`rand`), and are also left out
(`rand_kept`).

``` r

## the adjusted Rand index of two partitions
adjusted_rand <- function(a, b) {
  pairs <- function(counts) sum(choose(counts, 2))
  counts <- table(a, b)
  rows <- pairs(rowSums(counts))
  columns <- pairs(colSums(counts))
  expected <- rows * columns / choose(sum(counts), 2)
  (pairs(counts) - expected) / ((rows + columns) / 2 - expected)
}
## the groups of the observations of x found by each method, 0 for those
## left apart
find_groups <- function(projections, x, k = 10) {
  map <- projections$map
  set.seed(1)
  list(
    `map, Ward` = super_cluster(map, k = k)$cluster[map$unit],
    `map, valleys` = valleys(map, k)[map$unit],
    `UMAP, HDBSCAN` = dbscan::hdbscan(
      projections$coordinates$UMAP,
      minPts = 25
    )$cluster,
    `data, k-means` = kmeans(x, k, nstart = 10, iter.max = 100)$cluster,
    `data, Ward` = cutree(hclust(dist(x), method = "ward.D2"), k)
  )
}
compare_groups <- function(groups, label) {
  t(sapply(groups, function(group) {
    kept <- group != 0
    c(
      groups = sum(unique(group) != 0), apart = mean(!kept),
      rand = adjusted_rand(group, label),
      rand_kept = adjusted_rand(group[kept], label[kept])
    )
  }))
}
groups <- list(
  digits = find_groups(digits, optdigits$pixels),
  clothes = find_groups(clothes, fashion_pca$x)
)
list(
  digits = round(compare_groups(groups$digits, optdigits$digit), 2),
  clothes = round(compare_groups(groups$clothes, fashion$kind), 2)
)
#> $digits
#>               groups apart rand rand_kept
#> map, Ward         10  0.00 0.75      0.75
#> map, valleys      10  0.12 0.72      0.88
#> UMAP, HDBSCAN     16  0.02 0.90      0.92
#> data, k-means     10  0.00 0.67      0.67
#> data, Ward        10  0.00 0.77      0.77
#> 
#> $clothes
#>               groups apart rand rand_kept
#> map, Ward         10  0.00 0.38      0.38
#> map, valleys       7  0.36 0.18      0.27
#> UMAP, HDBSCAN      6  0.02 0.28      0.28
#> data, k-means     10  0.00 0.34      0.34
#> data, Ward        10  0.00 0.40      0.40
```

On the digits, Ward’s super-clusters of the map agree with the classes
almost as well as Ward’s clustering of the data themselves, and better
than k-means: the map keeps the groups of the data. As those
clusterings, they cut the data into compact groups, and split the 1s
into several super-clusters while merging the 3s and the 9s.

``` r

table(
  super_cluster = groups$digits$`map, Ward`, digit = optdigits$digit
)
#>              digit
#> super_cluster   0   1   2   3   4   5   6   7   8   9
#>            1    1   0   0   0   1   0 553   0  39   1
#>            2    0 317   0   0   3   0   2   0  18   1
#>            3    0   3  15  18   0   0   1   2 488   4
#>            4    0  24   1 549   0  43   0   1   2 404
#>            5    0  38 539   0   2   0   0   0   0   0
#>            6    0   0   2   0  17   0   0 543   1  10
#>            7    0   0   0   3   0 511   0   0   1   2
#>            8  553   0   0   0   3   0   2   0   0   0
#>            9    0   0   0   0 485   1   0   1   1   0
#>            10   0 189   0   2  57   3   0  19   4 140
```

``` r

draw_map(digits$map, optdigits$digit, super_cluster(digits$map, k = 10)$cluster)
```

![The u-matrix of the torus fitted on the digits, in grey levels, with
the digits as coloured points around their units and black lines around
Ward's ten super-clusters of the map. The lines follow most of the dark
ridges; there is none between the 3s and the 9s, on the right, which
share a super-cluster, while a line crosses the region of the 1s, whose
upper part joins the small valley of 9s and a corner of the 4s in
another
super-cluster.](emergent-maps_files/figure-html/digits-ward-map-1.png)

The valleys leave 12% of the digits on the ridges, mostly 8s, 9s, 7s, 3s
and 1s, and the others agree with the digits best of all the partitions
of the map: eight valleys hold a single digit each, and one holds the 1s
and the 8s, which meet in the middle of the map. A small valley lies
between the 7s, the 1s and the 8s, and holds 9s and 7s.

``` r

digit_valleys <- valleys(digits$map)
draw_map(digits$map, optdigits$digit, digit_valleys)
```

![The u-matrix of the torus fitted on the digits, in grey levels, with
the digits as coloured points around their units and black lines around
the ten valleys: the lines follow the dark ridges, each ridge lying
between two lines. Eight valleys hold the points of a single digit; one,
in the middle of the bottom half, holds the 1s and the 8s, with no line
between them; a small valley in the middle of the map holds 9s and 7s,
and lies between the 7s, the 1s and the
8s.](emergent-maps_files/figure-html/digits-valleys-1.png)

``` r

table(valley = digit_valleys[digits$map$unit], digit = optdigits$digit)
#>       digit
#> valley   0   1   2   3   4   5   6   7   8   9
#>     0    5  82  32  84  76  50  17  87 126 125
#>     1    0   0   0   0   4   0 540   0   0   0
#>     2    0 488   0   4   0   0   1   0 423   2
#>     3    0   0   0 479   0   0   0   0   1   6
#>     4    0   0 524   0   0   0   0   0   0   0
#>     5    0   0   0   1   0   0   0 445   1   0
#>     6  549   0   0   0   0   0   0   0   0   0
#>     7    0   0   0   2   0 505   0   0   1   2
#>     8    0   0   0   0 488   0   0   0   1  15
#>     9    0   0   1   0   0   0   0  34   0  50
#>     10   0   1   0   2   0   3   0   0   1 362
```

HDBSCAN on the coordinates of UMAP does better still: its groups are
smaller, the 1s falling into five of them and the 9s into three, but
almost every one holds a single digit, and it leaves only 2% of the
digits aside. UMAP gathers each digit into a dense group, far from the
others, which suits a clustering by density; the map lays the digits
next to each other, with passages between them, such as the 1s and the
8s.

The groups of HDBSCAN on the coordinates of UMAP, for the digits and the
clothes, the observations left apart in grey:

``` r

umap_sets <- list(digits = digits, clothes = clothes)
hdbscan_points <- do.call(rbind, lapply(names(umap_sets), function(name) {
  coordinates <- umap_sets[[name]]$coordinates$UMAP
  group <- groups[[name]]$`UMAP, HDBSCAN`
  data.frame(
    data = factor(name, names(umap_sets)), x = coordinates[, 1],
    y = coordinates[, 2],
    group = factor(ifelse(group == 0, NA, group))
  )
}))
ggplot(hdbscan_points, aes(x, y, colour = group)) +
  geom_point(size = 0.3) +
  facet_wrap(vars(data), scales = "free") +
  scale_colour_discrete(na.value = "grey80") +
  theme_void() +
  theme(
    aspect.ratio = 1, legend.position = "none",
    strip.text = element_text(margin = margin(4, 4, 4, 4))
  )
```

![Two scatter plots of the coordinates of UMAP, for the digits and the
clothes, the observations coloured by their group of HDBSCAN, those left
apart in grey. Digits: compact groups far apart, each of a single
colour, and a few small groups next to each other on the left, with grey
points between them. Clothes: six groups, a large elongated one in the
middle, two smaller ones on its left and below it, and three on the
right, two of them touching, with grey points between
them.](emergent-maps_files/figure-html/hdbscan-1.png)

On the clothes, no method recovers the ten kinds, which overlap. Ward’s
super-clusters of the map are again close to Ward’s clustering of the
data, and better than HDBSCAN on UMAP, which finds six groups: the
trousers, the bags, the tops with the dresses, and three groups of
shoes. The ridges of the map are too faint for its valleys: there are at
most seven of them, more than a third of the images lie on the ridges,
and the largest valley mixes the tops with the trousers and the dresses.
Ward’s ten super-clusters on the map of the clothes:

``` r

draw_map(clothes$map, fashion$kind, super_cluster(clothes$map, k = 10)$cluster)
```

![The u-matrix of the torus fitted on the clothes, in grey levels, with
the images as points coloured by kind and black lines around Ward's ten
super-clusters. The ridges are faint, but for dark lines around the
trousers, in the middle, and on the left, between the ankle boots and
the bags. The ankle boots, the sneakers, the dresses and the bags (in
two super-clusters) have super-clusters of their own; the trousers share
theirs with a few dresses, and the sandals theirs with T-shirts, shirts
and sneakers; the T-shirts, the pullovers, the coats and the shirts are
spread over three super-clusters of the right half, whose lines cut
across their mixed
regions.](emergent-maps_files/figure-html/clothes-ward-map-1.png)

The super-clusters follow the kinds where ridges separate them, the
ankle boots, the sneakers, the bags and the trousers, but the sandals
share theirs with tops, and the mixed tops are cut into compact groups
that no ridge supports: Ward’s criterion needs none.

## Computing times

``` r

rbind(digits = digits$times, clothes = clothes$times)
#>            SOM  UMAP t-SNE   PCA
#> digits  27.039 5.294 6.441 0.021
#> clothes 17.771 4.468 5.764 0.012
```

On four threads, the map takes 27 seconds on the digits and 18 on the
clothes, against a few seconds for UMAP and t-SNE, and a fraction of a
second for PCA. The cost of an epoch of the map grows with the product
of the numbers of observations, of units and of variables, while UMAP
and t-SNE grow almost linearly with the number of observations: the gap
widens on larger data. The map is deterministic, being initialised by
PCA, and it is a model:
[`predict()`](https://rdrr.io/r/stats/predict.html) places new
observations on it, as
[`uwot::umap_transform()`](https://jlmelville.github.io/uwot/reference/umap_transform.html)
does for UMAP (fitted with `ret_model = TRUE`), whereas t-SNE has to be
computed again.

## UMAP as the initialisation

Most of the training of the map organises it at the large scale: its
radius decreases from 30 to 1 in 157 steps. A map can instead start from
a layout of the observations that is already organised, such as that of
UMAP.
[`som_init_layout()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
turns the coordinates of UMAP onto their principal axes, stretches them
onto the grid, and starts each unit from the mean of the ten
observations nearest to it in that plane. A sheet of 80 by 50 units
suits such a layout better than a torus, whose opposite edges are glued.
The training then starts from a radius of 10, in 20 steps; the same
short training from the initialisation by PCA, on the torus, separates
the effect of the initialisation from that of the shorter training.

``` r

## the map of the article, and two maps trained from a radius of 10 in 20
## steps, from PCA on the torus and from UMAP on a sheet, with their
## computing times in seconds, UMAP included
short_trainings <- function(projections, x) {
  sheet <- som_grid(80, 50, topology = "hexagonal")
  train <- function(grid, init) {
    model <- som_model(grid,
      min_radius = 1, max_radius = 10, steps = 20, init = init
    )
    fit(model, x)
  }
  times <- c(
    `PCA, 157 steps` = projections$times[["SOM"]],
    `PCA, 20 steps` = system.time(
      pca <- train(torus, som_init_pca())
    )[["elapsed"]],
    `UMAP, 20 steps` = system.time(
      umap <- train(sheet, som_init_layout(projections$coordinates$UMAP))
    )[["elapsed"]] + projections$times[["UMAP"]]
  )
  list(
    maps = list(
      `PCA, 157 steps` = projections$map, `PCA, 20 steps` = with_shift(pca),
      `UMAP, 20 steps` = umap
    ),
    times = times
  )
}
summarise_trainings <- function(trainings, label) {
  valley_match <- t(sapply(trainings$maps, function(map) {
    group <- valleys(map)[map$unit]
    kept <- group != 0
    c(ridges = mean(!kept), valleys = adjusted_rand(group[kept], label[kept]))
  }))
  cbind(
    time = trainings$times,
    summarise_quality(lapply(trainings$maps, measure_quality)), valley_match
  )
}
```

The table gives the computing times, the measures of the neighbourhoods,
the share of the observations on the ridges and the adjusted Rand index
of the valleys with the classes, the ridges left out.

``` r

starts <- list(
  digits = short_trainings(digits, optdigits$pixels),
  clothes = short_trainings(clothes, fashion_pca$x)
)
start_quality <- list(
  digits = round(summarise_trainings(starts$digits, optdigits$digit), 3),
  clothes = round(summarise_trainings(starts$clothes, fashion$kind), 3)
)
start_quality
#> $digits
#>                  time  area trustworthiness continuity ridges valleys
#> PCA, 157 steps 27.039 0.390           0.994      0.973  0.122   0.877
#> PCA, 20 steps   3.817 0.391           0.994      0.966  0.097   0.535
#> UMAP, 20 steps 10.092 0.368           0.993      0.972  0.090   0.866
#> 
#> $clothes
#>                  time  area trustworthiness continuity ridges valleys
#> PCA, 157 steps 17.771 0.435           0.993      0.975  0.363   0.273
#> PCA, 20 steps   2.574 0.430           0.993      0.966  0.486   0.299
#> UMAP, 20 steps  7.886 0.421           0.992      0.976  0.532   0.447
```

Started from UMAP, the map takes 10 seconds on the digits, UMAP
included, instead of 27, and it is organised as well as the map of the
article: as continuous, with valleys that match the digits as well. But
it keeps the arrangement of UMAP at the small scale: its area under
\\R\_{NX}\\ falls to about that of UMAP. The short training from PCA
keeps the small neighbourhoods, but not the large-scale organisation:
its continuity falls, and its valleys cut the digits. On the clothes,
the map started from UMAP is as continuous as the map of the article,
its area again close to that of UMAP; its valleys match the kinds better
(an adjusted Rand index of 0.45 against 0.27), but they leave more of
the images on the ridges (53% against 36%). On the digits, each digit
takes a single region of the sheet, but for a few 8s, and the ridges lie
where UMAP leaves empty space between its groups.

``` r

draw_map(starts$digits$maps$`UMAP, 20 steps`, optdigits$digit)
```

![The u-matrix of the sheet of 80 by 50 units started from the layout of
UMAP and fitted on the digits, in grey levels, with the digits as
coloured points spread over their units. Each digit occupies one light
region, apart from small groups of 8s next to the 0s and the 4s; dark
grey ridges separate the regions, and a short ridge crosses the region
of the 1s.](emergent-maps_files/figure-html/digits-umap-start-1.png)

The short training from PCA, on the torus, shows what the large radii
bring:

``` r

draw_map(starts$digits$maps$`PCA, 20 steps`, optdigits$digit)
```

![The u-matrix of the torus of 80 by 50 units trained on the digits from
the initialisation by PCA and a radius of 10 in 20 steps, in grey
levels, with the digits as coloured points. Most digits fill a light
region bounded by dark ridges, but the 1s fill a large region on the
right and a small one left of the 6s, beyond a ridge; the 5s a region at
the top left and small ones between the 9s and the 0s and at the bottom;
the 8s several small regions, at the top, on the right edge and at the
bottom.](emergent-maps_files/figure-html/digits-short-pca-1.png)

In twenty steps from a radius of 10, the map has no time to gather the
digits: pieces of the 1s, the 5s and the 8s stay apart from their main
regions, beyond ridges, which the long training from a radius of 30
gathers, and which the layout of UMAP gathers from the start.

## In short

- UMAP draws well separated groups, without what lies between them;
  t-SNE preserves the small neighbourhoods best.
- The emergent map preserves the small neighbourhoods better than UMAP,
  is as trustworthy as t-SNE, but less continuous, and slower.
- Its u-matrix shows the groups as valleys without their labels, and its
  prototypes show the data themselves: the shapes of each group, and the
  passages between groups. Its gradient field shows the regions at a
  coarser scale, but the density of the data, in 64 dimensions, mostly
  measures how central a prototype is.
- Its super-clusters find the classes almost as well as a clustering of
  the data themselves; its valleys match the digits once their ridges
  are set aside, but a clustering by density of the coordinates of UMAP
  matches them better.
- Started from the layout of UMAP, the map is organised in a few
  seconds, but preserves the small neighbourhoods only as well as UMAP.

## References

Alpaydin, E. and Kaynak, C. (1998) Optical recognition of handwritten
digits \[data set\], UCI Machine Learning Repository,
<https://doi.org/10.24432/C50P49>.

Campello, R. J. G. B., Moulavi, D. and Sander, J. (2013) Density-based
clustering based on hierarchical density estimates, in: *Advances in
Knowledge Discovery and Data Mining — PAKDD 2013*, vol. 7819 of Lecture
Notes in Computer Science, Springer, pp. 160–172.

Hubert, L. and Arabie, P. (1985) Comparing partitions, *Journal of
Classification*, 2(1), 193–218.

Lee, J. A. and Verleysen, M. (2009) Quality assessment of dimensionality
reduction: rank-based criteria, *Neurocomputing*, 72(7–9), 1431–1443.

Lee, J. A. and Verleysen, M. (2010) Scale-independent quality criteria
for dimensionality reduction, *Pattern Recognition Letters*, 31,
2248–2257.

McInnes, L., Healy, J. and Melville, J. (2018) UMAP: uniform manifold
approximation and projection for dimension reduction, arXiv:1802.03426.

Pölzlbauer, G., Dittenbach, M. and Rauber, A. (2006) Advanced
visualization of self-organizing maps with vector fields, *Neural
Networks*, 19(6–7), 911–922.

Ultsch, A. (2003) Maps for the visualization of high-dimensional data
spaces, in: *Proceedings of the Workshop on Self-Organizing Maps (WSOM
2003)*, Kitakyushu, Japan, pp. 225–230.

Ultsch, A. and Mörchen, F. (2005) ESOM-Maps: tools for clustering,
visualization, and classification with Emergent SOM, Technical Report
46, Department of Mathematics and Computer Science, University of
Marburg, Germany.

van der Maaten, L. and Hinton, G. (2008) Visualizing data using t-SNE,
*Journal of Machine Learning Research*, 9, 2579–2605.

Venna, J. and Kaski, S. (2001) Neighborhood preservation in nonlinear
projection methods: an experimental study, in: *Artificial Neural
Networks — ICANN 2001*, vol. 2130 of Lecture Notes in Computer Science,
Springer, pp. 485–491.

Xiao, H., Rasul, K. and Vollgraf, R. (2017) Fashion-MNIST: a novel image
dataset for benchmarking machine learning algorithms, arXiv:1708.07747.
