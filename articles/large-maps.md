# Large maps

A self-organising map is often fitted with fewer units than
observations: each unit stands for a group of observations, and the map
is a clustering whose groups are ordered on its grid.
[`suggest_grid()`](https://fabrice-rossi.github.io/yasomi/reference/suggest_grid.md)
follows this use, with \\5 \sqrt{n}\\ units for \\n\\ observations, 160
units for 1000 observations. Ultsch (1999) proposed the opposite use,
*emergent* maps, with as many units as observations or more: most units
then hold one observation or none, and the prototypes of the empty units
interpolate between those of their neighbours. The map becomes a
projection of the data onto its grid, as those of t-SNE or UMAP, with a
landscape: its u-matrix, low in the valleys of close observations, high
on the ridges of empty units between distant groups. The clusters are
the valleys, whatever their shape.

The papers on the displays of the topology of a map use such maps, from
1000 to 4000 units: 30 by 40 to 44 by 44 units for the gradient fields
of Pölzlbauer, Dittenbach and Rauber (2006), about 4000 units on a torus
for the emergent maps of Ultsch and Mörchen (2005). This vignette shows
when a large map is worth it, how to choose its prior structure and its
final radius, how to read it, and which displays, clusterings and
measures need to be adapted to it. The section “A very large map” of
[`vignette("clustering", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/clustering.md)
shows another one, on the `countries` data.

``` r

library(yasomi)
library(ggplot2)
library(patchwork)
```

## Three shapes

The fundamental clustering problems suite (FCPS) of Ultsch (2005)
gathers small data sets whose clusters defeat some clustering methods
(Thrun and Ultsch, 2020). We generate three shapes in its style:

- *chainlink*: two interlocked rings of 500 points each in three
  dimensions, which no plane separates;
- *atom*: a dense ball of 400 points, the core, inside a sparse sphere
  of 400 points, the shell, which no plane separates either, and whose
  densities differ by a factor of about 20;
- *target*: a disc of 363 points inside a ring of 395 points in the
  plane, and 12 outliers in four groups of three, near its corners.

``` r

set.seed(1)
chainlink <- function(n = 500, noise = 0.1) {
  angle <- runif(2 * n, 0, 2 * pi)
  first <- cbind(cos(angle[1:n]), sin(angle[1:n]), 0)
  second <- cbind(1 + cos(angle[-(1:n)]), 0, sin(angle[-(1:n)]))
  points <- rbind(first, second) + rnorm(6 * n, sd = noise)
  data.frame(
    x = points[, 1], y = points[, 2], z = points[, 3],
    cluster = factor(rep(c("first ring", "second ring"), each = n))
  )
}
## points uniformly distributed in a ball, or between two spheres
in_sphere <- function(n, inner, outer) {
  direction <- matrix(rnorm(3 * n), n)
  direction <- direction / sqrt(rowSums(direction^2))
  direction * runif(n, inner^3, outer^3)^(1 / 3)
}
atom <- function(n = 400) {
  points <- rbind(in_sphere(n, 0, 1), in_sphere(n, 3.5, 4))
  data.frame(
    x = points[, 1], y = points[, 2], z = points[, 3],
    cluster = factor(rep(c("core", "shell"), each = n))
  )
}
target <- function() {
  angle <- runif(395, 0, 2 * pi)
  corners <- cbind(rep(c(-4, 4, -4, 4), each = 3), rep(c(-4, 4), each = 6))
  points <- rbind(
    matrix(rnorm(2 * 363, sd = 0.3), ncol = 2),
    2 * cbind(cos(angle), sin(angle)) + rnorm(2 * 395, sd = 0.1),
    corners + rnorm(24, sd = 0.2)
  )
  data.frame(
    x = points[, 1], y = points[, 2],
    cluster = factor(rep(c("disc", "ring", "outliers"), c(363, 395, 12)),
      levels = c("disc", "ring", "outliers")
    )
  )
}
shapes <- list(chainlink = chainlink(), atom = atom(), target = target())
data <- lapply(shapes, function(shape) {
  as.matrix(shape[names(shape) != "cluster"])
})
```

``` r

views <- rbind(
  with(shapes$chainlink, data.frame(
    view = "chainlink, along z", h = x, v = y, cluster = as.integer(cluster)
  )),
  with(shapes$chainlink, data.frame(
    view = "chainlink, along y", h = x, v = z, cluster = as.integer(cluster)
  )),
  with(subset(shapes$atom, abs(z) < 0.5), data.frame(
    view = "atom, a slice", h = x, v = y, cluster = as.integer(cluster)
  )),
  with(shapes$target, data.frame(
    view = "target", h = x, v = y, cluster = as.integer(cluster)
  ))
)
views$view <- factor(views$view, unique(views$view))
## square limits, so that each panel keeps the proportions of its shape
limits <- do.call(rbind, lapply(split(views, views$view), function(view) {
  centre <- c(mean(range(view$h)), mean(range(view$v)))
  half <- max(diff(range(view$h)), diff(range(view$v))) / 2
  data.frame(
    view = view$view[1], h = centre[1] + c(-half, half),
    v = centre[2] + c(-half, half)
  )
}))
ggplot(views, aes(h, v, colour = factor(cluster))) +
  geom_point(size = 0.5, alpha = 0.6) +
  geom_blank(data = limits, inherit.aes = FALSE, aes(h, v)) +
  facet_wrap(vars(view), nrow = 1, scales = "free") +
  scale_colour_manual(values = c("#E69F00", "#0072B2", "black")) +
  theme_void() +
  theme(
    aspect.ratio = 1, legend.position = "none",
    strip.text = element_text(margin = margin(4, 4, 4, 4))
  )
```

![Four scatter plots. Chainlink seen along the z axis: the first ring, a
circle of radius 1 centred at the origin, in orange, crossed by the
second ring, seen edge on as a segment from 0 to 2 along the x axis, in
blue. Chainlink seen along the y axis: the first ring as a segment from
-1 to 1, the second ring as a circle centred at x = 1, each passing
through the centre of the other. Atom, the points of the slice of
thickness 1 around the plane z = 0: an orange disc of radius 1, the
core, inside a blue ring of radius 3.5 to 4, the shell. Target: an
orange disc of radius about 1, inside a blue ring of radius 2, and four
black groups of three points near the corners (-4, -4), (4, -4), (-4, 4)
and (4, 4).](large-maps_files/figure-html/shapes-plot-1.png)

These clusters are well separated, but none of them is convex: a method
that cuts the space by planes, such as k-means, mixes them.

``` r

k_means <- fit(kmeans_model(2), data$chainlink)
table(k_means = k_means$cluster, cluster = shapes$chainlink$cluster)
#>        cluster
#> k_means first ring second ring
#>       1        336         171
#>       2        164         329
```

Seen along the axes, the two groups of the k-means cut each ring in two:

``` r

groups <- list(
  rings = shapes$chainlink$cluster, "k-means" = factor(k_means$cluster)
)
kmeans_views <- do.call(rbind, lapply(names(groups), function(name) {
  group <- as.integer(groups[[name]])
  views <- with(shapes$chainlink, rbind(
    data.frame(view = "along z", h = x, v = y, group = group),
    data.frame(view = "along y", h = x, v = z, group = group)
  ))
  views$clustering <- factor(name, names(groups))
  views
}))
kmeans_views$view <- factor(kmeans_views$view, c("along z", "along y"))
ggplot(kmeans_views, aes(h, v, colour = factor(group))) +
  geom_point(size = 0.5, alpha = 0.6) +
  facet_grid(vars(clustering), vars(view)) +
  scale_colour_manual(values = c("#E69F00", "#0072B2")) +
  coord_equal() +
  theme_void() +
  theme(
    legend.position = "none",
    strip.text = element_text(margin = margin(4, 4, 4, 4))
  )
```

![Four scatter plots of chainlink in two rows: above, the rings, below,
the two groups of the k-means; on the left seen along the z axis, on the
right along the y axis. Above, the first ring in orange and the second
in blue, as in the previous figure. Below, a straight vertical cut,
right of the centre of the first ring, separates the two groups, orange
on the left and blue on the right: the right part of the first ring is
blue, the left part of the second ring is
orange.](large-maps_files/figure-html/kmeans-plot-1.png)

## How large a map

We fit chainlink on four tori of increasing sizes, from 48 to 1040
units, with a final radius of 1 (see below), and shift their displays
along the highest ridges of their u-matrices with
[`with_shift()`](https://fabrice-rossi.github.io/yasomi/reference/with_shift.md),
so that the edges of the displays, which are glued, cut as few valleys
as possible. Following Ultsch, the maps are tori, which have no border:
the next section compares them with sheets.

``` r

sizes <- list(c(8, 6), c(16, 10), c(24, 16), c(40, 26))
maps <- lapply(sizes, function(size) {
  grid <- som_grid(size[1], size[2], topology = "hexagonal", wrap = "both")
  with_shift(fit(som_model(grid, min_radius = 1), data$chainlink))
})
names(maps) <- paste(sapply(sizes, prod), "units")
```

The displays below draw the u-matrices of the four maps side by side
(with patchwork), each in grey levels from light (the smallest distance
of the map) to dark (its largest), with the observations drawn by
`values` around the centres of their units, coloured by ring.

``` r

draw_maps <- function(maps, cluster, ncol = 2) {
  wrap_plots(lapply(names(maps), function(name) {
    autoplot(maps[[name]], type = "u_matrix", values = cluster) +
      ggtitle(name)
  }), ncol = ncol, guides = "collect") &
    guides(fill = "none") &
    scale_colour_manual(NULL, values = c("#E69F00", "#0072B2", "black")) &
    theme(legend.position = "bottom")
}
```

``` r

draw_maps(maps, shapes$chainlink$cluster)
```

![The u-matrices of four hexagonal tori fitted on chainlink, in grey
levels from light to dark, with the observations as points gathered
around the centres of their units, those of the first ring in orange and
those of the second ring in blue. With 48 units, 8 by 6, each unit holds
a clump of observations of a single ring, and the units of the two rings
alternate across the map, between cells of every grey. With 160 units,
groups of units of each ring appear on light cells, separated by darker
cells. With 384 units, light bands of each ring cross the map, separated
by grey lines. With 1040 units, 40 by 26, two light bands, one per ring,
wind across the map, from one edge to the opposite one, separated by
continuous dark grey
ridges.](large-maps_files/figure-html/sizes-plot-1.png)

A map of 48 units, about 20 observations per unit, is a k-means whose
groups are ordered on the grid: each of its units holds observations of
a single ring, but the units of the two rings alternate across the map,
which has no room to separate them. As the map grows, each ring takes a
region of its own, and the empty units between the regions form ridges.
With 1040 units, about one per observation, each ring is a band that
winds around the torus, and continuous ridges separate the two bands: a
ring, closed, can wrap around a torus, which a sheet could not do
without cutting it.

The prototypes interpolate across the ridges: a large map is no longer
read unit by unit, but region by region. Its quantisation error falls,
and so does Kaski and Lagus’ error, which adds to it the length of the
path along the grid to the second closest prototype; but the topographic
error does not fall steadily. It is the share of the observations whose
two closest prototypes are not neighbours. The trustworthiness of Venna
and Kaski (2001) measures whether the 10 closest observations of each
observation on the map are also among its closest in the data (1 when
they all are): it compares observations, not units, and compares maps of
any sizes (see
[`vignette("quality", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/quality.md)).
It rises from 0.978 with 48 units to 0.991 with 384 units, and no
further.

``` r

summarise_map <- function(map) {
  columns <- c(
    "empty_units", "quantisation_error", "topographic_error",
    "kaski_lagus_error"
  )
  c(
    unlist(glance(map)[columns]),
    trustworthiness = trustworthiness(map, k = 10)$trustworthiness
  )
}
round(t(sapply(maps, summarise_map)), 3)
#>            empty_units quantisation_error topographic_error kaski_lagus_error
#> 48 units             8              0.058             0.017             0.593
#> 160 units           27              0.018             0.169             0.308
#> 384 units           68              0.009             0.105             0.237
#> 1040 units         361              0.003             0.075             0.147
#>            trustworthiness
#> 48 units             0.978
#> 160 units            0.989
#> 384 units            0.991
#> 1040 units           0.991
```

## Sheet or torus

A torus has no border, so that every unit has the same neighbourhood.
The units of the border of a sheet have fewer neighbours, which pull
their prototypes less towards the centre of the data: they gather the
most extreme observations. But a torus folds data whose structure is not
periodic, as
[`vignette("structures", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/structures.md)
shows on small maps. We compare the two on the three shapes, with 40 by
26 units.

``` r

structures <- c(sheet = "none", torus = "both")
fitted <- lapply(data, function(X) {
  lapply(structures, function(wrap) {
    grid <- som_grid(40, 26, topology = "hexagonal", wrap = wrap)
    fit(som_model(grid, min_radius = 1), X)
  })
})
errors <- do.call(rbind, lapply(names(fitted), function(shape) {
  do.call(rbind, lapply(names(structures), function(structure) {
    map <- fitted[[shape]][[structure]]
    data.frame(
      shape = shape, structure = structure,
      topographic_error = topographic_error(map),
      trustworthiness = trustworthiness(map, k = 10)$trustworthiness
    )
  }))
}))
errors[3:4] <- round(errors[3:4], 3)
errors
#>       shape structure topographic_error trustworthiness
#> 1 chainlink     sheet             0.062           0.994
#> 2 chainlink     torus             0.075           0.991
#> 3      atom     sheet             0.036           0.991
#> 4      atom     torus             0.036           0.989
#> 5    target     sheet             0.043           0.989
#> 6    target     torus             0.294           0.980
```

The disc and the ring of target lie in a plane: the torus folds them,
with a topographic error of 0.29 instead of 0.04, and a lower
trustworthiness.

``` r

target_maps <- fitted$target
target_maps$torus <- with_shift(target_maps$torus)
draw_maps(target_maps, shapes$target$cluster)
```

![The u-matrices of the sheet (left) and of the torus (right) of 40 by
26 units fitted on target, in grey levels, with the observations of the
disc in orange, of the ring in blue and the outliers in black. On the
sheet, the disc fills a single region in the middle, enclosed by a light
grey ridge, the ring fills the border of the map around it, and the
outliers lie in the four corners, on dark grey cells. On the torus, the
disc fills two regions, at the top left and at the bottom right, the
ring the bands between them, and the outliers four dark grey spots
inside the map.](large-maps_files/figure-html/target-plot-1.png)

The sheet lays the plane of target flat: the ring along its border,
around the disc, and the outliers in its corners. The torus, which has
no border, folds it: the disc takes two regions, the ring the bands
between them, and the groups of outliers, isolated, spots inside the
map.

On chainlink and on atom, the measures hardly tell the sheet from the
torus, but the displays do.

``` r

chainlink_maps <- fitted$chainlink
chainlink_maps$torus <- with_shift(chainlink_maps$torus)
draw_maps(chainlink_maps, shapes$chainlink$cluster)
```

![The u-matrices of the sheet (left) and of the torus (right) of 40 by
26 units fitted on chainlink, in grey levels, with the observations of
the first ring in orange and of the second ring in blue. On the sheet,
the first ring fills the left half of the map and the second ring the
right half, separated by grey ridges from the top edge to the bottom
edge, around an arm of the first ring that reaches into the right half;
a loop of grey ridges in the left half encloses a pocket of observations
of the second ring. On the torus, two light bands, one per ring, wind
across the map, separated by continuous grey
ridges.](large-maps_files/figure-html/chainlink-plot-1.png)

The sheet cannot lay a ring without cutting it, nor two interlocked
rings without folding one into the other: a piece of the second ring
lies in a pocket of the region of the first one, and an arm of the first
ring reaches into the region of the second one. The torus lays each ring
whole, as a band that winds around it. Atom is the opposite case.

``` r

atom_maps <- fitted$atom
atom_maps$torus <- with_shift(atom_maps$torus)
draw_maps(atom_maps, shapes$atom$cluster)
```

![The u-matrices of the sheet (left) and of the torus (right) of 40 by
26 units fitted on atom, in grey levels, with the observations of the
core in orange and of the shell in blue. On the sheet, the core fills a
single light region in the middle of the map, from its top edge to its
bottom edge, surrounded by a dark grey ridge; the shell fills the rest
of the map, on grey cells. On the torus, the core fills two light
regions, one in the upper left part and one in the lower right part,
each surrounded by a dark grey ridge, and the shell the grey space
between them.](large-maps_files/figure-html/atom-plot-1.png)

The sheet lays the shell around the core, which takes a single valley.
The torus cannot lay a sphere flat as a sheet does: it lays the core
twice, in two valleys whose prototypes are close in the data, but far
apart on the grid. A cluster that appears in two places is the sign of a
fold: a sheet suits atom better. As for small maps, the prior structure
must resemble that of the data: a torus suits periodic data, and avoids
the effects of the border, but folds the others.

## The final radius

The final radius of the annealing (`min_radius` of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md))
controls how the prototypes interpolate. With a final radius of 0, the
default, the prototype of a unit that holds a single observation is
almost that observation, and the empty units copy the prototypes of
their closest units: the map is a lookup table of the observations (see
the section “A very large map” of
[`vignette("clustering", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/clustering.md)).
A larger final radius smooths the prototypes: they quantise the data
less closely, but are better organised.

``` r

torus <- som_grid(40, 26, topology = "hexagonal", wrap = "both")
radii <- c(0, 1, 3)
radius_maps <- lapply(radii, function(radius) {
  fit(som_model(torus, min_radius = radius), data$chainlink)
})
names(radius_maps) <- paste("final radius", radii)
by_radius <- t(sapply(radius_maps, summarise_map))
round(by_radius, 3)
#>                empty_units quantisation_error topographic_error
#> final radius 0         336              0.001             0.163
#> final radius 1         361              0.003             0.075
#> final radius 3         429              0.008             0.055
#>                kaski_lagus_error trustworthiness
#> final radius 0             0.160           0.989
#> final radius 1             0.147           0.991
#> final radius 3             0.163           0.995
```

On chainlink, the topographic error falls from 0.163 with a final radius
of 0 to 0.055 with a final radius of 3, and the trustworthiness rises
from 0.989 to 0.995, while the quantisation error grows. A final radius
of 1 already halves the topographic error of the lookup table. A larger
one smooths the landscape further, and must stay small compared with the
width of the valleys on the grid, here bands of about ten units: the
clustering vignette takes 3 on a map of eight units per country.

``` r

draw_maps(lapply(radius_maps, with_shift), shapes$chainlink$cluster)
```

![The u-matrices of three tori of 40 by 26 units fitted on chainlink
with final radii of 0 and 1 (above) and 3 (below), in grey levels, with
the observations of the first ring in orange and of the second ring in
blue. In the three, two bands, one per ring, wind across the map,
separated by continuous ridges. With a final radius of 0, the ridges are
mid-grey and the bands speckled with light grey cells; with 1, the bands
are almost white and the ridges darker; with 3, the ridges are the
widest and darkest, and the bands shade from white in their middle to
grey near the ridges.](large-maps_files/figure-html/radius-plot-1.png)

The three maps separate the rings: the final radius changes their
landscapes. That of the lookup table is noisy, its neighbouring
prototypes following single observations; the larger radii smooth the
valleys and contrast the ridges.

## Densities and gradients

The hits of a large map, the numbers of observations of its units, are
mostly 0, 1 or 2: the map spreads its units over the data, more of them
where the data are dense, so that the hits do not show the density. The
smoothed data histograms of Pampalk, Rauber and Merkl (2002) smooth them
over a few units with the default smoothing, 3, that of a small map:
each observation votes for its `smoothing` closest prototypes. On a
large map, they mostly show the empty units of the ridges, here those of
the sheet fitted on atom.

``` r

atom_sheet <- fitted$atom$sheet
autoplot(atom_sheet, type = "smoothed_hits") +
  theme(legend.position = "bottom")
```

![The smoothed data histograms of the sheet of 40 by 26 units fitted on
atom, with a smoothing of 3, coloured from dark purple (0) to yellow
(2.5). The cells form a noisy mixture of blue, green and yellow, with
dark purple lines that outline the region of the core, in the middle of
the map, from its top edge to its bottom
edge.](large-maps_files/figure-html/atom-hits-1.png)

The smoothing must grow with the map, to about 100 votes here, before
the density of the core shows. The P-matrix of Ultsch (2003) counts the
observations within a radius of each prototype, the Pareto radius,
computed from the data alone: it measures the density in the space of
the data, whatever the size of the map, and needs no change.

``` r

autoplot(atom_sheet, type = "p_matrix") +
  theme(legend.position = "bottom")
```

![The P-matrix of the sheet fitted on atom, coloured from dark purple (0
observations) to yellow (about 400). The region of the core lies in the
middle of the map, from its top edge to its bottom edge, and is green to
yellow, brightest in two spots; the rest of the map, where the shell
lies, is dark purple.](large-maps_files/figure-html/atom-density-1.png)

The core, 20 times as dense as the shell, stands out. The U\*-matrix
(`type = "u_star_matrix"`) combines the two, scaling down the distances
of the u-matrix where the data are dense.

The gradient field of Pölzlbauer, Dittenbach and Rauber (2006) gives
each unit a vector that points towards the units whose prototypes are
the closest to its own, in a Gaussian neighbourhood whose standard
deviation is by default one sixth of the shorter side of the map, 4.3
units here: it grows with the map, which needs no change either. On the
torus of 1040 units fitted on chainlink, the vectors point away from the
ridges, towards the middle of the bands. Turned by a right angle, they
draw the borderlines, which line up along the ridges.

``` r

large <- maps[["1040 units"]]
autoplot(large, type = "gradient", form = "borderlines") +
  theme(legend.position = "bottom")
```

![The borderlines of the gradient field of the torus of 40 by 26 units
fitted on chainlink: orange segments on the cells of the units, over the
u-matrix in grey levels. The grey ridges wind across the map as in the
previous displays; along them, long segments line up with the ridges,
while in the valleys the segments turn with the
bands.](large-maps_files/figure-html/chainlink-gradient-1.png)

## Super-clusters

The super-clusters of the units
([`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md))
group their prototypes by a hierarchical clustering. With Ward’s
criterion, the default, they behave as a k-means of the prototypes: on
the large map of chainlink, the border of the two super-clusters follows
some ridges, but also crosses a valley, and cuts the second ring in two.

``` r

ward <- super_cluster(large, k = 2)
autoplot(ward, type = "u_matrix") +
  theme(legend.position = "bottom")
```

![The u-matrix of the torus of 40 by 26 units fitted on chainlink,
coloured from dark purple (0.06) to yellow (0.53), with the border of
two super-clusters of Ward's criterion in black. The border follows the
ridge near the left edge and part of the ridge in the middle of the map,
then crosses a dark valley from this ridge up to the top edge, and
another one near the bottom
edge.](large-maps_files/figure-html/ward-1.png)

``` r

table(super_cluster = ward$cluster[large$unit], shapes$chainlink$cluster)
#>              
#> super_cluster first ring second ring
#>             1          0         280
#>             2        500         220
```

Single linkage can be restricted to neighbouring groups of units
(`contiguous = TRUE`). It then merges two neighbouring groups at the
distance of their closest prototypes: it grows the super-clusters along
the valleys, where neighbouring prototypes are close, and merges two
valleys late. But its last merges join single units of the ridges,
empty, whose prototypes are far from those of the groups around them:
the tree must be cut into many super-clusters, most of them made of a
few empty units, before the valleys separate. Counting the
super-clusters that hold at least 1% of the observations, for each
number of super-clusters, shows when they do.

``` r

single <- super_cluster(large, method = "single", contiguous = TRUE)
counts <- sapply(2:100, function(k) {
  groups <- cutree(single$tree, k)[large$unit]
  sum(table(groups) >= 10)
})
```

``` r

ggplot(data.frame(k = 2:100, large = counts), aes(k, large)) +
  geom_step() +
  scale_y_continuous(breaks = 1:2) +
  labs(
    x = "number of super-clusters",
    y = "super-clusters of 10\nobservations or more"
  )
```

![A step plot of the number of super-clusters holding at least 10
observations, against the number of super-clusters of the single
linkage, from 2 to 100. It is 1 up to 25 super-clusters, then 2 from 26
to 100.](large-maps_files/figure-html/single-plot-1.png)

From 26 super-clusters on, two of them hold almost all the observations.
`super_cluster(clusters = )` takes a clustering of the units: we keep
the two large super-clusters of a cut into 40, and gather the units of
the small ones as the ridges.

``` r

groups <- cutree(single$tree, 40)
members <- table(factor(groups[large$unit], levels = unique(groups)))
large_groups <- names(members)[members >= 10]
regions <- ifelse(
  groups %in% large_groups,
  paste("valley", match(groups, large_groups)),
  "ridges"
)
valleys <- super_cluster(large, clusters = regions)
autoplot(valleys, type = "u_matrix") +
  theme(legend.position = "bottom")
```

![The u-matrix of the torus fitted on chainlink, coloured from dark
purple to yellow, with the borders of three groups in black: the borders
follow the ridges, enclosing the two bands, and the units of the ridges
form a third group between
them.](large-maps_files/figure-html/single-ridges-1.png)

``` r

table(region = regions[large$unit], shapes$chainlink$cluster)
#>           
#> region     first ring second ring
#>   ridges            1           0
#>   valley 1          0         500
#>   valley 2        499           0
```

The two valleys are the two rings, but for one observation, on a unit of
the ridges. On other shapes, a cluster may cross a narrow pass, or be
folded into two valleys, as the core of atom on the torus: single
linkage then splits it, and the valleys are merged by reading the map.
The editor of the groups of `som_plotly(edit_groups = TRUE)` draws them
by hand on the u-matrix, in the page, as in the tools of Ultsch and
Mörchen (2005).

## Computing time

The maps of this vignette take less than a second each. On a torus of 80
by 50 units, 4000 units, the batch algorithm fits 1000 observations in
about 5 seconds, and the u-matrix, the topographic error, Kaski and
Lagus’ error, the contiguous super-clusters and the trustworthiness take
a second or two at most. The search of the best matching units, the
longest step of the training, runs in parallel on vector data, and so
does the update of the prototypes, with the number of threads of the
option `yasomi.threads`; the results do not depend on it.

``` r

options(yasomi.threads = 4)
```

The cost of an epoch grows with the product of the numbers of
observations and of units. With 10000 observations of 50 variables, the
same torus takes about 100 seconds, 30 seconds on four threads.
[`vignette("online", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/online.md)
fits maps to larger data, with the batch and the online algorithms.

## References

Pampalk, E., Rauber, A. and Merkl, D. (2002) Using smoothed data
histograms for cluster visualization in self-organizing maps, in:
*Artificial Neural Networks — ICANN 2002*, Lecture Notes in Computer
Science 2415, Springer, pp. 871–876.

Pölzlbauer, G., Dittenbach, M. and Rauber, A. (2006) Advanced
visualization of self-organizing maps with vector fields, *Neural
Networks*, 19(6–7), 911–922.

Thrun, M. C. and Ultsch, A. (2020) Clustering benchmark datasets
exploiting the fundamental clustering problems, *Data in Brief*, 30,
105501.

Ultsch, A. (1999) Data mining and knowledge discovery with emergent
self-organizing feature maps for multivariate time series, in: E. Oja
and S. Kaski (eds) *Kohonen Maps*, Elsevier, pp. 33–45.

Ultsch, A. (2003) Maps for the visualization of high-dimensional data
spaces, in: *Proceedings of the Workshop on Self-Organizing Maps (WSOM
2003)*, Kitakyushu, Japan, pp. 225–230.

Ultsch, A. (2005) Clustering with SOM: U\*C, in: *Proceedings of the
Workshop on Self-Organizing Maps (WSOM 2005)*, Paris, France, pp. 75–82.

Ultsch, A. and Mörchen, F. (2005) ESOM-Maps: tools for clustering,
visualization, and classification with Emergent SOM, Technical Report
46, Department of Mathematics and Computer Science, University of
Marburg, Germany.

Venna, J. and Kaski, S. (2001) Neighborhood preservation in nonlinear
projection methods: an experimental study, in: *Artificial Neural
Networks — ICANN 2001*, vol. 2130 of Lecture Notes in Computer Science,
Springer, pp. 485–491.
