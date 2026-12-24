# Clustering with a map, and its reliability

A self-organising map (SOM) has more units than the data have clusters:
it summarises the data by many prototypes, organised on its grid. To
cluster the data, the units are themselves grouped into
*super-clusters*, a two-level approach to clustering (Vesanto and
Alhoniemi, 2000) that keeps the map as a display of the clusters. This
vignette groups the units of a map, describes the super-clusters, and
then assesses how much the map and its super-clusters depend on the
sample of observations, by fitting the map to bootstrap samples (de
Bodt, Cottrell and Verleysen, 2002).

``` r

library(yasomi)
library(ggplot2)
library(patchwork)
```

## Data and map

The examples use the `countries` data, as
[`vignette("yasomi", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/yasomi.md):
19 development indicators of the World Bank for the 121 countries
without missing values, the four very skewed indicators replaced by
their logarithms, all of them standardised. The income group of the
countries is kept aside to interpret the clusters.

``` r

indicators <- names(countries)[8:26]
complete <- countries[complete.cases(countries[indicators]), ]
skewed <- c("gdp_per_capita", "co2_per_capita", "trade", "infant_mortality")
complete[skewed] <- log(complete[skewed])
X <- scale(complete[indicators])
rownames(X) <- complete$country
income <- complete$income
```

The map is that of the getting started vignette: 48 units on a hexagonal
grid, trained from an initial radius of 3.4.

``` r

grid <- som_grid(8, 6, topology = "hexagonal")
model <- som_model(grid, steps = 30, max_radius = 3.4)
som <- fit(model, X)
```

## Super-clusters

### A hierarchical clustering of the prototypes

[`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)
clusters the prototypes of the map hierarchically, with Ward’s criterion
by default (the complete, average and single linkages are also
available), and cuts the tree into `k` super-clusters (or at a height
`h`). Its dendrogram shows the merges of the units, the branches
coloured by super-cluster and the cut as a dashed line.

``` r

clusters <- super_cluster(som, k = 4)
clusters
#> 
#> ── Super-clusters of a self-organising map ──
#> 
#> • Hierarchical clustering of the prototypes: "ward.D2" method.
#> • 4 super-clusters, with 19, 12, 12, and 5 units.
#> • Map: hexagonal grid of 8 x 6 units, diameter 8.66.
autoplot(clusters, type = "dendrogram")
```

![The dendrogram of the 48 prototypes, with two main branches merged at
a height of about 26. A dashed line at a height of about 9.5 cuts the
tree into four super-clusters, coloured differently: the left branch
splits into super-clusters 1 and 2, the right one into super-clusters 3
and 4.](clustering_files/figure-html/dendrogram-1.png)

The number of super-clusters is a choice of the analyst. The proportion
of the variance of the observations explained by the super-clusters
helps: when the super-clusters group the observations of the units into
\\k\\ groups \\C_1, \ldots, C_k\\, their within sum of squares is \\ W_k
= \sum\_{c = 1}^k \frac{1}{2 n_c} \sum\_{i \in C_c} \sum\_{j \in C_c}
d^2(x_i, x_j), \\ with \\n_c\\ the number of observations of \\C_c\\ and
\\d\\ the distance between observations, and the explained variance is
\\R^2_k = 1 - W_k / W_1\\. Computed from the distances (Anderson, 2001),
it is defined for the maps of dissimilarity and kernel data too. It
grows with \\k\\ up to the proportion explained by the units themselves,
the dashed line of the display.

``` r

autoplot(clusters, type = "variance")
```

![A line plot of the explained variance against the number of
super-clusters, from 1 to 20. It jumps from 0 to 0.43 with two
super-clusters, then grows more and more slowly: 0.52 with three
super-clusters, 0.58 with four (circled in orange), 0.71 with ten and
0.80 with twenty. A dashed horizontal line at 0.87 marks the variance
explained by the 48 units.](clustering_files/figure-html/variance-1.png)

The largest gain comes from the second super-cluster, and the curve
bends again after four super-clusters, which we keep.

### Describing the super-clusters

The super-clusters are groups of units, displayed on the map: the hit
map is coloured by super-cluster, and thick lines separate the
super-clusters. Any display of the map takes these borders, for instance
the component planes.

``` r

autoplot(clusters)
```

![The hit map of the 48 units, the cells coloured by super-cluster, with
thick lines between the super-clusters. Super-cluster 1 covers the left
part of the map, super-cluster 2 a band in the middle, from the top to
the bottom of the map, super-cluster 3 the rest of the right part of the
map, and super-cluster 4 five cells of the bottom right
corner.](clustering_files/figure-html/clusters-hits-1.png)

``` r

autoplot(clusters,
  type = "components",
  variables = c("gdp_per_capita", "life_expectancy", "fertility", "forest")
)
```

![Four component planes, for the GDP per capita, the life expectancy,
the fertility and the forest area, with the borders of the four
super-clusters. The GDP per capita and the life expectancy grow from the
right to the left of the map, the fertility decreases from the right to
the left; the forest area is largest at the bottom of the map and
smallest at its top, across the
super-clusters.](clustering_files/figure-html/clusters-components-1.png)

The super-clusters follow the income groups closely.

``` r

table(super_cluster = clusters$cluster[som$unit], income = income)
#>              income
#> super_cluster Low income Lower middle income Upper middle income High income
#>             1          0                   0                  11          44
#>             2          0                   6                  21           3
#>             3          2                  14                   4           0
#>             4          9                   7                   0           0
```

On the map, the `"data"` display draws in each unit the numbers of its
countries of each income group, here with the borders of the
super-clusters:

``` r

autoplot(clusters, type = "data", values = income)
```

![The map of the 48 units with the borders of the four super-clusters,
each cell holding bars of the numbers of its countries in each income
group: low in red, lower middle in green, upper middle in blue, high in
purple. The high income countries fill the units of super-cluster 1, on
the left; the upper middle income ones those of super-cluster 2, the
band in the middle, with a few high income ones; the lower middle income
ones those of super-cluster 3, on the right, with some upper middle
income ones; the low income countries lie in super-cluster 4, at the
bottom right, with lower middle income ones, and in two units of
super-cluster 3 above it, near the right
edge.](clustering_files/figure-html/income-map-1.png)

[`summary()`](https://rdrr.io/r/base/summary.html) measures how well the
super-clusters separate the observations: their explained variance,
compared with that of the units, the pseudo-F statistic of Caliński and
Harabasz (1974), \\F = \frac{R^2_k / (k - 1)}{(1 - R^2_k) / (n - k)}\\
for \\n\\ observations, which compares clusterings with different
numbers of clusters (the larger, the better), and, for vector data, an
analysis of variance of each variable.

``` r

cluster_summary <- summary(clusters)
cluster_summary
#> 
#> ── Super-clusters of a self-organising map ──
#> 
#> • 4 super-clusters, with 55, 30, 20, and 16 observations.
#> • Explained variance: 58.1% (86.7% for the units of the map).
#> • Pseudo-F: 54.14.
#> 
#> Analysis of variance of the variables:
#>                             F  p.value    R2
#> life_expectancy      125.4000  < 2e-16 0.763
#> fertility            119.7000  < 2e-16 0.754
#> infant_mortality     154.2000  < 2e-16 0.798
#> adolescent_fertility 121.8000  < 2e-16 0.758
#> over_65               74.8700  < 2e-16 0.658
#> population_growth      7.5660 0.000114 0.162
#> urban                 31.7800 4.23e-15 0.449
#> gdp_per_capita       150.7000  < 2e-16 0.794
#> agriculture           82.1000  < 2e-16 0.678
#> trade                 15.6700 1.24e-08 0.287
#> secondary_enrolment   69.4400  < 2e-16 0.640
#> internet             239.5000  < 2e-16 0.860
#> electricity          135.3000  < 2e-16 0.776
#> drinking_water       189.2000  < 2e-16 0.829
#> health_expenditure    13.1700 1.82e-07 0.252
#> female_labour         14.3800 4.86e-08 0.269
#> co2_per_capita       124.7000  < 2e-16 0.762
#> renewable_energy      45.5800  < 2e-16 0.539
#> forest                 0.6216 0.602377 0.016
```

The four super-clusters explain 58% of the variance, against 87% for the
48 units. The variables that separate them best are the access to the
internet and to drinking water, the infant mortality and the GDP per
capita, with more than 79% of their variance explained; the forest area
is not related to them at all. The F statistics and their p-values are
descriptive: the super-clusters are built from the same data, so that
they separate the observations better than random groups would, and the
p-values of the tests are too small.

A k-means clustering of the data into four clusters explains a similar
proportion of their variance, 60%, but its clusters are not organised on
a map. The k-means falls into local optima, which depend on its random
initial prototypes:
[`fit()`](https://generics.r-lib.org/reference/fit.html) draws them ten
times by default (`n_init`) and keeps the best clustering. Here, the ten
starts explain between 56% and 60% of the variance. The [article on the
k-means](https://fabrice-rossi.github.io/yasomi/articles/kmeans.html)
describes its clusters and chooses their number.

``` r

set.seed(1)
kmeans_fit <- fit(kmeans_model(4), X)
kmeans_fit
#> 
#> ── Batch k-means clustering ──
#> 
#> • 4 clusters of 121 observations.
#> • Quantisation error: 7.58618, after 10 iterations (best of 10 starts).
total_variance <- mean(rowSums(scale(X, scale = FALSE)^2))
1 - quantisation_error(kmeans_fit) / total_variance
#> [1] 0.5974001
# the best and the worst of the ten starts
1 - range(kmeans_fit$starts$error) / total_variance
#> [1] 0.5974001 0.5610635
```

Its clusters can be placed on the map: each unit is coloured by the
cluster of most of its countries (`main()` in the formula of `planes`),
the area of its cell proportional to their share, each cluster being
numbered as the super-cluster with which it shares the most countries,
beside the hit map of the super-clusters, with their borders on both.

``` r

shared <- table(kmeans = kmeans_fit$cluster, super = clusters$cluster[som$unit])
matched <- apply(shared, 1, which.max)
group <- factor(matched[kmeans_fit$cluster], levels = 1:4)
super_map <- autoplot(som,
  fill = factor(clusters$cluster, levels = 1:4), borders = clusters$cluster
)
kmeans_map <- autoplot(som,
  type = "components", planes = ~ main(group), data = data.frame(group),
  borders = clusters$cluster
)
(super_map + ggtitle("super-clusters")) +
  (kmeans_map + ggtitle("k-means") + theme(strip.text = element_blank())) +
  plot_layout(guides = "collect") &
  labs(fill = "group") &
  theme(legend.position = "bottom")
```

![Two maps of the 48 units side by side, with the borders of the four
super-clusters: on the left, the hit map coloured by super-cluster, on
the right, each cell coloured by the cluster of the k-means of most of
its countries, its area proportional to their share. The two maps differ
by six units: four units of super-cluster 1 along its border with
super-cluster 2 belong to the second group of the k-means (one at the
top and three in the middle), as one unit of super-cluster 3 in the
middle; one unit of super-cluster 2 at the bottom belongs to the first
group.](clustering_files/figure-html/kmeans-map-1.png)

The k-means and the super-clusters agree but for six units along their
borders: the k-means moves the border between the richest countries and
the next group by about one unit. The groups of the k-means are not
ordered, however: placed on the map of the SOM, they borrow its order.

### Contiguous super-clusters

The units of a super-cluster need not be neighbours on the grid, even if
the organisation of the map makes it likely. With `contiguous = TRUE`,
the hierarchical clustering only merges super-clusters that have
neighbouring units (Murtagh, 1985): each super-cluster is then a
connected region of the map.

``` r

contiguous <- super_cluster(som, k = 4, contiguous = TRUE)
autoplot(contiguous)
```

![The hit map coloured by four contiguous super-clusters. Super-cluster
1 covers the left part of the map, super-cluster 2 a band in its middle,
super-cluster 3 its top right part, and super-cluster 4 five cells of
the bottom right corner.](clustering_files/figure-html/contiguous-1.png)

``` r

table(ward = clusters$cluster, contiguous = contiguous$cluster)
#>     contiguous
#> ward  1  2  3  4
#>    1 19  0  0  0
#>    2  2 10  0  0
#>    3  0  3  8  1
#>    4  0  0  0  5
summary(contiguous)$r_squared
#> [1] 0.5791337
```

Here, the constraint changes the super-clusters but hardly their
quality: the units of the third super-cluster of Ward’s clustering are
spread between three contiguous super-clusters, which explain 57.9% of
the variance instead of 58.1%.

### Gradient fields

The gradient field of Pölzlbauer, Dittenbach and Rauber (2006) shows the
clusters of the map without cutting a tree. Each unit gets an arrow
pointing towards the units whose prototypes are the closest to its own:
the distances between its prototype and those of the other units are
weighted by a Gaussian kernel of width \\\sigma\\ on the grid, and
compared on either side of the unit, along each axis of the map. The
arrows point towards the centres of the clusters, and are long where the
prototypes on one side differ much more than those on the other. They
are drawn over the u-matrix, in shades of grey, light for small
distances; the default width, here \\\sigma = 1\\, is one sixth of the
number of units along the shorter side of the map, as the authors
recommend.

``` r

autoplot(clusters, type = "gradient")
```

![The hexagonal grid of 48 units, the cells in shades of grey from light
(mean distance 1.5) to dark (5), with one black arrow per unit and the
borders of the four super-clusters. The longest arrows are in the left
part of the map, in super-cluster 1, and point towards the light cells
left of the middle; the arrows around the darkest cell, below the
middle, point away from it. The arrows of the units of the edges lie
along the edges, and many arrows of the right part of the map are
short.](clustering_files/figure-html/gradient-1.png)

The arrows of super-cluster 1 converge on the valley of the richer
countries, left of the middle of the map, and those around the darkest
cell, the unit of Ukraine, point away from it. A unit of the edge has no
unit beyond it: the component of its arrow across the edge is 0, and its
arrow lies along the edge.

Turned by a right angle, the arrows become *borderlines*, which draw the
borders between the clusters: the longer and wider the line, the sharper
the border. A larger width smooths the field over more units and keeps
the main borders.

``` r

autoplot(clusters, type = "gradient", form = "borderlines", sigma = 2)
```

![The same grid with orange lines instead of the arrows, centred on the
units and wider when longer, for a kernel of width 2. The longest lines
run down the middle left of the map, vertical, near the border between
super-clusters 1 and 2, and obliquely across the left part of
super-cluster 1; shorter lines run along the border between
super-clusters 2 and 3 and next to super-cluster 4, in the bottom right
corner.](clustering_files/figure-html/borderlines-1.png)

With \\\sigma = 2\\, the sharpest border runs down the map near the
border between super-clusters 1 and 2, and oblique lines inside
super-cluster 1 border the valley of its richest countries, on its
right; the other borders of the super-clusters are weaker.

## Reliability

A map is fitted to a sample of observations: another sample would give
another map, with other super-clusters.
[`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md)
measures how much the map depends on the sample by bootstrap, following
de Bodt, Cottrell and Verleysen (2002). It fits the map to `n_boot`
samples of \\n\\ observations drawn with replacement from the \\n\\
observations of the data (100 by default), assigns all the observations
to the units of each map, and measures:

- the frequency \\f\_{ij}\\ with which two observations \\i\\ and \\j\\
  are neighbours on the maps, their units being at most at a distance
  `radius` apart on the grid (1 by default: the same or adjacent units).
  If the observations were assigned at random to the units, with the
  frequencies \\h_u\\ of the units, two observations would be neighbours
  with the probability \\p = \sum\_{u, v : \delta(u, v) \leq r} h_u
  h_v\\, and \\B f\_{ij}\\ would follow a binomial distribution of
  parameters \\B\\ (the number of samples) and \\p\\. The proportion of
  pairs whose frequency differs significantly from chance (two-sided
  tests at level 5%) measures the reliability of the map as a whole;
- the *stability* of each observation: the mean frequency \\f\_{ij}\\
  over the observations \\j\\ that are its neighbours on the map fitted
  to the whole data, the reference map;
- the errors of the bootstrap maps on the observations of their sample
  (in the bag) and on the others (out of the bag): the quantisation
  error, and the topographic error and the error of Kaski and Lagus,
  which measure how well a map preserves the topology of the data (see
  the [vignette on
  quality](https://fabrice-rossi.github.io/yasomi/articles/quality.md));
- with a function that groups the units of a map into super-clusters,
  the stability of each super-cluster \\C\\ of the reference map: on
  each sample, its largest Jaccard similarity \\\|C \cap D\| / \|C \cup
  D\|\\ with the super-clusters \\D\\ of the bootstrap map, computed on
  the observations of the sample, averaged over the samples (Hennig,
  2007).

``` r

set.seed(42)
reliability <- som_reliability(model, X,
  clusters = function(map) super_cluster(map, k = 4)
)
reliability
#> 
#> ── Reliability of a self-organising map ──
#> 
#> • 100 bootstrap samples; neighbours: units at most 1 apart.
#> • Pairs of observations neighbours by chance: 13%; pairs whose neighbourhood
#>   differs from chance: 89.6%.
#> • Mean stability of the neighbourhoods of the observations: 0.606.
#> • Quantisation error: 2.51 (whole data), 1.468 in the bag and 5.724 out of the
#>   bag (means).
#> • Topographic error: 0.124 (whole data), 0.1446 in the bag and 0.3275 out of
#>   the bag (means).
#> • Kaski-Lagus error: 3.728 (whole data), 3.402 in the bag and 5.361 out of the
#>   bag (means).
#> • Stability of the super-clusters (mean Jaccard similarity): 0.78, 0.54, 0.56,
#>   and 0.85.
```

Two countries are neighbours by chance with a probability of 13% on this
map. The neighbourhoods of 90% of the pairs of countries differ
significantly from chance: the map organises the countries in a
reproducible way. On average, a country stays neighbour of 61% of its
neighbours on the reference map: the neighbourhoods are far from
perfectly stable, as expected from a map of 48 units for 121 countries.
The stability of each country is on the hit map of the reference map:
the cells are coloured by the mean stability of their countries.

``` r

autoplot(reliability)
```

![The hit map of the reference map, the cells coloured by the mean
stability of their countries on a scale from 0 to 1, between 0.41 and
0.80: the most stable units are in the top left and bottom right
corners, the least stable ones in the middle of the map and in the
bottom row.](clustering_files/figure-html/stability-1.png)

``` r

observations <- reliability$observations
head(observations[order(observations$stability), ])
#>                    observation unit stability
#> Uruguay                    119   43 0.3460000
#> Guatemala                   50   14 0.3683333
#> Nepal                       81    7 0.4087500
#> Russian Federation          96   43 0.4220000
#> Albania                      2   28 0.4260000
#> Azerbaijan                   8   21 0.4487500
tapply(observations$stability, clusters$cluster[observations$unit], mean)
#>         1         2         3         4 
#> 0.6250713 0.5676193 0.5505127 0.6834318
```

The least stable countries are mostly upper middle income countries: the
countries of the two middle super-clusters have the least stable
neighbourhoods.

The quantisation errors of the bootstrap maps show the overfitting of a
map with many units: each unit represents a few observations of the
sample precisely, much less precisely the observations left out of it.
The maps also preserve the topology of the observations left out of
their sample less well: the two best matching units of a third of them
are not adjacent (a mean topographic error of 0.33 out of the bag,
against 0.14 in the bag), and the mean error of Kaski and Lagus grows
from 3.4 to 5.4.

``` r

autoplot(reliability, type = "errors")
```

![Three panels of box plots of the errors of the bootstrap maps, in the
bag and out of the bag, each with a dashed line at the error of the
reference map on the whole data. Quantisation error: in the bag between
about 1 and 2.2, around 1.5; out of the bag between about 4.5 and 6.8,
around 5.7; dashed line at 2.5. Topographic error: in the bag between
about 0.04 and 0.27, around 0.14; out of the bag between about 0.15 and
0.51, around 0.33; dashed line at 0.12. Error of Kaski and Lagus: in the
bag between about 2.9 and 3.9, around 3.4; out of the bag between about
4.4 and 6.2, around 5.4; dashed line at
3.7.](clustering_files/figure-html/errors-1.png)

The super-clusters at both ends of the map are stable: those of the
richest countries (1) and of the poorest ones (4) are found again on
almost every bootstrap map, with mean Jaccard similarities of 0.78 and
0.85. The two middle super-clusters are not: their mean similarities are
about 0.55, and they are dissolved (a similarity below 0.5) on more than
30% of the samples. Their border is not well defined by the data, which
change gradually from one to the other.

``` r

autoplot(reliability, type = "clusters")
```

![Box plots of the Jaccard similarities of the four super-clusters with
those of the bootstrap maps, with dashed lines at 0.5 and 0.75. Those of
super-clusters 1 and 4 lie mostly above 0.7, with medians of about 0.80
and 0.90; those of super-clusters 2 and 3 spread between 0.2 and 1, with
medians of about 0.55.](clustering_files/figure-html/jaccard-1.png)

``` r

reliability$clusters
#>   super_cluster   jaccard dissolved
#> 1             1 0.7767963      0.01
#> 2             2 0.5385262      0.36
#> 3             3 0.5575464      0.40
#> 4             4 0.8506487      0.04
```

The stability of the super-clusters helps to choose their number: with
two super-clusters, both are stable; with three or four, only the
super-clusters at the ends of the map are, and with five, only that of
the poorest countries.

``` r

set.seed(42)
stabilities <- lapply(2:5, function(k) {
  som_reliability(model, X,
    n_boot = 50,
    clusters = function(map) super_cluster(map, k = k)
  )
})
for (stability in stabilities) {
  jaccard <- format(stability$clusters$jaccard, digits = 2)
  cat(nrow(stability$clusters), "super-clusters:", jaccard, "\n")
}
#> 2 super-clusters: 0.88 0.74 
#> 3 super-clusters: 0.72 0.46 0.73 
#> 4 super-clusters: 0.76 0.52 0.55 0.87 
#> 5 super-clusters: 0.42 0.55 0.58 0.64 0.88
```

On the hit maps of the reference maps, each unit coloured by the mean
Jaccard similarity of its super-cluster:

``` r

jaccard_maps <- lapply(seq_along(stabilities), function(i) {
  reference <- stabilities[[i]]$reference
  groups <- super_cluster(reference, k = i + 1)$cluster
  found <- stabilities[[i]]$clusters
  jaccard <- found$jaccard[match(groups, found$super_cluster)]
  autoplot(reference, fill = jaccard, borders = groups) +
    ggtitle(paste(i + 1, "super-clusters"))
})
## the similarities range from 0 to 1
jaccard_maps <- share_scales(jaccard_maps, limits = list(fill = c(0, 1)))
wrap_plots(jaccard_maps, guides = "collect") &
  labs(fill = "Jaccard") &
  theme(legend.position = "bottom")
```

![Four hit maps of the reference map, for 2, 3, 4 and 5 super-clusters,
with the borders of the super-clusters, each cell coloured by the mean
Jaccard similarity of its super-cluster, from dark purple (0) to yellow
(1). With two super-clusters, the left one is light green (0.88), the
right one green (0.74). With three, the left and right super-clusters
are green (0.72 and 0.73), the middle one dark teal (0.46). With four,
the left and bottom right super-clusters are light green (0.76 and
0.87), the two middle ones teal (0.52 and 0.55). With five, the left
super-cluster is split, its top part dark blue (0.42), and only the
bottom right one stays light green
(0.88).](clustering_files/figure-html/jaccard-k-maps-1.png)

The super-cluster of the poorest countries, at the bottom right, stays
stable whatever their number; the others lose their stability as they
are split, the borders between them moving from one bootstrap map to
another.

## The size of the map

The reliability also guides the choice of the size of the map, the
number of its units.
[`glance()`](https://generics.r-lib.org/reference/glance.html)
summarises the reliability in one row; we compare hexagonal maps of 6 to
80 units, with their default radii.

``` r

set.seed(42)
sizes <- list(c(3, 2), c(4, 3), c(6, 4), c(8, 6), c(10, 8))
size_reliability <- lapply(sizes, function(dims) {
  grid <- som_grid(dims[1], dims[2], topology = "hexagonal")
  som_reliability(som_model(grid), X,
    clusters = function(map) super_cluster(map, k = 4)
  )
})
units <- sapply(sizes, prod)
comparison <- do.call(rbind, Map(function(reliability, units) {
  cbind(units = units, glance(reliability))
}, size_reliability, units))
summary <- t(comparison[-(1:3)])
colnames(summary) <- paste(comparison$units, "units")
print(summary, digits = 3)
#>                               6 units 12 units 24 units 48 units 80 units
#> chance                        0.65798   0.4001   0.2297    0.129   0.0837
#> significant                   0.90854   0.9107   0.9072    0.898   0.8782
#> stability                     0.91673   0.8264   0.7140    0.619   0.5616
#> quantisation_error            6.43867   5.1539   3.6343    2.548   1.6897
#> quantisation_error_in_bag     6.09951   4.4085   2.9342    1.659   0.9324
#> quantisation_error_out_of_bag 8.09867   7.0086   6.2302    5.723   5.3200
#> topographic_error             0.00000   0.0579   0.0744    0.132   0.2314
#> topographic_error_in_bag      0.00496   0.0884   0.1152    0.132   0.0910
#> topographic_error_out_of_bag  0.00634   0.1110   0.1905    0.291   0.3205
#> kaski_lagus_error             5.50968   4.8066   4.3080    3.815   3.5911
#> kaski_lagus_error_in_bag      5.46443   4.8411   4.1404    3.410   2.5785
#> kaski_lagus_error_out_of_bag  5.89910   5.5090   5.2464    5.195   4.9071
#> jaccard                       0.65912   0.6492   0.6834    0.658   0.5814
```

A larger map quantises the data more precisely, but the gap between the
errors in and out of the bag grows with the number of units: from 2 with
6 units to more than 4 with 48 or 80 units. Out of the bag, the
topographic error grows with the size of the map too: the two best
matching units of the countries left out of the samples are almost
always adjacent on the smallest map (0.6% of them with 6 units), but not
for a third of them on the largest one (0.32 with 80 units); in the bag,
it stays below 0.14. The error of Kaski and Lagus decreases with the
size of the map, more slowly out of the bag (from 5.9 to 4.9) than in
the bag (from 5.5 to 2.6). The neighbourhoods of all the maps differ
from chance for about 90% of the pairs of countries, and their stability
decreases with the size of the map, more slowly than the probability to
be neighbours by chance. The super-clusters are the most stable with 24
units, and the least stable with 80 units. No size is the best by all
these measures: a small map gives a reliable but coarse summary of the
data, a large one a precise but less reproducible one. Maps of 12 to 48
units are a reasonable compromise here, 121 countries.

The errors of the bootstrap maps, in and out of the bag, show the gap
growing with the size:

``` r

size_errors <- do.call(rbind, Map(function(reliability, units) {
  errors <- reliability$errors
  rbind(
    data.frame(
      units = units, measure = errors$measure, sample = "in the bag",
      error = errors$in_bag
    ),
    data.frame(
      units = units, measure = errors$measure, sample = "out of the bag",
      error = errors$out_of_bag
    )
  )
}, size_reliability, units))
ggplot(size_errors, aes(factor(units), error, fill = sample)) +
  geom_boxplot(outlier.size = 0.5) +
  facet_wrap(vars(measure), scales = "free_y") +
  labs(x = "units", y = NULL, fill = NULL) +
  theme(legend.position = "bottom", legend.box = "vertical")
```

![Three panels of box plots of the errors of the bootstrap maps against
the number of units, 6, 12, 24, 48 and 80, in the bag in red and out of
the bag in blue. Kaski and Lagus' error: in the bag from about 5.5 with
6 units to 2.6 with 80, out of the bag from 5.9 to 4.9. Quantisation
error: in the bag from about 6 to 0.9, out of the bag from 8.1 to 5.3.
Topographic error: almost 0 in and out of the bag with 6 units; in the
bag around 0.1 for the other sizes; out of the bag growing from 0.1 with
12 units to 0.31 with
80.](clustering_files/figure-html/sizes-errors-1.png)

## A very large map

A map with many more units than observations is an *emergent* SOM
(Ultsch, 2003a). It does not cluster the data into its units: most of
its units are empty, and their prototypes interpolate between the
observations, so that its u-matrix draws the structure of the data as a
landscape, with valleys of similar observations separated by ridges. We
fit two maps of 1000 units, about eight per country, which take about a
second each: one with the default final radius, 0, the other with a
final radius of 3, about the distance between the units of neighbouring
countries on such a grid.

``` r

large <- som_grid(40, 25, topology = "hexagonal")
lookup <- fit(som_model(large), X)
landscape <- fit(som_model(large, min_radius = 3), X)
rbind(
  "final radius 0" = glance(lookup),
  "final radius 3" = glance(landscape)
)
#>                units observations empty_units quantisation_error
#> final radius 0  1000          121         879       1.649521e-12
#> final radius 3  1000          121         883       4.202775e-01
#>                topographic_error kaski_lagus_error      energy
#> final radius 0       0.016528926        0.04815666 0.008185004
#> final radius 3       0.008264463        0.97027762 2.551981534
```

The final radius controls the interpolation. With a final radius of 0,
each country has a unit of its own, whose prototype is the country
itself, and the empty units around it copy this prototype: the Gaussian
neighbourhood decreases so fast that the closest country dominates the
updates of the other units. The map is a lookup table of the countries,
and its u-matrix shows a well at each country, with jumps between them.

``` r

on_units <- function(map) {
  data.frame(large$pts[map$unit, ], income = income)
}
autoplot(lookup, type = "u_matrix") +
  geom_point(aes(x, y, colour = income),
    data = on_units(lookup), inherit.aes = FALSE
  ) +
  scale_colour_brewer(palette = "Reds") +
  theme(legend.position = "bottom", legend.box = "vertical")
```

![The u-matrix of a hexagonal grid of 40 by 25 units, the map with a
final radius of 0, coloured from dark purple (mean distance 0) to yellow
(3), with a point on the unit of each country, coloured by its income
group from light pink (low income) to dark red (high income). The
countries are spread over the whole grid, each one on a dark cell among
lighter ones; high income countries are on the left, low income ones on
the right. A few yellow cells stand near the top right corner, on the
bottom edge left of its middle, and in the lower right
part.](clustering_files/figure-html/large-lookup-1.png)

The full form of the u-matrix draws the distance between each pair of
neighbouring units, rather than the mean distance of each unit. It shows
how far the copies reach: around each country, a dark patch of units
whose prototypes copy it, bounded by the jumps to the copies of the
neighbouring countries, which draw walls between dissimilar countries.

``` r

autoplot(lookup, type = "u_matrix", form = "full") +
  geom_point(aes(x, y, colour = income),
    data = on_units(lookup), inherit.aes = FALSE
  ) +
  scale_colour_brewer(palette = "Reds") +
  theme(legend.position = "bottom", legend.box = "vertical")
```

![The full u-matrix of the map with a final radius of 0: the grid
redrawn with hexagons of half size, the cells of the units alternating
with cells between neighbouring units, coloured by the distance between
their prototypes from dark purple (0) to yellow (6.4), with the
countries as points coloured by income group. Most countries lie in the
middle of a dark hexagonal patch of a few units, separated from the
neighbouring patches by blue cells; lines of teal and green cells, walls
of larger distances, run between some patches, more of them in the right
part of the map, among the lower income countries. The high income
countries of the left edge have no patch. The lightest walls, yellow,
are on the bottom edge left of its middle and near the right
edge.](clustering_files/figure-html/large-lookup-full-1.png)

The gradient field smooths over these walls (Pölzlbauer et al., 2006):
its kernel has a default width of one sixth of the 25 rows, about 4.2
units. It compares the prototypes of many units on either side of each
unit, so that its borderlines ignore the walls around single countries
and draw the borders between groups of countries.

``` r

autoplot(lookup, type = "gradient", form = "borderlines") +
  geom_point(aes(x, y),
    data = on_units(lookup), inherit.aes = FALSE, size = 0.6
  ) +
  theme(legend.position = "bottom", legend.box = "vertical")
```

![The borderlines of the map with a final radius of 0, orange lines
centred on the units, over its u-matrix in shades of grey, with a black
point on the unit of each country. The longest lines draw arcs in the
upper left part of the map and a line down from the top of its middle;
long lines also run across its bottom right
part.](clustering_files/figure-html/large-lookup-borderlines-1.png)

The longest borderlines draw arcs among the high income countries, in
the upper left part of the map, a line down from the top of its middle,
and lines across its bottom right part, among the low income countries:
borders between groups of countries, which the walls around single
countries hid in the u-matrix.

With a final radius of 3, the empty units interpolate between the
countries, which are still represented closely (the quantisation error
is 0.42, against 2.55 for the map of 48 units above), and the u-matrix
becomes a landscape. The high income countries, similar to each other,
lie in a dark valley on the left of the map; the distances are larger
among the poorer countries, on its right.

``` r

autoplot(landscape, type = "u_matrix") +
  geom_point(aes(x, y, colour = income),
    data = on_units(landscape), inherit.aes = FALSE
  ) +
  scale_colour_brewer(palette = "Reds") +
  theme(legend.position = "bottom", legend.box = "vertical")
```

![The u-matrix of the map with a final radius of 3, coloured from dark
purple (0.2) to yellow (1.7), with the countries as points coloured by
income group. The left part of the grid, where the high income countries
are, is dark; the right part, with the lower middle and low income
countries, is lighter. A ring of green cells surrounds a single country
in the middle of the map, and the lightest cells are near the top right
corner and the bottom
edge.](clustering_files/figure-html/large-landscape-1.png)

The smooth form of the u-matrix smooths this landscape: its contours
show the relief, with peaks around the countries whose indicators differ
most from those of their neighbours on the map. It averages the
distances between neighbouring prototypes over a Gaussian of standard
deviation `sigma`, in unit spacings. The default, 0.3, follows the
distances of each pair of neighbours, and on a map of 1000 units for 121
countries each country then sits in a ring of its own: the prototypes
change quickly around the unit of a country, and slowly across the empty
units between two countries. A width of one unit spacing averages over
the neighbours of each unit and shows the landscape. Ukraine is isolated
in the middle of the map, as on the map of 48 units, and the Democratic
Republic of the Congo, Gabon, Tajikistan and Afghanistan stand on the
border.

``` r

isolated <- c(
  "Ukraine", "Gabon", "Congo, Dem. Rep.", "Tajikistan", "Afghanistan"
)
countries_units <- data.frame(
  large$pts[landscape$unit, ],
  country = rownames(X)
)
autoplot(landscape, type = "u_matrix", form = "smooth", sigma = 1) +
  geom_point(aes(x, y),
    data = countries_units, inherit.aes = FALSE, colour = "white",
    size = 0.8
  ) +
  geom_label(aes(x, y, label = country),
    data = countries_units[countries_units$country %in% isolated, ],
    inherit.aes = FALSE, size = 3, hjust = "inward", vjust = "inward"
  ) +
  theme(legend.position = "bottom", legend.box = "vertical")
```

![Filled contours of the u-matrix of the map with a final radius of 3,
smoothed over one unit spacing, from dark purple (0.3 to 0.4) to yellow
(1.3 to 1.4), with a white point on the unit of each country and the
names of five countries. A wide dark valley covers the left half of the
map; a green hill rises around Ukraine, in the middle; the highest peak,
yellow, stands at the right edge, near Tajikistan and Afghanistan, and a
green one at the bottom edge, near Gabon and the Democratic Republic of
the Congo.](clustering_files/figure-html/large-smooth-1.png)

The u-matrix shows the distances between neighbouring prototypes, not
where the countries are. The smoothed data histogram (Pampalk et al.,
2002) spreads each country over several units: it votes for its
`smoothing` closest prototypes, the closest one getting the most votes.
On a map of 1000 units, a country must vote for many units, here 150,
for the votes of neighbouring countries to merge into islands, the
regions of the map where the countries are dense.

``` r

autoplot(landscape, type = "smoothed_hits", smoothing = 150) +
  geom_point(aes(x, y, colour = income),
    data = on_units(landscape), inherit.aes = FALSE
  ) +
  scale_colour_brewer(palette = "Reds") +
  theme(
    legend.position = "bottom", legend.box = "vertical",
    legend.key.width = unit(2, "lines")
  )
```

![The smoothed data histogram of the map with a final radius of 3, with
150 votes per country, coloured from dark purple (0.01) to yellow
(0.26), with the countries as points coloured by income group. Yellow
and green islands cover the left part of the map, where the high income
countries are, the brightest one at the bottom left; two smaller green
islands stand in the middle, among upper middle income countries. Dark
holes surround a single country left of the middle and a few countries
of the right part, which is blue and
teal.](clustering_files/figure-html/large-sdh-1.png)

The high income countries form the largest island, on the left; two
smaller islands of upper middle income countries stand in the middle,
and Ukraine is alone in a hole. The poorer countries, on the right, are
spread out: their votes do not merge.

The P-matrix (Ultsch, 2003a) measures the density of the data at each
prototype: the number of countries within a radius of the prototype, by
default the *Pareto radius* (Ultsch, 2005), the 18th percentile of the
distances between countries, here 3.5.

``` r

attr(p_matrix(landscape), "radius")
#> [1] 3.46461
autoplot(landscape, type = "p_matrix") +
  geom_point(aes(x, y, colour = income),
    data = on_units(landscape), inherit.aes = FALSE
  ) +
  scale_colour_brewer(palette = "Reds") +
  theme(legend.position = "bottom", legend.box = "vertical")
```

![The P-matrix of the map with a final radius of 3, coloured from dark
purple (1 country) to yellow (59), with the countries as points coloured
by income group. The left half of the map, with the high and upper
middle income countries, is green and yellow, the brightest cells just
below the middle of the map; a dark hole surrounds a single country left
of the middle. The right part, with the lower middle and low income
countries, is dark blue and purple, darkest along its top and bottom
edges.](clustering_files/figure-html/large-p-1.png)

The density is high where the high and upper middle income countries
are, and low among the poorer countries, as in the smoothed data
histogram, but more smoothly: each prototype counts all the countries
around it, not only those for which it is among the closest.

The U\*-matrix (Ultsch, 2003b) combines the two: it multiplies the
u-matrix by a factor that is 1 at the mean density, 0 at the largest one
and larger than 1 where the density is low, so that the distances inside
the dense regions shrink and the borders between them stand out.

``` r

autoplot(landscape, type = "u_star_matrix") +
  geom_point(aes(x, y, colour = income),
    data = on_units(landscape), inherit.aes = FALSE
  ) +
  scale_colour_brewer(palette = "Reds") +
  theme(legend.position = "bottom", legend.box = "vertical")
```

![The U\*-matrix of the map with a final radius of 3, coloured from dark
purple (0) to yellow (3), with the countries as points coloured by
income group. A wide dark valley covers the left half of the map, with
the high and upper middle income countries; a green ring surrounds a
single country left of the middle. The right part, with the lower middle
and low income countries, is blue and teal, with yellow cells at the top
right corner and on the bottom
edge.](clustering_files/figure-html/large-u-star-1.png)

Compared with the u-matrix, the valley of the richer countries is darker
and wider, and the region of the poorer countries, where the density is
low, is lighter: the U\*-matrix sets the dense group of the richer
countries apart from the rest of the map, while Ukraine stays in its
ring.

Many countries are on the border of the grid (47 of the 121): the units
of the border have fewer neighbours, which pull their prototypes less
towards the centre of the data, so that they attract the most extreme
observations.

A torus has no border: its opposite edges are glued, so that every unit
has the same neighbourhood, and the edges of its display are an
arbitrary cut. A hexagonal torus needs an even number of rows: we fit a
torus of 40 by 24 units, with the same final radius of 3, and count the
countries on the units of the edges of the display.

``` r

torus <- som_grid(40, 24, topology = "hexagonal", wrap = "both")
round_map <- fit(som_model(torus, min_radius = 3), X)
rbind("sheet" = glance(landscape), "torus" = glance(round_map))
#>       units observations empty_units quantisation_error topographic_error
#> sheet  1000          121         883          0.4202775       0.008264463
#> torus   960          121         842          0.6389532       0.000000000
#>       kaski_lagus_error   energy
#> sheet         0.9702776 2.551982
#> torus         1.2074600 3.337943
on_edges <- function(map) {
  grid <- map$model$grid
  column <- (map$unit - 1) %% grid$xdim + 1
  row <- (map$unit - 1) %/% grid$xdim + 1
  sum(column %in% c(1, grid$xdim) | row %in% c(1, grid$ydim))
}
c(sheet = on_edges(landscape), torus = on_edges(round_map))
#> sheet torus 
#>    47    17
```

The countries are spread evenly over the torus: the units of the edges
of its display are 13% of its units, and hold 14% of the countries. The
torus represents the most extreme countries less closely than the border
of the sheet did: its quantisation error is 0.64, against 0.42, while
its topographic error falls to 0. The high income countries lie in a
valley in the middle of the display; the poorer countries are on both
sides, which meet across the left and right edges, with the highest
ridges near the Democratic Republic of the Congo, on the right, and near
Afghanistan and Tajikistan, on the left.

``` r

autoplot(round_map, type = "u_matrix") +
  geom_point(aes(x, y, colour = income),
    data = data.frame(torus$pts[round_map$unit, ], income = income),
    inherit.aes = FALSE
  ) +
  scale_colour_brewer(palette = "Reds") +
  theme(legend.position = "bottom", legend.box = "vertical")
```

![The u-matrix of the hexagonal torus of 40 by 24 units, coloured from
dark purple (0.3) to yellow (2.2), with the countries as points coloured
by income group. A dark valley with the high income countries runs down
the middle of the display; the lower middle and low income countries are
near its left and right edges. Light green and yellow cells form a ridge
in the upper left part and two peaks in the right part of the
display.](clustering_files/figure-html/torus-landscape-1.png)

The edges of this display are those of the layout of
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md),
and they cut the region of the poorer countries in two.
[`with_shift()`](https://fabrice-rossi.github.io/yasomi/reference/with_shift.md)
moves the units around the torus, so that its display is cut along the
highest ridges of the u-matrix: the cut between two columns, and the cut
between two rows, whose neighbouring prototypes are the most distant on
average. The map itself is unchanged, only its drawing moves; the
positions of the units are those of the shifted grid.

``` r

shifted <- with_shift(round_map)
shifted$model$grid$shift
#> [1] 7 8
autoplot(shifted, type = "u_matrix") +
  geom_point(aes(x, y, colour = income),
    data = data.frame(
      shifted$model$grid$pts[shifted$unit, ],
      income = income
    ),
    inherit.aes = FALSE
  ) +
  scale_colour_brewer(palette = "Reds") +
  theme(legend.position = "bottom", legend.box = "vertical")
```

![The same u-matrix, its units moved by 7 columns to the right and 8
rows up. The low income countries are all in the left third of the
display, the high income countries mostly in a dark valley in its right
third, the middle income countries in between. The highest ridge, in
yellow, is in the upper left part, near the Democratic Republic of the
Congo; lighter ridges follow the left and right edges and cross the
lower left part.](clustering_files/figure-html/torus-shifted-1.png)

The display now reads from left to right, from the low income countries
to the high income ones. Across its left and right edges, which are
glued, the poorest countries meet the richest ones, beyond the ridges
that follow these edges.

A torus suits such a large map, with many more units than countries. On
a small map, it folds the countries, which have no periodic structure:
[`vignette("structures", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/structures.md)
compares sheets, cylinders and tori of several sizes, and shows which
data each prior structure suits.

## References

Anderson, M. J. (2001) A new method for non-parametric multivariate
analysis of variance, *Austral Ecology*, 26(1), 32–46.

Caliński, T. and Harabasz, J. (1974) A dendrite method for cluster
analysis, *Communications in Statistics*, 3(1), 1–27.

de Bodt, E., Cottrell, M. and Verleysen, M. (2002) Statistical tools to
assess the reliability of self-organizing maps, *Neural Networks*,
15(8–9), 967–978.

Hennig, C. (2007) Cluster-wise assessment of cluster stability,
*Computational Statistics & Data Analysis*, 52(1), 258–271.

Murtagh, F. (1985) A survey of algorithms for contiguity-constrained
clustering and related problems, *The Computer Journal*, 28(1), 82–88.

Pampalk, E., Rauber, A. and Merkl, D. (2002) Using smoothed data
histograms for cluster visualization in self-organizing maps, in:
*Artificial Neural Networks — ICANN 2002*, Lecture Notes in Computer
Science 2415, Springer, pp. 871–876.

Pölzlbauer, G., Dittenbach, M. and Rauber, A. (2006) Advanced
visualization of self-organizing maps with vector fields, *Neural
Networks*, 19(6–7), 911–922.

Ultsch, A. (2003a) Maps for the visualization of high-dimensional data
spaces, in: *Proceedings of the Workshop on Self-Organizing Maps (WSOM
2003)*, Kitakyushu, Japan, pp. 225–230.

Ultsch, A. (2003b) U\*-matrix: a tool to visualize clusters in high
dimensional data, Technical Report 36, Department of Mathematics and
Computer Science, University of Marburg, Germany.

Ultsch, A. (2005) Pareto density estimation: a density estimation for
knowledge discovery, in: *Innovations in Classification, Data Science,
and Information Systems*, Springer, pp. 91–100.

Vesanto, J. and Alhoniemi, E. (2000) Clustering of the self-organizing
map, *IEEE Transactions on Neural Networks*, 11(3), 586–600.
