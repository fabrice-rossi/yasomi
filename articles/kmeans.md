# k-means clustering

A k-means is a self-organising map without neighbourhood: each unit is a
cluster, and its prototype depends on its own observations only. yasomi
fits it with the code of its maps. A k-means therefore takes the same
data and the same options as a map: formulas and factors, missing
values, dissimilarities and kernels, robust updates and adaptive weights
of the variables. It only lacks the map itself, so its displays are
charts of its clusters, whose axes name the variables.

This article fits a k-means to the `countries` data, describes its
clusters, chooses their number and compares the results with those of
other packages.

``` r

library(yasomi)
library(ggplot2)
library(patchwork)
```

## The data

`countries` describes 172 countries by 19 indicators of the World Bank.
Four of them are very skewed, and are replaced by their logarithms. 121
countries have all the indicators: the first sections use them. The
names of the regions and of the income groups are shortened for the
displays.

``` r

indicators <- names(countries)[8:26]
skewed <- c("gdp_per_capita", "co2_per_capita", "trade", "infant_mortality")
world <- countries
world[skewed] <- log(world[skewed])
levels(world$region) <- c(
  "East Asia & Pacific", "Europe & Central Asia", "Latin America",
  "Middle East", "North America", "South Asia", "Sub-Saharan Africa"
)
levels(world$income) <- c("low", "lower middle", "upper middle", "high")
complete <- world[complete.cases(world[indicators]), ]
rownames(complete) <- complete$country
```

## Fitting a k-means

[`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md)
specifies the clustering, and
[`fit()`](https://generics.r-lib.org/reference/fit.html) applies it to
the data. The indicators have different units:
`scaling = "unit_variance"` standardises them, as for a map.

``` r

model <- kmeans_model(4, scaling = "unit_variance")
set.seed(1)
km <- fit(model, complete[indicators])
km
#> 
#> ── Batch k-means clustering ──
#> 
#> • 4 clusters of 121 observations.
#> • Quantisation error: 7.58618, after 10 iterations (best of 10 starts).
#> • Scaling: centred variables of unit variance.
```

The result of a k-means depends on its initial prototypes, drawn at
random by the seeding of k-means++.
[`fit()`](https://generics.r-lib.org/reference/fit.html) therefore draws
them ten times and keeps the clustering of lowest quantisation error.
The `starts` component describes the ten starts:

``` r

km$starts
#>       error     loss iterations stable  best
#> 1  7.736078 7.736078          8   TRUE FALSE
#> 2  7.754190 7.754190         15   TRUE FALSE
#> 3  7.820566 7.820566          6   TRUE FALSE
#> 4  7.786827 7.786827          9   TRUE FALSE
#> 5  7.586179 7.586179         10   TRUE  TRUE
#> 6  8.270870 8.270870          5   TRUE FALSE
#> 7  8.113219 8.113219          3   TRUE FALSE
#> 8  7.720289 7.720289          5   TRUE FALSE
#> 9  7.729667 7.729667          7   TRUE FALSE
#> 10 7.623866 7.623866          6   TRUE FALSE
```

Only one of the ten starts reaches the lowest error here: a single start
would most often give a worse clustering.

[`summary()`](https://rdrr.io/r/base/summary.html) measures how well the
clusters separate the countries.

``` r

summary(km)
#> 
#> ── Batch k-means clustering ──
#> 
#> • 4 clusters, with 18, 16, 47, and 40 observations.
#> • Quantisation error: 7.58618, after 10 iterations (stable), best of 10 starts.
#> • Explained variance: 59.7%.
#> • Pseudo-F: 57.87.
#> 
#> Analysis of variance of the variables:
#>                             F  p.value    R2
#> life_expectancy      152.1000  < 2e-16 0.796
#> fertility            126.6000  < 2e-16 0.765
#> infant_mortality     260.1000  < 2e-16 0.870
#> adolescent_fertility 123.2000  < 2e-16 0.759
#> over_65               75.9000  < 2e-16 0.661
#> population_growth      9.3040 1.45e-05 0.193
#> urban                 37.9300  < 2e-16 0.493
#> gdp_per_capita       198.9000  < 2e-16 0.836
#> agriculture          102.1000  < 2e-16 0.724
#> trade                 12.1200 5.76e-07 0.237
#> secondary_enrolment   78.7600  < 2e-16 0.669
#> internet             216.7000  < 2e-16 0.847
#> electricity          131.7000  < 2e-16 0.771
#> drinking_water       190.2000  < 2e-16 0.830
#> health_expenditure    18.0100 1.12e-09 0.316
#> female_labour         14.4600 4.49e-08 0.270
#> co2_per_capita       129.6000  < 2e-16 0.769
#> renewable_energy      44.0100  < 2e-16 0.530
#> forest                 0.5998    0.616 0.015
```

The four clusters explain 60% of the variance of the standardised
indicators. The analysis of variance shows which indicators they
separate: the infant mortality, the access to the internet, the GDP per
capita and the access to drinking water best, with more than 82% of
their variance explained, and the forest area not at all. These
statistics are descriptive, as the clusters are built from the same
data.

## Describing the clusters

### Bars

The default display of a k-means draws one panel per cluster, with one
bar per variable: the difference between the mean of the cluster and the
mean of all the countries, in standard deviations. A bar is pale when
its test value is below 2 in absolute value, that is when the cluster
does not differ clearly from the other countries for this variable.

``` r

autoplot(km)
```

![Four panels of horizontal bars, one per cluster, with the 19
indicators on the vertical axis. Cluster 2, of 16 countries, has the
longest bars: about two standard deviations above the mean for the
fertility, and two below for the access to electricity and to drinking
water. Cluster 3, of 47 countries, has the opposite signs, with shorter
bars. Cluster 1, of 18 countries, has the signs of cluster 2 with bars
about half as long. The bars of cluster 4, of 40 countries, are short,
and half of them are pale.](kmeans_files/figure-html/bars-1.png)

The titles give the sizes of the clusters. Cluster 2 gathers 16
countries far below the mean for the access to electricity, to drinking
water and to the internet, with a high fertility. Cluster 3 is its
opposite: 47 countries with a high GDP per capita and old populations.
Cluster 1 is a milder version of cluster 2, and cluster 4 is close to
the mean for most indicators.

The same display describes the clusters by variables that were not used
to fit them, given in `data`: here the region and the income group of
the countries. Each level of a factor has its bar, the difference
between the share of the level in the cluster and its share among all
the countries.

``` r

autoplot(km, data = complete[c("region", "income")])
```

![Four panels of horizontal bars, one per cluster, with the seven
regions and the four income groups on the vertical axis. In cluster 2,
the bars of Sub-Saharan Africa and of the low income group are the
longest, close to two standard deviations above the mean. In cluster 3,
the bars of Europe and Central Asia and of the high income group are
above the mean. In cluster 1, the bar of the lower middle income group
is the longest, and in cluster 4 that of the upper middle income
group.](kmeans_files/figure-html/bars-factors-1.png)

The four clusters follow the income groups of the World Bank, which were
not used: low income countries of Sub-Saharan Africa in cluster 2, lower
middle income in cluster 1, upper middle income in cluster 4 and high
income in cluster 3.

[`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)
gives the numbers behind the bars, and
[`variable_importance()`](https://fabrice-rossi.github.io/yasomi/reference/variable_importance.md)
measures the role of each variable in the assignment of the countries,
as for a map (see
[`vignette("interpretation", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/interpretation.md)).

``` r

description <- describe_units(km)
head(description[description$group == 2, c(
  "group", "variable", "mean", "overall", "deviation", "test_value"
)])
#>    group             variable       mean   overall deviation test_value
#> 20     2            fertility   4.589525  2.287016 1.8891938   8.078532
#> 21     2 adolescent_fertility 102.771500 35.247653 1.8751150   8.018329
#> 22     2     renewable_energy  71.987500 30.263636 1.7284508   7.391166
#> 23     2          agriculture  24.280796  9.306735 1.6177716   6.917882
#> 24     2     infant_mortality   3.767601  2.264732 1.4466890   6.186302
#> 25     2    population_growth   2.708762  1.207162 0.9277771   3.967342
```

### Profiles, sizes and projection

The `"profiles"` display draws the countries themselves: one line per
country through its standardised indicators, and a thick line through
the means of its cluster.

``` r

autoplot(km, type = "profiles")
```

![Four panels, one per cluster, with the 19 indicators on the vertical
axis. In each panel, thin grey lines go from top to bottom, one per
country, and a thick orange line follows the means of the cluster. The
lines of cluster 2 are spread between one and four standard deviations
below the mean for the access to electricity and to drinking water. The
lines of cluster 3 are tight around its means. One country of cluster 4
is six standard deviations below the mean for the population
growth.](kmeans_files/figure-html/profiles-1.png)

The clusters are not equally compact: the countries of cluster 3 follow
its means closely, while those of cluster 2 differ much in their access
to electricity and to drinking water. The display also shows the
outliers, such as the country of cluster 4 whose population decreases
fast.

The sizes of the clusters can be split by a factor, and the
`"projection"` display places the countries and the prototypes on the
first two principal axes of the data.

``` r

sizes <- autoplot(km, type = "sizes", fill = complete$income) +
  guides(fill = guide_legend(nrow = 2))
projection <- autoplot(km, type = "projection")
sizes + projection & theme(legend.position = "bottom")
```

![On the left, four bars give the sizes of the clusters, 18, 16, 47 and
40 countries, each split by income group. The bar of cluster 3 is almost
entirely high income, that of cluster 4 mostly upper middle income, that
of cluster 1 mostly lower middle income, and that of cluster 2 holds
only low and lower middle income countries. On the right, a scatter plot
of the countries on the first two principal axes, coloured by cluster,
with four numbered discs at the prototypes. The clusters follow each
other along the first axis, which holds 58.8% of the variance: 3, 4, 1
and 2 from left to right.](kmeans_files/figure-html/sizes-1.png)

The four clusters split one gradient, the first principal axis, which
goes from the richest countries to the poorest ones. They are not
separated by gaps: this questions their number.

## Choosing the number of clusters

The quantisation error cannot choose the number of clusters, as it
always decreases when clusters are added, even on countries left out of
the fit.
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
fits the k-means for several numbers of clusters and compares them by
other measures. Its default criterion for a k-means is the average
silhouette width, which compares the distance of each country to those
of its cluster with its distance to those of the closest other cluster.

``` r

set.seed(3)
tuning <- som_tune(model, complete[indicators],
  k = 2:8, measures = c("explained_variance", "pseudo_f")
)
tuning$results[c("k", "criterion", "explained_variance", "pseudo_f")]
#>   k  criterion explained_variance pseudo_f
#> 1 2 -0.4122716          0.4359217 91.96361
#> 2 3 -0.2646067          0.5528675 72.95195
#> 3 4 -0.2478445          0.5963202 57.61123
#> 4 5 -0.2165864          0.6381483 51.14334
#> 5 6 -0.2026610          0.6599672 44.64053
#> 6 7 -0.1756190          0.6822532 40.79604
#> 7 8 -0.1712615          0.7003055 37.72152
```

``` r

autoplot(tuning)
```

![Four panels against the number of clusters, from 2 to 8. The
quantisation error decreases steadily from 10.6 to 5.6, and the
explained variance increases from 0.44 to 0.70. Minus the average
silhouette width is lowest for 2 clusters, at -0.41, jumps to -0.26 for
3 clusters, then increases slowly. The pseudo-F decreases from 92 for 2
clusters to 38 for 8. A circle marks 2 clusters in each
panel.](kmeans_files/figure-html/tune-plot-1.png)

The criterion is minus the silhouette, as
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
minimises. The silhouette and the pseudo-F statistic both prefer two
clusters, and no number of clusters stands out afterwards: the explained
variance increases smoothly. This agrees with the projection: the
countries form a gradient more than separate groups.

[`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md)
asks another question: would the same clusters be found on other
countries? It fits the k-means to bootstrap samples of the countries and
gives, for each cluster, its mean Jaccard similarity with the closest
cluster of each sample. A cluster below 0.5 is not found again, and one
above 0.75 is stable, as a rule of thumb.

``` r

set.seed(4)
stability <- lapply(2:5, function(k) {
  som_reliability(update(model, k = k), complete[indicators], n_boot = 50)
})
for (reliability in stability) {
  print(round(reliability$clusters$jaccard, 2))
}
#> [1] 0.95 0.98
#> [1] 0.94 0.82 0.88
#> [1] 0.55 0.85 0.48 0.79
#> [1] 0.76 0.56 0.53 0.63 0.90
```

``` r

(autoplot(stability[[2]], type = "clusters") + ggtitle("3 clusters")) +
  (autoplot(stability[[3]], type = "clusters") + ggtitle("4 clusters"))
```

![Two panels of box plots of the Jaccard similarities of the clusters
over 50 bootstrap samples, with dashed lines at 0.5 and 0.75. On the
left, for three clusters, the three medians are above 0.8. On the right,
for four clusters, the medians of clusters 2 and 4 are above 0.75, while
the similarities of clusters 1 and 3 spread from 0.2 to 1, with medians
below 0.5.](kmeans_files/figure-html/stability-plot-1.png)

Two and three clusters are stable. With four clusters, two of them are
fragile: in many samples, the k-means cuts the gradient elsewhere. The
description of four clusters above is therefore one reading of the data
among others, whereas the opposition between the poorest countries and
the others is robust. (The clusters are numbered by each fit: the
clusters 1 and 3 of this figure are not those of the previous section.)

## Other data and options

### Missing values

51 countries lack some indicators. The k-means handles them as a map
does: the distances and the means use the observed values only.

``` r

set.seed(1)
km_world <- fit(model, world[indicators])
km_world
#> 
#> ── Batch k-means clustering ──
#> 
#> • 4 clusters of 172 observations.
#> • Quantisation error: 7.54326, after 11 iterations (best of 10 starts).
#> • Scaling: centred variables of unit variance.
with_all <- km_world$cluster[complete.cases(world[indicators])]
table(all = with_all, complete = km$cluster)
#>    complete
#> all  1  2  3  4
#>   1 17  0  0  1
#>   2  1  0  4 39
#>   3  0 16  0  0
#>   4  0  0 43  0
```

The clusters are numbered differently, but 115 of the 121 complete
countries stay together.
[`som_impute()`](https://fabrice-rossi.github.io/yasomi/reference/som_impute.md)
fills the missing values from the prototypes.

### Outliers and weights of the variables

The `algorithm` of a k-means is that of a map,
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md).
Its robust updates limit the influence of the outliers, and give each
country a robust weight, small for an outlier.

``` r

set.seed(1)
robust <- fit(
  update(model, algorithm = som_batch(robust = TRUE)), complete[indicators]
)
head(sort(setNames(robust$robust_weights, complete$country)), 4)
#> Afghanistan     Ukraine     Albania     Algeria 
#>   0.7987384   0.8137935   1.0000000   1.0000000
```

These data have few outliers: two countries only have a weight below 1.

The adaptive weights give more weight to the variables that the clusters
organise well.

``` r

set.seed(1)
adaptive <- fit(
  update(model, algorithm = som_batch(adaptive = TRUE)), complete[indicators]
)
autoplot(adaptive, type = "weights", form = "bars")
```

![Horizontal bars of the shares of the 19 indicators in the dispersion
of the weighted data, sorted, with a dashed line at the equal share. The
infant mortality, the internet, the GDP per capita and the access to
drinking water have the largest shares, up to twice the equal share. The
forest area, the female labour, the population growth and the trade have
the smallest ones, less than half of
it.](kmeans_files/figure-html/adaptive-1.png)

The weights follow the analysis of variance of the first section: the
indicators that the clusters separate best weigh most.

The sparse weights go further, and leave out the variables that the
clusters do not separate more than chance, such as noise variables
(`som_adaptive(sparse = TRUE)`). The best of the starts selects the
variables, then a k-means of the variables kept, with equal weights, is
fitted from new starts. Each start may select other variables, so that
[`fit()`](https://generics.r-lib.org/reference/fit.html) warns when
there are fewer than five of them.

``` r

set.seed(1)
sparse <- fit(
  update(model, algorithm = som_batch(adaptive = som_adaptive(sparse = TRUE))),
  complete[indicators]
)
sparse$sparse$views[!sparse$sparse$views$kept, ]
#>             view  kept     ratio
#> 16 female_labour FALSE 0.8910158
#> 19        forest FALSE 0.5796236
```

Here, it leaves out two indicators: the forest area, which the analysis
of variance already showed unrelated to the clusters, and the female
labour.

### Factors and dissimilarities

A data frame with factors is coded as for a map (see
[`vignette("mixed-data", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/mixed-data.md)),
and a formula selects and transforms the variables.

``` r

set.seed(1)
mixed <- fit(
  model, ~ life_expectancy + fertility + gdp_per_capita + region,
  data = complete
)
tidy(mixed)[1:6]
#>   cluster size life_expectancy fertility gdp_per_capita
#> 1       1   40        79.31317  1.463250      10.681740
#> 2       2   25        64.37432  4.341296       8.242926
#> 3       3   21        80.91108  1.535833      10.741796
#> 4       4   35        72.90787  2.211829       9.382479
#>   region_East Asia & Pacific
#> 1                  0.0000000
#> 2                  0.0000000
#> 3                  0.3333333
#> 4                  0.2000000
```

[`fit()`](https://generics.r-lib.org/reference/fit.html) also takes
dissimilarities, a list of them, a kernel, a Nyström approximation or
principal coordinates. The prototypes of a k-means of dissimilarities
are not vectors: its clusters are described by the variables given in
`data`.

``` r

manhattan <- dist(scale(complete[indicators]), method = "manhattan")
set.seed(1)
km_manhattan <- fit(kmeans_model(4), manhattan)
shown <- c(
  "life_expectancy", "fertility", "gdp_per_capita", "internet",
  "electricity", "drinking_water"
)
autoplot(km_manhattan, data = complete[shown])
```

![Four panels of horizontal bars, one per cluster of a k-means of
Manhattan distances, with six indicators on the vertical axis. A cluster
of 16 countries is about two standard deviations below the mean for the
access to electricity and to drinking water, and a cluster of 47
countries is above the mean for the GDP per capita and the
internet.](kmeans_files/figure-html/dissimilarities-1.png)

## Interactive displays

[`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md)
and
[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
draw the same charts as interactive figures. In the figure below, the
tooltip of a bar gives the mean of the cluster, the overall mean and the
test value, and the variable under the pointer is outlined in every
cluster.

``` r

som_girafe(km)
```

## Other packages

[`stats::kmeans()`](https://rdrr.io/r/stats/kmeans.html) and flexclust
fit the same algorithm. From the same initial prototypes, the three
implementations give the same clusters:

``` r

X <- scale(complete[indicators])
set.seed(5)
start <- X[sample(nrow(X), 4), ]
ours <- fit(kmeans_model(4, init = start), X)
base <- kmeans(X, centers = start, algorithm = "Lloyd", iter.max = 100)
flex <- flexclust::kcca(X, k = start, family = flexclust::kccaFamily("kmeans"))
all.equal(unname(ours$prototypes), unname(base$centers))
#> [1] TRUE
table(yasomi = ours$cluster, flexclust = flexclust::clusters(flex))
#>       flexclust
#> yasomi  1  2  3  4
#>      1 36  0  0  0
#>      2  0 46  0  0
#>      3  0  0 17  0
#>      4  0  0  0 22
```

The packages differ by what surrounds the algorithm.

- **stats** fits complete numerical data, by default with the algorithm
  of Hartigan and Wong, which often reaches a lower error than Lloyd’s
  from the same start.
- **flexclust** (Leisch, 2006) fits other centroids and distances
  (k-medians, angles, user-defined families), neural gas and hard
  competitive learning. It draws the centroids as bars against the
  overall means, as the `"bars"` display here, and has shadow and
  stripes plots of the distances to the centroids. It chooses the number
  of clusters by repeated fits (`stepFlexclust()`) and by bootstrap
  (`bootFlexclust()`).
- **yasomi** fits the k-means to the data of its maps: weighted
  observations, missing values, factors and formulas, dissimilarities
  and kernels, with robust updates and adaptive weights. It describes
  the clusters by test values, also for variables left out of the fit,
  and measures the stability of each cluster by bootstrap. A k-means and
  a map of the same data are fitted and described by the same functions,
  which makes their comparison direct.

## References

Hennig, C. (2007) Cluster-wise assessment of cluster stability,
*Computational Statistics & Data Analysis*, 52(1), 258–271.

Leisch, F. (2006) A toolbox for k-centroids cluster analysis,
*Computational Statistics & Data Analysis*, 51(2), 526–544.

Rousseeuw, P. J. (1987) Silhouettes: a graphical aid to the
interpretation and validation of cluster analysis, *Journal of
Computational and Applied Mathematics*, 20, 53–65.
