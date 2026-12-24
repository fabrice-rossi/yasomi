# The French départements at the presidential election of 2022

This article studies a single data set with most of the methods of
yasomi, as SOMbrero did with its data on the presidential election of
2002: the 96 départements of metropolitan France at the first round of
the presidential election of 10 April 2022. `departements` describes
them by the results of the election and by 107 indicators of INSEE in
eleven groups, all at the date of the election (see
[`?departements`](https://fabrice-rossi.github.io/yasomi/reference/departements.md)
for the sources and their dates); `departements_variables` describes its
columns, and `departements_adjacency` gives the pairs of neighbouring
départements. The maps are trained on the indicators alone, and the
votes describe them afterwards: how far do the social and economic
structure of the départements and their votes go together?

``` r

library(yasomi)
library(ggplot2)
```

## The data

The indicators are shares of a population, rates, means, ratios and
intensities per inhabitant, in eleven groups:

``` r

variables <- departements_variables
table(variables$group)
#> 
#> identification       election     demography     households       activity 
#>              7             16             14             11              6 
#>    occupations      commuting      education        housing         income 
#>              8              7              8             14             12 
#>        economy     facilities        tourism 
#>             14             10              3
```

Six indicators are intensities, skewed towards large values: the density
(from 15 inhabitants per km² in the Lozère to 20,000 in Paris), the jobs
per 100 employed residents, and the business creations, hotel rooms,
campsite pitches and other tourist accommodations per 1,000 inhabitants.
They are replaced by the logarithm of 1 plus their value
([`log1p()`](https://rdrr.io/r/base/Log.html)) rather than by their
logarithm, which would be infinite for the Hauts-de-Seine, without any
campsite pitch. The 1 is negligible for the large values and only
dampens the differences between the smallest ones, of a few
accommodations per 1,000 inhabitants. The map then scales all the
indicators (`scaling = "unit_variance"`). Several groups hold the shares
of a partition: the age classes, the diplomas, the socio-professional
categories, the sectors of the salaried jobs. These shares sum to 100,
so they are negatively correlated by construction (a département with
many old persons has fewer young ones), and each of them is given by the
others: the data are compositional. The map treats them as any other
indicators, a partition of K classes counting as K variables, a weight
that the adaptive weights of the groups balance below.

``` r

indicators <- variables$variable[
  !variables$group %in% c("identification", "election")
]
X <- departements[indicators]
intensities <- c(
  "density", "job_ratio", "business_creations", "hotel_rooms",
  "campsite_pitches", "other_accommodation"
)
X[intensities] <- log1p(X[intensities])
rownames(X) <- departements$name
```

Each département is weighted by its population, so that the map
describes the inhabitants rather than the territory: Paris (2.1 million
inhabitants) weighs 28 times the Lozère (76,000). The weights are
divided by their mean, so that they sum to 96. This changes nothing in
the map, but the test values of the descriptions below are then those of
96 départements, not of 66 million inhabitants.

``` r

weights <- departements$population / mean(departements$population)
range(weights)
#> [1] 0.1115369 3.8153007
```

The votes are shares: the abstentions of the registered voters, and the
votes of each candidate of the votes cast (the *suffrages exprimés*,
without the blank and invalid votes). In metropolitan France, Emmanuel
Macron came first, ahead of Marine Le Pen and Jean-Luc Mélenchon:

``` r

election <- variables$variable[variables$group == "election"]
candidates <- setdiff(
  election, c("registered", "abstentions", "blank", "invalid")
)
cast <- rowSums(departements[candidates])
votes <- data.frame(
  abstention = 100 * departements$abstentions / departements$registered,
  100 * departements[candidates] / cast
)
round(100 * colSums(departements[candidates]) / sum(cast), 1)
#>       arthaud       roussel        macron      lassalle        le_pen 
#>           0.6           2.3          27.8           3.2          23.5 
#>       zemmour     melenchon       hidalgo         jadot      pecresse 
#>           7.1          21.5           1.7           4.6           4.8 
#>        poutou dupont_aignan 
#>           0.8           2.1
```

## A map of the indicators

[`suggest_grid()`](https://fabrice-rossi.github.io/yasomi/reference/suggest_grid.md)
proposes about 5 √96 ≈ 49 units, two départements per unit; a hexagonal
grid of 7 × 5 units leaves about three in each:

``` r

grid <- som_grid(7, 5, topology = "hexagonal")
model <- som_model(grid, scaling = "unit_variance")
map <- fit(model, X, weights = weights)
glance(map)
#>   units observations empty_units quantisation_error topographic_error
#> 1    35           96           3           12.59925         0.1692832
#>   kaski_lagus_error   energy
#> 1          10.03895 15.29192
```

The codes of the départements are written in the cells of their units,
four on a line. The most populous départements have units of their own:
Paris (`75`) and the départements around it, the Nord (`59`), the
Bouches-du-Rhône (`13`), the Rhône (`69`), the Gironde (`33`) and the
Haute-Garonne (`31`), while rural départements share a few units, in the
left column:

``` r

## the labels of the observations of each unit, a few on each line
unit_text <- function(grid, units, labels, per_line = 4) {
  text <- tapply(labels, factor(units, seq_len(grid$size)), function(x) {
    lines <- split(x, ceiling(seq_along(x) / per_line))
    paste(vapply(lines, paste, "", collapse = " "), collapse = "\n")
  })
  data.frame(grid$pts, label = ifelse(is.na(text), "", text))
}
autoplot(grid) +
  geom_text(aes(x, y, label = label),
    data = unit_text(grid, map$unit, departements$code),
    size = 2.6, lineheight = 0.9, inherit.aes = FALSE
  )
```

![The hexagonal grid of 7 by 5 units with the codes of the départements
written in the cells of their units. The top left unit holds twelve
rural départements of the Massif central and of the south-west (07, 12,
15, 19, ...), the first unit of the middle row fifteen départements of
the centre and of the north-east (03, 16, 18, 36, ...). The right column
holds the départements of the Paris region, one or two per unit (75, 92,
78, 94, 95, 93, 77 and 91), and the large cities have units of their own
in the top rows (13, 33, 31, 69). Three units are
empty.](departements_files/figure-html/labels-1.png)

The component planes show how a few indicators vary across the map: the
density, the share of executives and the median standard of living are
highest in the top right corner, the Paris region; the shares of manual
workers and of the persons aged 65 to 79 on the left, the unemployment
in the bottom corners:

``` r

autoplot(map,
  type = "components",
  variables = c(
    "density", "executives", "workers", "age_65_79", "median_income",
    "unemployment"
  )
)
```

![Six component planes of the hexagonal grid, for the density, the
executives, the workers, the persons aged 65 to 79, the median income
and the unemployment, coloured from dark purple (minimum) to yellow
(maximum). The density, the executives and the median income are highest
in the top right corner and along the right column, and lowest on the
left; the workers are highest in the bottom left corner and lowest at
the top right; the persons aged 65 to 79 highest at the top left and
lowest at the bottom right; the unemployment highest in the bottom right
unit and in the bottom left
corner.](departements_files/figure-html/components-1.png)

The full u-matrix (`form = "full"`) shows the distance between the
prototypes of each pair of neighbouring units, in a cell between them,
and the mean distance of each prototype to its neighbours, in the cells
of the units drawn at half size. The largest distances isolate Paris,
from the Rhône (20) and the Hauts-de-Seine (16), and divide the Paris
region: the Seine-Saint-Denis (`93`) is far from the Seine-et-Marne and
the Essonne (`77`, `91`). Elsewhere, the distances go from 3 to 9: the
units of the Mediterranean départements, in the middle of the top row,
are a little apart from their neighbours (7 to 9), and no border
separates the rest of the left half of the map, where the units are
close to each other.

``` r

autoplot(map, type = "u_matrix", form = "full")
```

![The hexagonal grid in its full form: small cells for the units,
coloured by the mean distance of their prototype to those of their
neighbours, and cells between neighbouring units, coloured by the
distance between their prototypes, from 3 (dark purple) to 20 (yellow).
Paris is in the top right corner, the Rhône to its left in the second
row, the Hauts-de-Seine below Paris and the Seine-Saint-Denis in the
bottom right corner. The cell between Paris and the Rhône is yellow, and
two cells are light green: between Paris and the Hauts-de-Seine, and
between the Seine-Saint-Denis and its left neighbour. The cells of the
right column and of the bottom right corner are blue-green. The left and
the middle of the map are dark, with slightly lighter cells around the
Mediterranean units, in the middle of the top row, and the darkest cells
in the middle row.](departements_files/figure-html/u-matrix-1.png)

## Super-clusters and the map of France

The prototypes are grouped by a hierarchical clustering
([`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md),
see
[`vignette("clustering")`](https://fabrice-rossi.github.io/yasomi/articles/clustering.md)).
The variance explained grows steadily with the number of super-clusters,
without a clear elbow; six of them explain 57% of it:

``` r

clusters <- super_cluster(map, k = 6)
autoplot(clusters, type = "variance")
```

![A line plot of the explained variance against the number of
super-clusters, from 1 to 20. It rises to 0.27 with two super-clusters,
0.51 with five, 0.57 with six (circled in orange), 0.71 with ten and
0.83 with twenty, ever more slowly but without a clear elbow. A dashed
horizontal line at 0.88 marks the variance explained by the 35
units.](departements_files/figure-html/variance-1.png)

``` r

autoplot(clusters)
```

![The hexagonal grid with the cells of the units drawn with areas
proportional to their numbers of départements and coloured by
super-cluster, with thick borders between the super-clusters.
Super-cluster 1 (red) holds the two top rows of the left half,
super-cluster 5 (blue) the lower left part, super-cluster 4 (cyan) the
middle, and super-clusters 2, 3 and 6, of small units, the right part: 3
in the top right corner, 2 below it, 6 along the right side down to the
bottom right corner. The largest cells are the top left unit, in red,
and the first unit of the middle row, in
blue.](departements_files/figure-html/clusters-1.png)

The map of France of the maps package shows where the super-clusters
are. They were found from the indicators alone, without the position of
the départements, but they are mostly in one piece: the south and the
west (1), the north, the east and the centre (5), the large cities and
some départements around Paris (4), Paris (3), the Rhône and the
Hauts-de-Seine (2), and the other départements of the Île-de-France (6).

``` r

outlines <- map_data("france")
## four names of the maps package are written differently
spelling <- c(
  "Cote-Dor" = "Cote-d'Or", "Cotes-Darmor" = "Cotes-d'Armor",
  "Corse du Sud" = "Corse-du-Sud", "Val-Doise" = "Val-d'Oise"
)
outlines$name <- ifelse(outlines$region %in% names(spelling),
  spelling[outlines$region], outlines$region
)
departement <- match(outlines$name, departements$name)
ward_groups <- clusters$cluster[map$unit]
outlines$super_cluster <- factor(ward_groups)[departement]
ggplot(outlines, aes(long, lat, group = group, fill = super_cluster)) +
  geom_polygon(colour = "white", linewidth = 0.2) +
  coord_quickmap() +
  labs(fill = "super-cluster") +
  theme_void()
```

![A map of metropolitan France with its départements coloured by
super-cluster. Super-cluster 1 (red) covers the south and the west: the
coasts of Brittany, the Vendée and the Charente-Maritime, the
south-west, the Massif central, the southern Alps, the Mediterranean and
Corsica. Super-cluster 5 (blue) covers the north, the east and the
centre, from Normandy and the Hauts-de-France to Lorraine, Burgundy and
the Limousin. Super-cluster 4 (cyan) marks the départements of large
cities, such as the Gironde, the Haute-Garonne, the Loire-Atlantique,
the Ille-et-Vilaine, the Isère, the Haute-Savoie and Alsace, and four
départements near Paris; the Rhône (2) and the Île-de-France (3 for
Paris, 6 around it) form the
others.](departements_files/figure-html/france-1.png)

The six super-clusters are connected regions of the map, although the
clustering of the prototypes ignores the grid: this is a sign that the
map preserves the topology of the data, as a fold of the map would split
a super-cluster between distant units.

Contiguous super-clusters (`contiguous = TRUE`) use the grid otherwise.
They segment the map into regions, as Murtagh (1995) proposed for
interpreting a map, by a contiguity-constrained clustering (Murtagh,
1985): every merge of the tree joins groups of units that are neighbours
on the map, so that every cut of the tree gives connected regions. It is
a different hierarchy, not a correction of the unconstrained one, and
its super-clusters can differ even when the unconstrained ones are
connected: one merge of the unconstrained tree between groups that are
not neighbours suffices. Here, one of the 34 merges joined such groups.
The Nord (`59`), in the bottom row, joined the units of the
Pas-de-Calais and of the Aisne, the Ardennes, the Aube and the Somme, at
the left end of the row, before the unit that separates it from them
(`54 57 76 90`):

``` r

## the merges of the tree between groups of units that are not neighbours
edges <- grid_edges(grid)
neighbours <- matrix(FALSE, grid$size, grid$size)
neighbours[cbind(c(edges$from, edges$to), c(edges$to, edges$from))] <- TRUE
merges <- clusters$tree$merge
merged <- list()
for (step in seq_len(nrow(merges))) {
  sides <- lapply(merges[step, ], function(j) if (j < 0) -j else merged[[j]])
  merged[[step]] <- unlist(sides)
  if (!any(neighbours[sides[[1]], sides[[2]]])) {
    cat("merge", step, "of", nrow(merges), "\n")
    for (units in sides) {
      cat("  units", units, ":", departements$code[map$unit %in% units], "\n")
    }
  }
}
#> merge 18 of 34 
#>   units 32 : 59 
#>   units 29 30 : 02 08 10 62 80
```

The constrained tree makes the same first 17 merges; the Nord joins the
group of the unit between them later, and the next merges differ: the
first units of the third and fourth rows (`03 16 18 36 ...` and
`53 72 79`) join the south and the west rather than the north and the
east, and these two regions then merge before the Mediterranean joins
them. Numbered as the Ward super-clusters they overlap most, the six
contiguous super-clusters differ in the first one: the Mediterranean
départements form a super-cluster of their own, as the full u-matrix
suggested, and the rest of the south and the west joins the north, the
east and the centre (5). They explain as much of the variance:

``` r

contiguous <- super_cluster(map, k = 6, contiguous = TRUE)
contiguous_groups <- contiguous$cluster[map$unit]
overlaps <- table(contiguous = contiguous_groups, ward = ward_groups)
overlaps
#>           ward
#> contiguous  1  2  3  4  5  6
#>          1 26  0  0  0 38  0
#>          2 10  0  0  0  0  0
#>          3  0  2  0  0  0  0
#>          4  0  0  1  0  0  0
#>          5  0  0  0 13  0  0
#>          6  0  0  0  0  0  6
## each contiguous super-cluster takes the number of the Ward super-cluster
## it overlaps most, so that the colours of the maps below match
matching <- apply(overlaps, 1, which.max)
c(
  ward = summary(clusters)$r_squared,
  contiguous = summary(contiguous)$r_squared
)
#>       ward contiguous 
#>  0.5704736  0.5744820
```

``` r

## maps of France side by side, one per partition, given as the
## super-cluster of each département
france_partitions <- function(...) {
  partitions <- list(...)
  panels <- do.call(rbind, lapply(names(partitions), function(name) {
    data.frame(outlines,
      partition = name,
      group_of = factor(partitions[[name]], 1:6)[departement]
    )
  }))
  panels$partition <- factor(panels$partition, names(partitions))
  ggplot(panels, aes(.data$long, .data$lat,
    group = .data$group, fill = .data$group_of
  )) +
    geom_polygon(colour = "white", linewidth = 0.1) +
    facet_wrap(vars(.data$partition)) +
    coord_quickmap() +
    labs(fill = "super-cluster") +
    theme_void() +
    theme(strip.text = element_text(margin = margin(4, 4, 4, 4)))
}
france_partitions(Ward = ward_groups, contiguous = matching[contiguous_groups])
```

![Two maps of France side by side, the départements coloured by
super-cluster: on the left those of Ward's criterion, as on the previous
map; on the right the contiguous super-clusters, numbered as the Ward
super-clusters they overlap most. On the right, the Mediterranean
départements and Corsica alone form super-cluster 1 (red), and the rest
of the south and the west joins the north, the east and the centre in
super-cluster 5 (blue), which covers most of France; the other
super-clusters are the same on both
maps.](departements_files/figure-html/contiguous-france-1.png)

How reliable are they?
[`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md)
fits the model to bootstrap samples of the départements, drawn with
their weights, and compares the super-clusters of the maps with those of
the whole data by their Jaccard similarity (de Bodt, Cottrell and
Verleysen, 2002; Hennig, 2007; see
[`vignette("clustering")`](https://fabrice-rossi.github.io/yasomi/articles/clustering.md)):

``` r

set.seed(42)
reliabilities <- lapply(2:6, function(k) {
  som_reliability(model, X,
    n_boot = 50, weights = weights,
    clusters = function(map) super_cluster(map, k = k)
  )
})
for (reliability in reliabilities) {
  jaccard <- format(reliability$clusters$jaccard, digits = 2)
  cat(nrow(reliability$clusters), "super-clusters:", jaccard, "\n")
}
#> 2 super-clusters: 0.94 0.61 
#> 3 super-clusters: 0.87 0.54 0.64 
#> 4 super-clusters: 0.76 0.56 0.39 0.74 
#> 5 super-clusters: 0.68 0.37 0.50 0.44 0.81 
#> 6 super-clusters: 0.48 0.37 0.65 0.42 0.45 0.77
```

On maps of France, each département is coloured by the mean Jaccard
similarity of its super-cluster on the reference map:

``` r

partitions <- paste(2:6, "super-clusters")
stability <- do.call(rbind, lapply(reliabilities, function(reliability) {
  found <- reliability$clusters
  reference <- reliability$reference
  groups <- super_cluster(reference, k = nrow(found))$cluster[reference$unit]
  jaccard <- found$jaccard[match(groups, found$super_cluster)]
  data.frame(outlines,
    partition = factor(partitions[nrow(found) - 1], partitions),
    jaccard = jaccard[departement]
  )
}))
ggplot(stability, aes(long, lat, group = group, fill = jaccard)) +
  geom_polygon(colour = "white", linewidth = 0.1) +
  facet_wrap(vars(partition), nrow = 2) +
  scale_fill_viridis_c("Jaccard", limits = c(0, 1)) +
  coord_quickmap() +
  theme_void() +
  theme(strip.text = element_text(margin = margin(4, 4, 4, 4)))
```

![Five maps of France, for 2 to 6 super-clusters, the départements
coloured by the mean Jaccard similarity of their super-cluster, from
dark purple (0) to yellow (1). With two super-clusters, most of France
is yellow (0.94), the Paris region and the Rhône teal (0.61); with
three, the rest of France stays light green (0.87). With four and five,
the départements of the large cities and those around Paris and Lyon are
darker (0.37 to 0.50), the rest of France green (0.68 to 0.76). With
six, all of France is dark teal (0.37 to 0.48), but the Paris region,
green (0.77).](departements_files/figure-html/reliability-france-1.png)

Only the first split is stable: the Paris region against the rest of
France. The next ones are less so: Paris, the Rhône and the
Hauts-de-Seine apart from the rest of the Île-de-France, then the large
cities. The border between the south and west and the north and east
moves from a bootstrap sample to another: the Jaccard similarities of
these two super-clusters are below 0.5. They are a reading of a
continuum rather than distinct groups.

## The votes in the map

[`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)
compares the votes and the regions of each super-cluster with those of
all the départements, weighted by their population: a test value above 2
or below -2 marks a share or a region over- or under-represented in the
super-cluster (see
[`vignette("interpretation")`](https://fabrice-rossi.github.io/yasomi/articles/interpretation.md)).

``` r

described <- cbind(votes, region = departements$region)
description <- describe_units(map, described, clusters)
```

``` r

autoplot(description, type = "heatmap")
```

![A heat map of the test values, with one row per vote and per region
and one column per super-cluster, from 1 to 6, coloured from blue (below
the mean) to red (above). Super-cluster 1 is red for Lassalle, Zemmour,
the Occitanie and the Provence-Alpes-Côte d'Azur, and blue for Macron;
super-cluster 5 dark red for Arthaud, red for Le Pen, Roussel, the
abstention and the regions of the north and of the east, and blue for
Mélenchon, Zemmour and Jadot; super-cluster 6 dark red for Mélenchon and
the Île-de-France, and blue for Le Pen and Hidalgo; super-clusters 2 and
3 red for Macron, Pécresse and Jadot, and blue for Le Pen. The column of
super-cluster 4 is pale, red for
Jadot.](departements_files/figure-html/describe-heatmap-1.png)

The votes follow the super-clusters. In the south and the west (1), Jean
Lassalle and Éric Zemmour did better than elsewhere, and Emmanuel Macron
worse; in the north, the east and the centre (5), Marine Le Pen, Fabien
Roussel and Nathalie Arthaud did better, and the abstention was higher;
in the Île-de-France around Paris (6), Jean-Luc Mélenchon did much
better and Marine Le Pen worse. Paris (3), the Rhône and the
Hauts-de-Seine (2) voted more for Emmanuel Macron, Valérie Pécresse and
Yannick Jadot, much less for Marine Le Pen; the large cities (4) more
for Yannick Jadot.

[`som_association()`](https://fabrice-rossi.github.io/yasomi/reference/som_association.md)
measures the association of each vote, and of the regions, with the
units and with the super-clusters: the correlation ratio, the share of
the variance between the groups, and Cramér’s V, with permutation tests.

``` r

set.seed(1)
association <- merge(
  som_association(map, described),
  som_association(map, described, clusters),
  by = c("variable", "type"), suffixes = c("_units", "_clusters"),
  sort = FALSE
)
print(association, digits = 2)
#>         variable        type association_units chance_units p_value_units
#> 1     abstention   numerical              0.79         0.40         0.001
#> 2        arthaud   numerical              0.92         0.40         0.001
#> 3        roussel   numerical              0.66         0.40         0.001
#> 4         macron   numerical              0.76         0.41         0.001
#> 5       lassalle   numerical              0.67         0.34         0.001
#> 6         le_pen   numerical              0.93         0.43         0.001
#> 7        zemmour   numerical              0.78         0.41         0.001
#> 8      melenchon   numerical              0.93         0.44         0.001
#> 9        hidalgo   numerical              0.66         0.38         0.001
#> 10         jadot   numerical              0.91         0.42         0.001
#> 11      pecresse   numerical              0.83         0.43         0.001
#> 12        poutou   numerical              0.79         0.41         0.001
#> 13 dupont_aignan   numerical              0.74         0.42         0.001
#> 14        region categorical              0.70         0.60         0.001
#>    association_clusters chance_clusters p_value_clusters
#> 1                  0.21           0.076            0.018
#> 2                  0.63           0.073            0.001
#> 3                  0.29           0.075            0.004
#> 4                  0.33           0.078            0.001
#> 5                  0.34           0.057            0.001
#> 6                  0.63           0.087            0.001
#> 7                  0.26           0.072            0.016
#> 8                  0.57           0.087            0.001
#> 9                  0.20           0.067            0.008
#> 10                 0.47           0.080            0.001
#> 11                 0.32           0.089            0.008
#> 12                 0.32           0.079            0.001
#> 13                 0.32           0.079            0.002
#> 14                 0.59           0.386            0.001
```

The 35 units explain most of the variance of the votes, three quarters
or more for most of the candidates, but with three départements per unit
they would explain much of the variance of any variable: the columns
`chance` give the mean association of groups permuted at random. The six
super-clusters explain more than half of the variance of the votes for
Marine Le Pen, Nathalie Arthaud and Jean-Luc Mélenchon, a fifth to a
half for the others. The permutation tests take the number of groups
into account: no permutation of the départements reaches the observed
associations, except for a few of the super-clusters (abstention, Éric
Zemmour), whose p-values remain below 0.02.

## Which indicators organise the map

[`variable_importance()`](https://fabrice-rossi.github.io/yasomi/reference/variable_importance.md)
permutes each indicator in turn and measures the share of the population
whose département moves to another unit, and the increase of the
quantisation error:

``` r

set.seed(2)
importance <- variable_importance(map)
head(importance[c("variable", "changed", "error_increase")], 6)
#>           variable    changed error_increase
#> 1    elderly_homes 0.02141044     0.18565059
#> 2     supermarkets 0.02129663     0.12728163
#> 3           growth 0.01644415     0.14399343
#> 4           age_80 0.01587387     0.17518574
#> 5             pacs 0.01541301     0.09953751
#> 6 built_since_2006 0.01523745     0.11340064
```

No indicator matters much on its own: with 107 correlated indicators,
permuting one of them moves at most 2% of the population. The first ones
describe the ageing of the population (the homes for the elderly, the
persons aged 80 or more), its growth and the recent housing.

The adaptive weights of `som_adaptive(groups = )` weigh the groups of
indicators by how compact the units make them (de Carvalho, Bertrand and
Simões, 2016; see
[`vignette("vectors")`](https://fabrice-rossi.github.io/yasomi/articles/vectors.md)):
a group whose indicators the units keep close weighs more.

``` r

groups <- as.character(variables$group[match(indicators, variables$variable)])
names(groups) <- indicators
grouped <- fit(
  update(model, algorithm = som_batch(adaptive = som_adaptive(groups))), X,
  weights = weights
)
group_weights <- tapply(grouped$variable_weights, groups, unique)
round(sort(group_weights, decreasing = TRUE), 2)
#>     tourism   commuting   education occupations  households  demography 
#>        2.10        1.79        1.62        1.55        0.89        0.84 
#>    activity      income     housing     economy  facilities 
#>        0.83        0.80        0.66        0.58        0.56
```

The weights start inversely proportional to the total dispersions of the
groups, here to their numbers of indicators, which are scaled: every
group starts with the same importance. The weights multiply each
indicator of a group, and their product is 1: the small groups, such as
the three indicators of tourism, have a small dispersion in the units
and get large weights, which balances in part their small number of
indicators. The groups of commuting, education and occupations weigh
more than those of the economy and of the facilities.

### With and without the adaptive weights

The weights change the map: 70 of the 96 départements are in the same
unit with and without them, and 21 of the 26 others in a neighbouring
unit.

``` r

sum(grouped$unit == map$unit)
#> [1] 70
```

The share of the variance of an indicator between the units measures how
well the map organises it: this is its correlation ratio (see
[`som_association()`](https://fabrice-rossi.github.io/yasomi/reference/som_association.md)).
Averaged over the indicators of each group, it changes by 0.06 at most
between the units. Between the six super-clusters of each map, it is
higher with the weights for every group but the tourism and the
commuting:

``` r

grouped_clusters <- super_cluster(grouped, k = 6)
## the mean correlation ratio of the indicators of each group, between the
## units or the super-clusters (the p-values are not used)
group_ratios <- function(fitted, clusters = NULL) {
  association <- som_association(fitted, X, clusters, n_perm = 1)
  tapply(association$association, groups[association$variable], mean)
}
ratios <- cbind(
  units = group_ratios(map),
  units_adaptive = group_ratios(grouped),
  clusters = group_ratios(map, clusters),
  clusters_adaptive = group_ratios(grouped, grouped_clusters)
)
round(ratios[names(sort(group_weights, decreasing = TRUE)), ], 2)
#>             units units_adaptive clusters clusters_adaptive
#> tourism      0.80           0.82     0.53              0.46
#> commuting    0.91           0.92     0.74              0.73
#> education    0.93           0.92     0.61              0.65
#> occupations  0.91           0.91     0.56              0.70
#> households   0.90           0.89     0.58              0.63
#> demography   0.91           0.91     0.63              0.69
#> activity     0.83           0.77     0.34              0.45
#> income       0.90           0.89     0.60              0.63
#> housing      0.88           0.88     0.57              0.62
#> economy      0.86           0.87     0.55              0.58
#> facilities   0.79           0.80     0.46              0.50
```

The super-clusters differ more. Those of the weighted map are numbered
one to one as the super-clusters without weights they overlap most, the
largest overlaps first. The weights split the south and the west (1).
The Mediterranean départements, with Corsica, the Hautes-Alpes and the
Savoie, form a super-cluster of their own (3, the number left over), as
the contiguous super-clusters did. The rest of the south and the west
joins 19 départements of the north, the east and the centre, from the
Manche to the Vosges, in a rural super-cluster (1). The départements of
the north and the east that remain (5) are twice as dense, with half as
many farmers. The Eure, the Eure-et-Loir, the Oise and the Haut-Rhin
leave the large cities (4) to join them. The Rhône joins the large
cities, and Paris the Hauts-de-Seine (2):

``` r

adaptive_groups <- grouped_clusters$cluster[grouped$unit]
adaptive_overlaps <- table(adaptive = adaptive_groups, ward = ward_groups)
adaptive_overlaps
#>         ward
#> adaptive  1  2  3  4  5  6
#>        1 24  0  0  0 19  0
#>        2 12  0  0  0  0  0
#>        3  0  1  0  9  0  0
#>        4  0  1  1  0  0  0
#>        5  0  0  0  4 19  0
#>        6  0  0  0  0  0  6
## number the super-clusters of the weighted map one to one as those
## without weights they overlap most, the largest overlaps first
adaptive_matching <- integer(nrow(adaptive_overlaps))
free <- unclass(adaptive_overlaps)
while (any(adaptive_matching == 0)) {
  best <- which(free == max(free), arr.ind = TRUE)[1, ]
  adaptive_matching[best[1]] <- best[2]
  free[best[1], ] <- -1
  free[, best[2]] <- -1
}
adaptive_matching
#> [1] 1 3 4 2 5 6
```

``` r

france_partitions(
  "without weights" = ward_groups,
  "adaptive weights" = adaptive_matching[adaptive_groups]
)
```

![Two maps of France side by side, the départements coloured by
super-cluster: on the left those of the map without weights, as on the
previous maps; on the right those of the map with the adaptive weights,
numbered one to one as the super-clusters without weights they overlap
most. On the right, the Mediterranean départements, Corsica, the
Hautes-Alpes and the Savoie form super-cluster 3 (green). Super-cluster
1 (red), the largest, covers the rest of the south and the west, the
Massif Central, the centre and the rural east, from the Manche to the
Vosges. Super-cluster 5 (blue) keeps the north, Champagne, Lorraine, the
Haut-Rhin and a few départements of the centre. Super-cluster 4 (cyan)
keeps the départements of the large cities, from the Gironde to the
Bas-Rhin, now with the Rhône. Paris and the Hauts-de-Seine form
super-cluster 2 (olive), the rest of the Paris region 6 (pink), as on
the left.](departements_files/figure-html/adaptive-france-1.png)

The weights thus replace the border that the bootstrap found the least
stable, between the south and the west and the north and the east, by
two others: the edge of the Mediterranean départements, which the full
u-matrix showed, and a border between the rural départements and the
denser ones. The votes follow the super-clusters of the weighted map
better:

``` r

## the correlation ratios of the votes between the super-clusters
vote_ratios <- function(fitted, clusters) {
  som_association(fitted, votes, clusters, n_perm = 1)$association
}
vote_comparison <- data.frame(
  without = vote_ratios(map, clusters),
  adaptive = vote_ratios(grouped, grouped_clusters),
  row.names = names(votes)
)
round(vote_comparison, 2)
#>               without adaptive
#> abstention       0.21     0.39
#> arthaud          0.63     0.71
#> roussel          0.29     0.27
#> macron           0.33     0.48
#> lassalle         0.34     0.38
#> le_pen           0.63     0.69
#> zemmour          0.26     0.61
#> melenchon        0.57     0.57
#> hidalgo          0.20     0.41
#> jadot            0.47     0.53
#> pecresse         0.32     0.40
#> poutou           0.32     0.50
#> dupont_aignan    0.32     0.31
```

``` r

vote_order <- rownames(vote_comparison)[order(vote_comparison$without)]
ratios_long <- data.frame(
  vote = factor(rep(rownames(vote_comparison), 2), vote_order),
  map = rep(c("without weights", "adaptive weights"),
    each = nrow(vote_comparison)
  ),
  ratio = c(vote_comparison$without, vote_comparison$adaptive)
)
ggplot(ratios_long, aes(ratio, vote)) +
  geom_line(aes(group = vote), colour = "grey60") +
  geom_point(aes(colour = map), size = 2.5) +
  labs(
    x = "correlation ratio between the six super-clusters", y = NULL,
    colour = NULL
  ) +
  theme(legend.position = "bottom")
```

![A dot plot of the correlation ratios of the votes for the twelve
candidates and of the abstention between the six super-clusters, without
weights (blue) and with the adaptive weights (red), joined by grey
lines, the votes ordered by their ratio without weights. The largest
change is for Zemmour, from 0.26 to 0.61; Hidalgo, the abstention,
Poutou and Macron rise by 0.14 to 0.20; Arthaud, Pécresse, Le Pen, Jadot
and Lassalle by 0.04 to 0.08; Mélenchon, Roussel and Dupont-Aignan
change by less than
0.02.](departements_files/figure-html/adaptive-votes-plot-1.png)

The super-clusters of the weighted map explain much more of the variance
of the votes for Éric Zemmour, whose best results were on the
Mediterranean, more of the abstention and of the votes for Anne Hidalgo,
Philippe Poutou and Emmanuel Macron, and a little more, or as much, of
the other votes.

## Missing values

The indicators have no missing value. A tenth of them are removed at
random, so that every département lacks a few, and the map is trained on
what remains: the distances and the updates ignore the missing values
(see
[`vignette("vectors")`](https://fabrice-rossi.github.io/yasomi/articles/vectors.md)).

``` r

complete <- as.matrix(X)
set.seed(3)
cells <- sample(length(complete), round(0.1 * length(complete)))
hidden <- complete
hidden[cells] <- NA
sum(complete.cases(hidden))
#> [1] 0
incomplete <- fit(model, hidden, weights = weights)
mean(incomplete$unit == map$unit)
#> [1] 0.8541667
```

85% of the départements are in the same unit as with the complete data.
[`som_impute()`](https://fabrice-rossi.github.io/yasomi/reference/som_impute.md)
replaces each missing value by the value of the prototype of its
département. Measured in standard deviations of the indicators, its
errors are about two thirds of those of the means of the indicators:

``` r

imputed <- som_impute(incomplete)
columns <- col(complete)[cells]
scales <- apply(complete, 2, sd)
error <- function(values) {
  sqrt(mean(((values - complete[cells]) / scales[columns])^2))
}
c(
  som = error(imputed[cells]),
  means = error(colMeans(hidden, na.rm = TRUE)[columns])
)
#>       som     means 
#> 0.6835833 1.0150368
```

``` r

centres <- colMeans(complete)
standard <- function(values) (values - centres[columns]) / scales[columns]
imputations <- data.frame(
  hidden = standard(complete[cells]),
  imputed = c(
    standard(imputed[cells]),
    standard(colMeans(hidden, na.rm = TRUE)[columns])
  ),
  method = rep(c("map", "means"), each = length(cells))
)
ggplot(imputations, aes(hidden, imputed)) +
  geom_abline(colour = "grey50", linetype = "dashed") +
  geom_point(alpha = 0.2, size = 0.6) +
  facet_wrap(vars(method)) +
  coord_equal() +
  labs(
    x = "hidden value (standard deviations from the mean)",
    y = "imputed value"
  )
```

![Two scatter plots of the imputed values against the hidden ones, in
standard deviations from the means of the indicators, with the diagonal
dashed. With the map, the points follow the diagonal, the largest hidden
values, beyond 2.5, being imputed lower; with the means, all the points
lie on a horizontal line at
0.](departements_files/figure-html/impute-plot-1.png)

The map imputes each value from the prototype of its unit: it follows
the hidden values, but draws the most extreme ones towards the
prototypes.

## One dissimilarity per group

The groups can also be compared as dissimilarities: one per group, the
Euclidean distances between the scaled indicators of the group, divided
by their root mean square. The list of dissimilarities trains a
relational map, whose adaptive weights weigh the dissimilarities (see
[`vignette("dissimilarities")`](https://fabrice-rossi.github.io/yasomi/articles/dissimilarities.md)).
These weights start from standardised dissimilarities, so that the
division does not change the map, but it makes the weights comparable
between the groups:

``` r

scaled <- scale(complete)
by_group <- lapply(split(indicators, groups), function(columns) {
  d <- dist(scaled[, columns])
  d / sqrt(mean(d^2))
})
several <- fit(
  som_model(grid, algorithm = som_batch(adaptive = TRUE)), by_group,
  weights = weights
)
round(sort(several$dissimilarity_weights, decreasing = TRUE), 2)
#>  demography occupations   education     housing   commuting  households 
#>        1.38        1.32        1.31        1.14        0.99        0.98 
#>     tourism      income  facilities     economy    activity 
#>        0.96        0.89        0.88        0.73        0.68
```

Each group now counts as a whole, whatever its number of indicators: the
weights no longer favour the small groups, and measure how well the map
fits each group. The demography, the occupations and the education come
first; the tourism, first in the vector map, is now in the middle.

The median SOM takes its prototypes among the observations: each unit is
represented by a département. On the distances between all the scaled
indicators, without weights, a map of 4 × 3 units gives typical
départements:

``` r

medians <- fit(
  som_model(som_grid(4, 3, topology = "hexagonal"), algorithm = som_median()),
  dist(scaled)
)
matrix(departements$name[medians$medians], 3, byrow = TRUE)
#>      [,1]             [,2]          [,3]             [,4]    
#> [1,] "Correze"        "Tarn"        "Indre-et-Loire" "Isere" 
#> [2,] "Saone-et-Loire" "Puy-de-Dome" "Indre-et-Loire" "Loiret"
#> [3,] "Saone-et-Loire" "Sarthe"      "Loiret"         "Oise"
```

Three départements represent two units each: the medians are pulled
towards the central départements, as a median cannot lie between two
observations, and the map has only nine distinct prototypes. The rural
south (Corrèze, Tarn) faces the urban départements (Isère,
Indre-et-Loire, Loiret) and the Oise, close to Paris.

## The votes as a contingency table

The counts of votes form a contingency table of the départements and of
the candidates. KORRESP maps its rows and its columns together
(Cottrell, Letrémy and Roy, 1993; see
[`vignette("contingency")`](https://fabrice-rossi.github.io/yasomi/articles/contingency.md)),
as a correspondence analysis does: the candidates are placed near the
départements where they did better than elsewhere.

``` r

counts <- as.matrix(departements[candidates])
rownames(counts) <- departements$code
korresp_grid <- som_grid(6, 4, topology = "hexagonal")
korresp <- fit(som_model(korresp_grid), as.table(counts))
placed <- augment(korresp)
rows <- placed[placed$.type == "row", ]
columns <- placed[placed$.type == "column", ]
```

``` r

autoplot(korresp_grid) +
  geom_text(aes(x, y, label = label),
    data = unit_text(korresp_grid, rows$.unit, rows$.label, per_line = 5),
    size = 2.4, lineheight = 0.9, vjust = 0, colour = "grey30",
    inherit.aes = FALSE
  ) +
  geom_text(aes(x, y, label = label),
    data = unit_text(korresp_grid, columns$.unit, columns$.label, 1),
    size = 2.6, lineheight = 0.9, vjust = 1.2, fontface = "bold",
    colour = "#D55E00", inherit.aes = FALSE
  )
```

![The hexagonal grid of 6 by 4 units with the codes of the départements
of each unit in grey and the names of the candidates in orange. Le Pen
is in the top left unit with 42, 54 and 90, Arthaud next to her with 16,
17 and 39, Roussel and Lassalle in the third unit of the top row with
eighteen rural départements of the south and Corsica, Hidalgo and Poutou
with 31, 33, 63 and 87, Macron and Pécresse in the top right unit with
69, 75, 78, 91 and 92, Jadot below them with 29, 35 and 44,
Dupont-Aignan with départements of the east (01, 21, 25, 45, 67, 68).
Zemmour is alone in the bottom left unit, next to a unit of thirteen
départements of the north and the east, and Mélenchon with 77 in the
bottom row, next to 93, 94 and
95.](departements_files/figure-html/korresp-labels-1.png)

The candidates are placed by their whole profile over the départements,
which follows the population as much as the vote: the map gives a rough
picture. Emmanuel Macron and Valérie Pécresse are with Paris, the Rhône
and the west of the Île-de-France, Yannick Jadot with Brittany and the
Loire-Atlantique, Anne Hidalgo and Philippe Poutou with the départements
of Toulouse, Bordeaux, Clermont-Ferrand and Limoges, Jean Lassalle and
Fabien Roussel with the rural south, Nicolas Dupont-Aignan with the
east. Marine Le Pen is with three départements of the east, but the
départements where she did best are in the large unit of the north and
the east, next to Éric Zemmour: the Aisne, the Pas-de-Calais, the
Haute-Marne and the Ardennes. Jean-Luc Mélenchon is next to the inner
suburbs of Paris (93, 94, 95), where he did best.

## Geography

The map knows nothing of the position of the départements. Projected on
it, the graph of the neighbouring départements
([`project_graph()`](https://fabrice-rossi.github.io/yasomi/reference/project_graph.md))
shows how much of the geography it keeps: two thirds of the pairs of
neighbours are in the same super-cluster, and the units of neighbours
are closer on the map than those of two départements taken at random.

``` r

pairs <- departements_adjacency
edges <- cbind(
  match(pairs$from, departements$code), match(pairs$to, departements$code)
)
projected <- project_graph(map, edges, clusters)
projected
#> 
#> ── Graph projected on a self-organising map ──
#> 
#> • 6 vertices, one per non-empty super-cluster.
#> • 10 edges between them, of total weight 86; total weight of the edges within
#>   the super-clusters: 157.
same <- clusters$cluster[map$unit[edges[, 1]]] ==
  clusters$cluster[map$unit[edges[, 2]]]
mean(same)
#> [1] 0.6460905
grid_distances <- as.matrix(dist(grid$pts))
c(
  neighbours = mean(
    grid_distances[cbind(map$unit[edges[, 1]], map$unit[edges[, 2]])]
  ),
  all = mean(grid_distances[map$unit, map$unit])
)
#> neighbours        all 
#>   1.729909   2.761065
```

``` r

autoplot(projected)
```

![The hexagonal grid with the borders of the six super-clusters, a point
at the central unit of each super-cluster, sized by its number of
départements, and segments between them whose width grows with the
number of pairs of neighbouring départements. The thickest segments join
super-clusters 1, 5 and 4, on the left and in the middle of the map;
thinner ones join super-cluster 4 to those of the Paris region, on the
right.](departements_files/figure-html/graph-plot-1.png)

Conversely, a kernel SOM on the graph alone maps the geography. The
diffusion kernel of the graph (Kondor and Lafferty, 2002) measures how
close two départements are through the paths between them:

``` r

diffusion_kernel <- function(pairs, codes, beta = 5) {
  edges <- cbind(match(pairs$from, codes), match(pairs$to, codes))
  adjacency <- matrix(0, length(codes), length(codes))
  adjacency[edges] <- 1
  adjacency <- adjacency + t(adjacency)
  degrees <- rowSums(adjacency)
  laplacian <- diag(length(codes)) -
    adjacency / sqrt(outer(degrees, degrees))
  spectrum <- eigen(laplacian, symmetric = TRUE)
  spectrum$vectors %*% diag(exp(-beta * spectrum$values)) %*%
    t(spectrum$vectors)
}
geography_model <- som_model(som_grid(7, 5, topology = "hexagonal"))
geography <- fit(
  geography_model, as_kernel_matrix(diffusion_kernel(pairs, departements$code))
)
```

``` r

autoplot(geography$model$grid) +
  geom_text(aes(x, y, label = label),
    data = unit_text(geography$model$grid, geography$unit, departements$code),
    size = 2.6, lineheight = 0.9, inherit.aes = FALSE
  )
```

![The hexagonal grid of 7 by 5 units with the codes of the départements
of each unit, laid out as a mirrored map of France: the Île-de-France in
the top left unit (75, 77, 91, 92, 93, 94, 95), the coasts of Normandy,
Brittany and the Atlantic along the top row, to the south-west in the
top right corner (32, 40, 64, 65), the north (02, 59, 62, 80) and the
east (54, 57, 67, 68, 88) down the left column, the Massif central in
the middle, and the Mediterranean with Corsica in the bottom right
corner (06, 13, 2A, 2B,
83).](departements_files/figure-html/geography-labels-1.png)

The map is a mirrored map of France: the Île-de-France in the top left
corner, the coasts of the Channel and of the Atlantic along the top row,
the north and the east down the left column, the Massif central in the
middle and the Mediterranean in the bottom right corner. Its distances
are those of the graph: the units follow the paths between the
départements, not the distances in kilometres.

The ferry lines of `departements_adjacency` link Corsica to the
mainland. Without them, the graph has two components, the kernel is zero
between Corsica and the rest of France, and Corsica takes a unit of its
own:

``` r

corsica <- departements$code %in% c("2A", "2B")
land <- fit(
  geography_model,
  as_kernel_matrix(
    diffusion_kernel(pairs[pairs$link == "land", ], departements$code)
  )
)
codes <- departements$code
list(
  with_ferries = codes[geography$unit == geography$unit[corsica][1]],
  without = codes[land$unit == land$unit[corsica][1]]
)
#> $with_ferries
#> [1] "06" "13" "2A" "2B" "83"
#> 
#> $without
#> [1] "2A" "2B"
```

## Interactive displays

The figures of
[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
link the map to other views of the départements through crosstalk (see
the article on the interactive displays). The views share the
départements, identified by their codes:

``` r

shared <- crosstalk::SharedData$new(departements,
  key = ~code, group = "departements"
)
```

Selecting units of the map with the box or the lasso of its toolbar
selects their départements on the map of France below, and conversely;
the slider changes the number of super-clusters, and the menu below the
map selects the départements of a super-cluster:

``` r

som_plotly(clusters, k = 2:8, link = shared)
```

The map of France is a plotly figure of the centroids of the
départements, drawn over the outlines of the maps package:

``` r

paths <- do.call(rbind, lapply(split(outlines, outlines$group), function(x) {
  rbind(x[c("long", "lat")], data.frame(long = NA, lat = NA))
}))
plotly::plot_ly() |>
  plotly::add_paths(
    x = ~long, y = ~lat, data = paths, color = I("grey70"),
    hoverinfo = "skip", showlegend = FALSE
  ) |>
  plotly::add_markers(
    x = ~longitude, y = ~latitude, data = shared, text = ~name,
    hoverinfo = "text", color = I("#595959"),
    unselected = list(marker = list(opacity = 1)), showlegend = FALSE
  ) |>
  plotly::highlight(
    on = "plotly_selected", off = "plotly_deselect",
    selected = plotly::attrs_selected(marker = list(color = "#D62728"))
  ) |>
  plotly::layout(
    xaxis = list(
      visible = FALSE, scaleanchor = "y", scaleratio = cos(46.5 * pi / 180)
    ),
    yaxis = list(visible = FALSE)
  )
#> Warning in .local(x, ...): No method asJSON S3 class: formula
#> Warning in .local(x, ...): No method asJSON S3 class: formula
#> Warning in .local(x, ...): No method asJSON S3 class: formula
#> Warning in .local(x, ...): No method asJSON S3 class: formula
#> Warning in .local(x, ...): No method asJSON S3 class: formula
```

The `"selection"` display describes the départements selected in any
view, by their votes and their regions, as
[`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)
describes a super-cluster:

``` r

htmltools::div(
  style = "display: flex; flex-wrap: wrap; gap: 1em;",
  htmltools::div(
    style = "flex: 1 1 360px; min-width: 0;",
    som_plotly(clusters, link = shared)
  ),
  htmltools::div(
    style = "flex: 1 1 360px; min-width: 0;",
    som_plotly(map, type = "selection", link = shared, values = described)
  )
)
```

The editor of groups (`edit_groups = TRUE`) changes the super-clusters
by hand, for instance to separate the Mediterranean départements from
the rest of the south and the west, as the contiguous super-clusters and
those of the adaptive weights did:

``` r

som_plotly(clusters, k = 2:8, link = shared, edit_groups = TRUE)
```

The glyphs of the `"data"` display draw the votes of each département in
its unit; the menu above the map highlights a candidate in every glyph:

``` r

main <- c("macron", "le_pen", "melenchon", "zemmour", "pecresse", "jadot")
som_plotly(map,
  type = "data", values = votes[main], borders = clusters$cluster
)
```

The tooltips of the component planes draw the profile of the prototype
of each unit over the 107 indicators (`glyph = "lines"`; stars by
default), with the profiles of its départements behind it (`"data"` in
`tooltip`) and the indicator shown in colour, here twice as wide as by
default (`glyph_size`):

``` r

som_plotly(map,
  type = "components", variables = "median_income", glyph = "lines",
  tooltip = c("observations", "group", "value", "glyph", "data"),
  glyph_size = 240
)
```

## References

Cottrell, M., Letrémy, P. and Roy, E. (1993) Analysing a contingency
table with Kohonen maps: a factorial correspondence analysis, in: *New
Trends in Neural Computation, IWANN’93*, Lecture Notes in Computer
Science 686, Springer, 305–311.

de Bodt, E., Cottrell, M. and Verleysen, M. (2002) Statistical tools to
assess the reliability of self-organizing maps, *Neural Networks*,
15(8–9), 967–978.

de Carvalho, F. A. T., Bertrand, P. and Simões, E. C. (2016) Batch SOM
algorithms for interval-valued data with automatic weighting of the
variables, *Neurocomputing*, 182, 66–81.

Hennig, C. (2007) Cluster-wise assessment of cluster stability,
*Computational Statistics & Data Analysis*, 52(1), 258–271.

Kondor, R. I. and Lafferty, J. (2002) Diffusion kernels on graphs and
other discrete input spaces, in: *Proceedings of the 19th International
Conference on Machine Learning (ICML 2002)*, 315–322.

Murtagh, F. (1985) A survey of algorithms for contiguity-constrained
clustering and related problems, *The Computer Journal*, 28(1), 82–88.

Murtagh, F. (1995) Interpreting the Kohonen self-organizing feature map
using contiguity-constrained clustering, *Pattern Recognition Letters*,
16(4), 399–408.
