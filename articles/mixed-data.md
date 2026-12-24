# Mixed data: numerical variables and factors

Data frames often mix numerical variables and categorical ones, factors,
character or logical columns.
[`fit()`](https://generics.r-lib.org/reference/fit.html) codes them:
each factor is replaced by the indicators of its levels, and a formula,
as in [`lm()`](https://rdrr.io/r/stats/lm.html), selects and transforms
the variables. The only real choice is the weight of a factor against
the numerical variables, which this vignette discusses on the
`countries` data, whose region and income group are factors. It then
shows how the tools of the package handle the factors of a map, and
compares the map with a relational map of Gower’s dissimilarity.

``` r

library(yasomi)
library(ggplot2)
library(patchwork)
```

## A formula with factors

The `countries` data describe 172 countries by 19 indicators of the
World Bank, their region (seven levels) and their income group (four
levels). As in
[`vignette("yasomi", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/yasomi.md),
we keep the 121 countries without missing values and take the logarithms
of four skewed indicators, this time in the formula, built here from the
names of the variables. The names of the levels are shortened for the
displays (the region of the Middle East also includes North Africa,
Afghanistan and Pakistan).

``` r

indicators <- names(countries)[8:26]
skewed <- c("gdp_per_capita", "co2_per_capita", "trade", "infant_mortality")
complete <- countries[complete.cases(countries[indicators]), ]
rownames(complete) <- complete$country
levels(complete$region) <- c(
  "East Asia & Pacific", "Europe & Central Asia", "Latin America",
  "Middle East", "North America", "South Asia", "Sub-Saharan Africa"
)
levels(complete$income) <- c("low", "lower middle", "upper middle", "high")
formula <- reformulate(c(
  sprintf("log(%s)", skewed), setdiff(indicators, skewed), "region", "income"
))
formula
#> ~log(gdp_per_capita) + log(co2_per_capita) + log(trade) + log(infant_mortality) + 
#>     life_expectancy + fertility + adolescent_fertility + over_65 + 
#>     population_growth + urban + agriculture + secondary_enrolment + 
#>     internet + electricity + drinking_water + health_expenditure + 
#>     female_labour + renewable_energy + forest + region + income
```

The formula is given to
[`fit()`](https://generics.r-lib.org/reference/fit.html) with the data,
after the specification of the map (the arguments of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
describe the map, not the data). `scaling = "unit_variance"`
standardises the numerical variables.

``` r

grid <- som_grid(8, 6, topology = "hexagonal")
model <- som_model(grid, scaling = "unit_variance")
map <- fit(model, formula, complete)
map
#> 
#> ── Self-organising map ──
#> 
#> • Grid: hexagonal grid of 8 x 6 units, diameter 8.66.
#> • Training: batch algorithm, continuous annealing with 34 radii from 5.774 down
#> to 0.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.
#> • Scaling: centred variables of unit variance.
#> • Formula: `~log(gdp_per_capita) + log(co2_per_capita) + log(trade) +
#> log(infant_mortality) + life_expectancy + fertility + adolescent_fertility +
#> over_65 + population_growth + urban + agriculture + secondary_enrolment +
#> internet + electricity + drinking_water + health_expenditure + female_labour +
#> renewable_energy + forest + region + income`.
#> • Factors coded by balanced indicators: region and income.
```

The prototypes have one column per numerical variable, named by its term
in the formula, and one column per level of each factor, named
`<variable>_<level>`:

``` r

colnames(map$prototypes)[18:30]
#>  [1] "renewable_energy"             "forest"                      
#>  [3] "region_East Asia & Pacific"   "region_Europe & Central Asia"
#>  [5] "region_Latin America"         "region_Middle East"          
#>  [7] "region_North America"         "region_South Asia"           
#>  [9] "region_Sub-Saharan Africa"    "income_low"                  
#> [11] "income_lower middle"          "income_upper middle"         
#> [13] "income_high"
```

These names give the variable of each column, which the following
sections use to gather the columns of a factor:

``` r

factor_names <- c("region", "income")
column_variable <- function(columns) {
  for (name in factor_names) {
    columns[startsWith(columns, paste0(name, "_"))] <- name
  }
  columns
}
```

The map keeps its coding:
[`predict()`](https://rdrr.io/r/stats/predict.html) and the measures
computed on new data evaluate the formula and code the factors in the
same way. A level unknown to the map is coded as a missing value, with a
warning, and the observation is assigned by its other variables. Such a
level is often the sign of an error in the data.

``` r

new_countries <- complete[c("France", "Japan"), ]
new_countries$region <- as.character(new_countries$region)
new_countries$region[2] <- "Asia"
predict(map, new_countries)
#> Warning in predict(map, new_countries): `new_data` has levels absent from the training data, coded as missing values
#> ✖ region: "Asia".
#> ℹ The observations are assigned by their other variables.
#>   .unit .distance
#> 1    34 0.6525725
#> 2    41 2.3588265
```

## The weight of a factor

A factor of \\K\\ levels becomes \\K\\ indicators \\I_k\\, equal to 1
when the observation has the level \\k\\ and to 0 otherwise. Two
observations with different levels are then at a squared distance of 2
on the indicators, whatever the levels: the coding brings no order or
similarity between the levels. How much a factor counts in the
distances, against the numerical variables, depends on the weights of
its indicators. With \\p_k\\ the proportion of the level \\k\\, the
`factors` argument of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
offers four codings (see the section “Factors” of
[`?som_model`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)):

- `"balanced"` (default): the indicators divided by the square root of
  the sum of their variances, so that every factor has the total
  variance of a standardised variable;
- `"raw"`: the indicators themselves, the simple matching of Gower’s
  coefficient, whose total variance, \\1 - \sum_k p_k^2\\, is at most 1;
- `"standardised"`: each indicator centred and divided by its standard
  deviation, as [`scale()`](https://rdrr.io/r/base/scale.html) does: a
  factor weighs as many standardised variables as it has levels;
- `"famd"`: \\(I_k - p_k) / \sqrt{p_k}\\, the coding of the factorial
  analysis of mixed data (Pagès, 2004), whose distances are those of all
  its axes: a factor weighs as \\K - 1\\ standardised variables, rare
  levels being far from the others.

The total variance of the columns of each variable in the coded data
measures its weight in the squared distances. The map keeps these coded
data (`map$data`, scaled):

``` r

codings <- c("raw", "balanced", "standardised", "famd")
maps <- lapply(codings, function(factors) {
  fit(update(model, factors = factors), formula, complete)
})
names(maps) <- codings
variable_weight <- function(map) {
  variances <- apply(map$data, 2, var)
  weights <- tapply(variances, column_variable(colnames(map$data)), sum)
  numerical <- !names(weights) %in% factor_names
  c(indicator = mean(weights[numerical]), weights[factor_names])
}
round(sapply(maps, variable_weight), 2)
#>            raw balanced standardised famd
#> indicator 1.00        1            1 1.00
#> region    0.78        1            7 6.05
#> income    0.71        1            4 3.02
```

The balanced coding is the neutral choice of the default: each factor
counts as one indicator. With 19 indicators, the two factors weigh
little, and the standardised and FAMD codings give them a weight of
three to seven indicators each. The association of each variable with
six super-clusters of the units (see
[`vignette("clustering", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/clustering.md))
shows the consequence: the correlation ratio of the indicators (their
proportion of variance between the super-clusters, averaged here) and
Cramér’s V of the factors, both between 0 and 1, given by
[`som_association()`](https://fabrice-rossi.github.io/yasomi/reference/som_association.md),
whose `data` are the training variables when `NULL`.

``` r

association <- function(map, k = 6) {
  clusters <- super_cluster(map, k = k)
  values <- som_association(map, NULL, clusters = clusters, n_perm = 1)
  numerical <- values$type == "numerical"
  c(
    indicators = mean(values$association[numerical]),
    region = values$association[values$variable == "region"],
    income = values$association[values$variable == "income"]
  )
}
round(sapply(maps, association), 2)
#>             raw balanced standardised famd
#> indicators 0.64     0.63         0.61 0.58
#> region     0.60     0.56         0.75 0.74
#> income     0.75     0.75         0.80 0.87
```

The heavier the factors, the more the super-clusters follow the regions,
at the expense of the indicators; the income group, closely related to
the indicators, is well organised by all the maps. Unit by unit, the
heavier factors separate the regions, the map leaving more units empty
between them: the numbers of units that mix countries of several regions
and of empty units are

``` r

unit_regions <- function(map) {
  units <- factor(map$unit, levels = seq_len(grid$size))
  counts <- table(units, complete$region)
  c(mixed = sum(rowSums(counts > 0) > 1), empty = sum(rowSums(counts) == 0))
}
sapply(maps, unit_regions)
#>       raw balanced standardised famd
#> mixed   8        9            4    0
#> empty   3        3           16    9
```

The maps of the main region of the countries of each unit show it, with
the borders of the six super-clusters of the balanced and FAMD maps. The
main region is given by `main()` in the formula of the component planes,
and the area of each cell is proportional to the share of that region.

``` r

region_map <- function(map, title) {
  borders <- super_cluster(map, k = 6)$cluster
  autoplot(map,
    type = "components", planes = ~ main(region), data = complete,
    borders = borders
  ) +
    labs(fill = "Main region") +
    ggtitle(title) +
    theme(legend.position = "bottom", strip.text = element_blank())
}
```

``` r

region_map(maps$balanced, "Balanced coding")
```

![The map of the balanced coding, a hexagonal grid of 6 rows of 8 cells,
each coloured by the main region of its countries, its area proportional
to the share of that region, within the grey outline of the cell; three
cells are empty. Europe and Central Asia fill most of the left half,
Sub-Saharan Africa the right side, Latin America five cells at the
bottom middle, the Middle East the top left corner and three cells at
the top right, South Asia one cell at the top right, and East Asia and
the Pacific eight cells scattered from the bottom left corner to the
middle. Thick borders separate six super-clusters: five cells at the top
left (Europe and the Middle East), eight at the bottom left (Europe and
Central Asia), a large band in the middle mixing all the regions, five
cells at the top right (South Asia, the Middle East and Europe), eight
on the right (Sub-Saharan Africa) and four at the bottom right of the
middle (Latin America, Asia and
Africa).](mixed-data_files/figure-html/regions-balanced-1.png)

``` r

region_map(maps$famd, "FAMD coding")
```

![The map of the FAMD coding, drawn in the same way, with nine empty
cells. The same layout, Europe and Central Asia on the left, Sub-Saharan
Africa on the right, Latin America at the bottom middle, with the Middle
East and South Asia at the top, East Asia and the Pacific in four cells
at the top, on the right and at the bottom, and North America in a cell
of its own at the bottom left. The six super-clusters follow the
regions: the left third (Europe, Central Asia and the Middle East), the
middle (Latin America, Europe and East Asia), a band along the top right
(the Middle East and South Asia), the right (Sub-Saharan Africa) and the
bottom right corner (Sub-Saharan Africa too), and the North American
cell alone.](mixed-data_files/figure-html/regions-famd-1.png)

No coding is right in general: the weight of a factor is a choice of the
analysis, as the scaling of the numerical variables. The balanced coding
treats each factor as one more variable; the FAMD coding treats each
level as a distinction worth its rarity, as correspondence analysis
does.

## Ordered factors

The income groups are ordered, from low to high income. By default, an
ordered factor is coded by the indicators of its levels, which ignore
the order. With `ordered = "integer"`, it is coded by the integer codes
of its levels, 1 to 4 here, equally spaced: a numerical variable, scaled
with the others. In `countries`, `income` is a plain factor, made
ordered first.

``` r

ordered_countries <- complete
ordered_countries$income <- as.ordered(ordered_countries$income)
ordered_map <- fit(
  update(model, ordered = "integer"), formula, ordered_countries
)
ordered_map
#> 
#> ── Self-organising map ──
#> 
#> • Grid: hexagonal grid of 8 x 6 units, diameter 8.66.
#> • Training: batch algorithm, continuous annealing with 34 radii from 5.774 down
#> to 0.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.
#> • Scaling: centred variables of unit variance.
#> • Formula: `~log(gdp_per_capita) + log(co2_per_capita) + log(trade) +
#> log(infant_mortality) + life_expectancy + fertility + adolescent_fertility +
#> over_65 + population_growth + urban + agriculture + secondary_enrolment +
#> internet + electricity + drinking_water + health_expenditure + female_labour +
#> renewable_energy + forest + region + income`.
#> • Factors coded by balanced indicators: region.
#> • Ordered factors coded by their integer codes: income.
```

Its component plane shows the mean code of the income group around each
unit.

``` r

autoplot(ordered_map, type = "components", variables = "income")
```

![The component plane of the income code on the hexagonal grid of 6 rows
of 8 cells, in viridis colours from min to max: yellow, the high income,
on the left third, green in the middle, blue then dark purple towards
the right, the darkest cell, the lowest income, at the bottom right
corner.](mixed-data_files/figure-html/income-plane-1.png)

## Interpreting the map

The tools that work variable by variable take the variables of the user,
a factor being handled as a whole. The component planes show one plane
per variable. The prototypes give the proportions of the levels of a
factor around each unit, once their scaling is undone. Up to six levels,
each cell holds a bar per level, as for the income groups. Beyond six,
each cell takes the colour of its main level, with an area proportional
to the share of this level, as for the regions. `form` chooses one
display or the other. Here the planes carry the borders of six
super-clusters:

``` r

clusters <- super_cluster(map, k = 6)
autoplot(map,
  type = "components", borders = clusters$cluster,
  variables = c(
    "log(gdp_per_capita)", "life_expectancy", "fertility", "region", "income"
  )
) &
  theme(legend.position = "bottom", legend.box = "vertical")
```

![Five maps of 6 rows of 8 hexagonal cells with the thick borders of six
super-clusters. Two component planes in viridis colours from min to max:
the logarithm of the GDP per capita and the life expectancy, both
highest at the left and lowest at the right. The fertility, the reverse,
lowest at the left and highest at the bottom right. The regions, each
cell coloured by the main region of its prototype, its area proportional
to its share: Europe and Central Asia on the left, Sub-Saharan Africa on
the right, Latin America at the bottom middle, East Asia and the Pacific
in the middle and the Middle East at the top. The income groups, four
bars per cell at most: high on the left, upper middle in the middle,
lower middle and low on the
right.](mixed-data_files/figure-html/component-planes-1.png)

[`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)
describes the units or super-clusters by the test values of the training
variables, in their original units: the factors by the proportions of
their levels.

``` r

description <- describe_units(map, clusters = clusters)
levels_described <- description[
  !is.na(description$level) & description$test_value > 2,
  c("group", "size", "variable", "level", "mean", "overall", "test_value")
]
levels_described
#>     group size variable                 level       mean    overall test_value
#> 2       1   14   income                  high 1.00000000 0.38842975   4.971984
#> 4       1   14   region           Middle East 0.50000000 0.11570248   4.760579
#> 31      2   37   income          upper middle 0.83783784 0.29752066   8.592613
#> 33      2   37   region         Latin America 0.24324324 0.11570248   2.898881
#> 61      3   10   region            South Asia 0.40000000 0.04958678   5.307261
#> 62      3   10   income          lower middle 0.80000000 0.22314050   4.555528
#> 92      4   29   income                  high 1.00000000 0.38842975   7.717251
#> 96      4   29   region Europe & Central Asia 0.75862069 0.36363636   5.049975
#> 104     4   29   region         North America 0.06896552 0.01652893   2.529456
#> 121     5   22   region    Sub-Saharan Africa 1.00000000 0.22314050   9.635326
#> 127     5   22   income                   low 0.45454545 0.09090909   6.531973
#> 129     5   22   income          lower middle 0.54545455 0.22314050   3.997635
#> 152     6    9   region         Latin America 0.44444444 0.11570248   3.191446
#> 153     6    9   income          lower middle 0.55555556 0.22314050   2.479266
```

``` r

autoplot(description, n = 3)
```

![The hexagonal grid of 48 units with thick borders between six
super-clusters and three labels in each, in red above the mean and in
blue below, larger in the larger super-clusters. At the top left,
+log(trade), +income=high and +log(gdp_per_capita); at the bottom left,
+over_65, +income=high and -log(infant_mortality); at the top of the
middle, +income=upper middle, -population_growth and -income=high; at
the top right, -female_labour, +region=South Asia and +income=lower
middle; at the bottom right, +region=Sub-Saharan Africa, -electricity
and -drinking_water; left of them, +forest, +region=Latin America and
-over_65.](mixed-data_files/figure-html/describe-map-1.png)

[`variable_importance()`](https://fabrice-rossi.github.io/yasomi/reference/variable_importance.md)
permutes each variable between the countries and measures the proportion
of the countries that change their unit: a factor is permuted as a
whole, so that each country keeps a single region.

``` r

set.seed(1)
importance <- variable_importance(map)
autoplot(importance)
```

![Horizontal bars of the proportion of the countries assigned to another
unit when each variable is permuted, with error bars, sorted from forest
and log(trade), about 0.16, down to agriculture and drinking_water,
about 0.03; income and region, about 0.06, are in the lower
half.](mixed-data_files/figure-html/importance-1.png)

The factors move few countries: they are related to the indicators,
which still place the countries when the region or the income group is
permuted.

The adaptive weights of `som_batch(adaptive = TRUE)` (de Carvalho et
al., 2016) learn a weight for each variable, a factor sharing one weight
between its indicators: a variable receives a large weight when it
varies little within the neighbourhoods of the map, which organises it
well. The map keeps them per column, named as the columns, the
indicators of a factor sharing its weight: one per variable is enough.

``` r

adaptive_map <- fit(
  update(model, algorithm = som_batch(adaptive = TRUE)), formula, complete
)
weights <- adaptive_map$variable_weights
adaptive_weights <- tapply(weights, column_variable(names(weights)), unique)
round(sort(adaptive_weights), 2)
#>                forest         female_labour            log(trade) 
#>                  0.32                  0.36                  0.36 
#>    health_expenditure                region     population_growth 
#>                  0.42                  0.48                  0.48 
#>      renewable_energy                 urban   secondary_enrolment 
#>                  0.55                  0.64                  0.78 
#>                income           agriculture             fertility 
#>                  0.84                  0.99                  1.16 
#>  adolescent_fertility        drinking_water   log(co2_per_capita) 
#>                  1.33                  1.51                  1.58 
#>       life_expectancy           electricity log(infant_mortality) 
#>                  1.86                  2.45                  2.63 
#>              internet   log(gdp_per_capita)               over_65 
#>                  2.70                  2.85                  3.22
```

The weights have a product of 1. The region receives one of the smallest
weights: it varies within the neighbourhoods of the map, which the
indicators organise. The income group, whose levels follow the
indicators, receives a larger one. With the region weighing about half
as much as in the balanced coding, the map keeps the same layout but
mixes the regions more:

``` r

unit_regions(adaptive_map)
#> mixed empty 
#>    14     4
```

``` r

region_map(adaptive_map, "Adaptive weights")
```

![The map with adaptive weights, coloured by the main region of the
units as the previous ones, with four empty cells and the borders of six
super-clusters. Europe and Central Asia fill the left half, Sub-Saharan
Africa the right and the bottom right corner, Latin America the bottom
middle; East Asia and the Pacific hold seven cells scattered from the
left to the right, the Middle East three cells along the top, and South
Asia two. The super-clusters: two cells at the top left (the Middle
East), the left (Europe and Central Asia), seven cells in the upper
middle left (mostly Europe), the middle (Latin America, East Asia and
the Middle East), the upper right (mixed) and the bottom right
(Sub-Saharan
Africa).](mixed-data_files/figure-html/regions-adaptive-1.png)

## Gower’s dissimilarity

Mixed data can also be compared by a dissimilarity, the classical one
being Gower’s coefficient (Gower, 1971): the mean over the variables of
the absolute differences of the numerical values, divided by their
ranges, and of the mismatches of the factors.
[`cluster::daisy()`](https://rdrr.io/pkg/cluster/man/daisy.html)
computes it, and a relational map is fitted to it (see
[`vignette("dissimilarities", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/dissimilarities.md)):
its prototypes are combinations of the countries.

``` r

profiles <- complete[c(indicators, "region", "income")]
profiles[skewed] <- log(profiles[skewed])
gower <- as.dist(cluster::daisy(profiles, metric = "gower"))
gower_map <- fit(som_model(grid), gower)
gower_clusters <- super_cluster(gower_map, k = 6)
gower_association <- som_association(
  gower_map, profiles,
  clusters = gower_clusters, n_perm = 1
)
gower_association[gower_association$type == "categorical", ]
#>    variable        type association    chance p_value
#> 20   region categorical   0.5041599 0.2458064     0.5
#> 21   income categorical   0.8778936 0.2318093     0.5
mean(gower_association$association[gower_association$type == "numerical"])
#> [1] 0.6138761
```

In Gower’s coefficient, a factor weighs as one numerical variable whose
values span their range: a mismatch counts as much as the largest
difference of an indicator, between two countries at its extremes. The
region is less associated with the super-clusters of this map than with
those of the four codings, the income group more than with all but the
FAMD coding: the weights of the variables are a choice of the
dissimilarity too.

The hit map of the relational map, coloured as those of the codings, has
their layout, Europe and Central Asia on the left and Sub-Saharan Africa
at the bottom right, with differences: the Middle East lies along the
bottom, below Latin America, East Asia and the Pacific at the top, and
Afghanistan is alone in a super-cluster of its own. It has more empty
units:

``` r

unit_regions(gower_map)
#> mixed empty 
#>     7    10
```

``` r

region_map(gower_map, "Gower's dissimilarity")
```

![The map of Gower's dissimilarity, coloured by the main region of the
units as the previous ones, with ten empty cells and the borders of six
super-clusters. Europe and Central Asia fill the left third, Latin
America the middle, Sub-Saharan Africa the bottom right, the Middle East
five cells along the bottom, between Europe and Africa, and one on the
right; East Asia and the Pacific hold three cells at the top middle, one
on the right and a large one at the bottom left, South Asia two cells at
the top right. The super-clusters: the top left (Europe), the bottom
left (Europe, the Middle East and East Asia), the middle (Latin America,
East Asia and the Middle East), the top right (mixed), the bottom right
(Sub-Saharan Africa) and a single cell at the
bottom.](mixed-data_files/figure-html/regions-gower-1.png)

The full u-matrices show the structures that the maps find in the data,
whatever the regions (see
[`vignette("yasomi", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/yasomi.md)):
a small cell per unit, coloured by the mean distance between its
prototype and those of its neighbours, and a cell between each pair of
neighbouring units, coloured by the distance between their prototypes.
The distances of the maps cannot be compared, those of Gower’s
coefficient lying between 0 and 1: each map keeps its own scale, with
the borders of its super-clusters.

``` r

compared <- list(balanced = maps$balanced, FAMD = maps$famd, Gower = gower_map)
wrap_plots(lapply(names(compared), function(name) {
  map <- compared[[name]]
  autoplot(map,
    type = "u_matrix", form = "full",
    borders = super_cluster(map, k = 6)$cluster
  ) + ggtitle(name)
}), nrow = 1) &
  theme(legend.position = "bottom")
```

![Three full u-matrices side by side, of the balanced coding, of the
FAMD coding and of Gower's dissimilarity, small hexagonal cells for the
units and between them, coloured from dark purple (small distances) to
yellow (large distances), each map on its own scale (up to about 5, 8
and 0.35), with black borders between the super-clusters. The three are
darkest in their left half. The balanced map has its lightest cells,
yellow and green, around its small super-cluster at the bottom right of
the middle, next to Sub-Saharan Africa, and inside its large middle
super-cluster; the FAMD map has yellow cells in the bottom left corner,
around the cell of North America, and green ones along the top and on
the right; the map of Gower's dissimilarity has a yellow cell at the
bottom, around the cell of Afghanistan, and green ones on the
right.](mixed-data_files/figure-html/u-matrices-1.png)

In the three maps, Europe and Central Asia form a valley of small
distances on the left, the rest of the world being more spread. The
largest distances differ: for the balanced coding, around its small
super-cluster next to Sub-Saharan Africa and inside its large middle
super-cluster, which gathers dissimilar countries of all the regions;
around the rare levels for the FAMD coding (North America, South Asia);
around Afghanistan for Gower’s dissimilarity.

The relational map needs the dissimilarities between new observations
and the training ones to place them (see
[`predict()`](https://rdrr.io/r/stats/predict.html)), and its prototypes
have no coordinates on the variables.

## Other codings and packages

yasomi keeps to the standard codings of factors. Other approaches exist
in dedicated packages, whose results yasomi can map:

- the factorial coordinates of the factorial analysis of mixed data,
  `FactoMineR::FAMD()` or `PCAmixdata::PCAmix()`, are numerical data
  (all the axes give the distances of the FAMD coding above);
- Gower’s dissimilarity is also computed by the gower and StatMatch
  packages, and the manydist package (van de Velden et al., 2026)
  computes several dissimilarities of mixed data, with distances between
  the levels learned from their associations with the other variables:
  dissimilarities fitted by the relational map;
- recipes prepares mixed data in a workflow of tidymodels, merges the
  rare levels (`step_other()`), whose indicators are unstable, and
  imputes the missing values: its indicators are fitted as they are by
  [`som_clust()`](https://fabrice-rossi.github.io/yasomi/reference/som_clust.md)
  (see the [tidyclust
  article](https://fabrice-rossi.github.io/yasomi/articles/tidyclust.html)
  of the website), which otherwise codes the factors as
  [`fit()`](https://generics.r-lib.org/reference/fit.html) does;
- `kohonen::supersom()` fits maps to several layers of variables, a
  factor being a layer of indicators compared by its own distance; the
  clustMixType package clusters mixed data by k-prototypes.

## References

de Carvalho, F. A. T., Bertrand, P. and Simões, E. C. (2016) Batch SOM
algorithms for interval-valued data with automatic weighting of the
variables, *Neurocomputing*, 182, 66–81.

Gower, J. C. (1971) A general coefficient of similarity and some of its
properties, *Biometrics*, 27(4), 857–871.

Pagès, J. (2004) Analyse factorielle de données mixtes, *Revue de
Statistique Appliquée*, 52(4), 93–111.

van de Velden, M., Iodice D’Enza, A., Markos, A. and Cavicchia, C.
(2026) Unbiased mixed-variable distance, *Journal of Computational and
Graphical Statistics*, <doi:10.1080/10618600.2026.2680181>.
