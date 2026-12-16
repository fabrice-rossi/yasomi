# Neighbouring French départements

The pairs of départements of metropolitan France that share a boundary,
and the pairs linked by the regular ferry lines between Corsica and the
mainland: the graph of the
[departements](https://fabrice-rossi.github.io/yasomi/reference/departements.md),
for instance for
[`project_graph()`](https://fabrice-rossi.github.io/yasomi/reference/project_graph.md)
or a kernel on the graph. Without the ferry lines, Corsica (`"2A"` and
`"2B"`) would be a component of its own.

## Usage

``` r
departements_adjacency
```

## Format

A data frame with 243 rows (pairs) and 4 columns:

- `from`, `to`: codes of the two départements (`departements$code`),
  `from` first in the order of the rows of
  [departements](https://fabrice-rossi.github.io/yasomi/reference/departements.md);

- `link`: `"land"` for a shared boundary (238 pairs), `"sea"` for a
  ferry line (5 pairs), a factor;

- `passengers`: passengers between the two départements on the regular
  lines in 2021, `NA` for the pairs by land.

## Source

Boundaries: Etalab, "Contours administratifs" 2024 (from ADMIN EXPRESS
of IGN, simplified to 100 m), Licence Ouverte 2.0, pairs sharing a
boundary of positive length. Passengers: Ports de commerce de Corse (CCI
de Corse), monthly report on the passengers of December 2021,
<https://www.cci.corsica/wp-content/uploads/2024/07/12-21_Passagers_Detaille.pdf>.
Made into this data set by the script `data-raw/departements.R` of the
source repository of yasomi.

## Details

The ferry lines are those that carry many passengers all year: from
Marseille (Bouches-du-Rhône, `"13"`) and Toulon (Var, `"83"`) to both
départements of Corsica, and from Nice (Alpes-Maritimes, `"06"`) to
Bastia and L'Île-Rousse (Haute-Corse, `"2B"`). The lines from Nice to
Corse-du-Sud (`"2A"`) carried 18,682 passengers in 2021, mostly in
summer, and are left out.

## See also

[departements](https://fabrice-rossi.github.io/yasomi/reference/departements.md)

## Examples

``` r
# the number of neighbours of each département
pairs <- departements_adjacency
neighbours <- table(factor(c(pairs$from, pairs$to), departements$code))
summary(as.vector(neighbours))
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>   2.000   4.000   5.000   5.062   6.000  10.000 
pairs[pairs$link == "sea", ]
#>     from to link passengers
#> 27    06 2B  sea     256440
#> 57    13 2A  sea     363024
#> 58    13 2B  sea     274242
#> 124   2A 83  sea     685029
#> 125   2B 83  sea     682097
```
