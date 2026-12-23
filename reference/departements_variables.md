# Description of the columns of the départements

The group, description, unit and source of each column of
[departements](https://fabrice-rossi.github.io/yasomi/reference/departements.md),
in the order of its columns. The groups organise the indicators, for
instance for the adaptive weights of groups of variables
(`som_adaptive(groups = )`) or for a list of dissimilarities, one per
group.

## Usage

``` r
departements_variables
```

## Format

A data frame with 130 rows (columns of
[departements](https://fabrice-rossi.github.io/yasomi/reference/departements.md))
and 5 columns:

- `variable`: name of the column of
  [departements](https://fabrice-rossi.github.io/yasomi/reference/departements.md);

- `group`: group of the column, a factor with 13 levels:
  `"identification"`, `"election"`, then the eleven groups of indicators
  (`"demography"`, `"households"`, `"activity"`, `"occupations"`,
  `"commuting"`, `"education"`, `"housing"`, `"income"`, `"economy"`,
  `"facilities"`, `"tourism"`);

- `description`: what the column measures (without accents);

- `unit`: its unit (empty for the code, the name and the region);

- `source`: its source and the year of the data.

## Source

Made with
[departements](https://fabrice-rossi.github.io/yasomi/reference/departements.md)
by the script `data-raw/departements.R` of the source repository of
yasomi.

## See also

[departements](https://fabrice-rossi.github.io/yasomi/reference/departements.md)

## Examples

``` r
# the indicators, by group
indicators <- departements_variables[
  !departements_variables$group %in% c("identification", "election"),
]
groups <- split(indicators$variable, droplevels(indicators$group))
lengths(groups)
#>  demography  households    activity occupations   commuting   education 
#>          14          11           6           8           7           8 
#>     housing      income     economy  facilities     tourism 
#>          14          12          14          10           3 
groups$income
#>  [1] "median_income"          "poverty_rate"           "interdecile_ratio"     
#>  [4] "gini"                   "taxed_households"       "income_wages"          
#>  [7] "income_self_employment" "income_unemployment"    "income_pensions"       
#> [10] "income_assets"          "income_benefits"        "income_taxes"          
```
