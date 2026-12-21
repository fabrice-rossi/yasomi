# Development indicators of countries

Countries described by 19 development indicators of the World Bank
(demography, health, economy, education, infrastructure, environment),
in the spirit of the poverty map of Kohonen (2001): the indicators are
strongly related, nonlinearly, and some are missing, which makes them a
good test bed for self-organising maps.

## Usage

``` r
countries
```

## Format

A data frame with 172 rows (countries) and 26 columns:

- `country`: name of the country (World Bank naming);

- `iso3`: ISO 3166-1 alpha-3 code;

- `region`: World Bank region (factor with 7 levels);

- `income`: World Bank income group, from `"Low income"` to
  `"High income"` (ordered levels of a factor);

- `longitude`, `latitude`: coordinates of the capital (missing for West
  Bank and Gaza);

- `population`: total population, usable as observation weights;

and the indicators:

- `life_expectancy`: life expectancy at birth (years);

- `fertility`: births per woman;

- `infant_mortality`: deaths before one year per 1,000 live births;

- `adolescent_fertility`: births per 1,000 women aged 15–19;

- `over_65`: population aged 65 and above (% of the population);

- `population_growth`: annual population growth (%);

- `urban`: urban population (%);

- `gdp_per_capita`: GDP per capita in purchasing power parity (constant
  2021 international dollars);

- `agriculture`: agriculture, forestry and fishing (% of GDP);

- `trade`: exports and imports of goods and services (% of GDP);

- `secondary_enrolment`: gross enrolment in secondary school (%, can
  exceed 100);

- `internet`: individuals using the Internet (%);

- `electricity`: access to electricity (% of the population);

- `drinking_water`: access to at least basic drinking water (%);

- `health_expenditure`: current health expenditure (% of GDP);

- `female_labour`: labour force participation of women aged 15 and above
  (%);

- `co2_per_capita`: CO\\\_2\\ emissions, excluding land use (tonnes per
  capita);

- `renewable_energy`: renewable energy (% of the final energy
  consumption);

- `forest`: forest area (% of the land area).

## Source

World Bank, World Development Indicators,
<https://datacatalog.worldbank.org/search/dataset/0037712/world-development-indicators>,
licence [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/),
retrieved through the API of the World Bank by the script
`data-raw/countries.R` of the source repository of yasomi.

## Details

Each indicator takes the most recent value of 2019–2023 (retrieved on
2026-12-12, see the attribute `retrieved`). The countries with fewer
than 500,000 inhabitants are left out. 121 countries have all the
indicators, 51 miss between 1 and 9 of them.

The indicators have very different scales and some are skewed: scale
them before training a map (for instance with
[`scale()`](https://rdrr.io/r/base/scale.html)), after taking the
logarithm of `gdp_per_capita` and `co2_per_capita`.

## References

Kohonen, T. (2001). *Self-Organizing Maps* (3rd ed.). Springer.

## Examples

``` r
summary(countries$life_expectancy)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>   54.46   67.38   73.78   73.20   78.54   85.25 
table(countries$income)
#> 
#>          Low income Lower middle income Upper middle income         High income 
#>                  25                  44                  49                  54 
```
