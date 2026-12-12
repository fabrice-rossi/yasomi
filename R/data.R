#' Development indicators of countries
#'
#' Countries described by 19 development indicators of the World Bank
#' (demography, health, economy, education, infrastructure, environment),
#' in the spirit of the poverty map of Kohonen (2001): the indicators are
#' strongly related, nonlinearly, and some are missing, which makes them a
#' good test bed for self-organising maps.
#'
#' Each indicator takes the most recent value of 2019–2023 (retrieved on
#' 2026-12-12, see the attribute `retrieved`). The countries with fewer than
#' 500,000 inhabitants are left out. 121 countries have all the indicators,
#' 51 miss between 1 and 9 of them.
#'
#' The indicators have very different scales and some are skewed: scale
#' them before training a map (for instance with `scale()`), after taking
#' the logarithm of `gdp_per_capita` and `co2_per_capita`.
#'
#' @format A data frame with 172 rows (countries) and 26 columns:
#'
#' - `country`: name of the country (World Bank naming);
#' - `iso3`: ISO 3166-1 alpha-3 code;
#' - `region`: World Bank region (factor with 7 levels);
#' - `income`: World Bank income group, from `"Low income"` to
#'   `"High income"` (ordered levels of a factor);
#' - `longitude`, `latitude`: coordinates of the capital (missing for West
#'   Bank and Gaza);
#' - `population`: total population, usable as observation weights;
#'
#' and the indicators:
#'
#' - `life_expectancy`: life expectancy at birth (years);
#' - `fertility`: births per woman;
#' - `infant_mortality`: deaths before one year per 1,000 live births;
#' - `adolescent_fertility`: births per 1,000 women aged 15–19;
#' - `over_65`: population aged 65 and above (% of the population);
#' - `population_growth`: annual population growth (%);
#' - `urban`: urban population (%);
#' - `gdp_per_capita`: GDP per capita in purchasing power parity (constant
#'   2021 international dollars);
#' - `agriculture`: agriculture, forestry and fishing (% of GDP);
#' - `trade`: exports and imports of goods and services (% of GDP);
#' - `secondary_enrolment`: gross enrolment in secondary school (%, can
#'   exceed 100);
#' - `internet`: individuals using the Internet (%);
#' - `electricity`: access to electricity (% of the population);
#' - `drinking_water`: access to at least basic drinking water (%);
#' - `health_expenditure`: current health expenditure (% of GDP);
#' - `female_labour`: labour force participation of women aged 15 and above
#'   (%);
#' - `co2_per_capita`: CO\eqn{_2} emissions, excluding land use (tonnes per
#'   capita);
#' - `renewable_energy`: renewable energy (% of the final energy
#'   consumption);
#' - `forest`: forest area (% of the land area).
#'
#' @source World Bank, World Development Indicators,
#'   <https://datacatalog.worldbank.org/search/dataset/0037712>, licence
#'   [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), retrieved
#'   through the API of the World Bank by the script `data-raw/countries.R`
#'   of the source repository of yasomi.
#' @references Kohonen, T. (2001). *Self-Organizing Maps* (3rd ed.).
#'   Springer.
#' @examples
#' summary(countries$life_expectancy)
#' table(countries$income)
"countries"

#' Half-hourly electricity demand of Adelaide
#'
#' The electricity demand of Adelaide (South Australia) every half-hour
#' for two years, from 1 April 2005 to 31 March 2007: an aggregated load,
#' whose daily curves vary with the season (heating in winter, air
#' conditioning in summer, when the demand depends strongly on the
#' temperature) and with the day of the week.
#'
#' These are the last two years of the data of the fds package, which
#' start on 6 July 1997, with the demand rounded to the megawatt (at most
#' 0.5 MW from the values of fds).
#'
#' @format A data frame with 35,040 rows (730 days of 48 half-hours, in
#'   time order) and 3 columns:
#'
#' - `date`: the day (class `"Date"`);
#' - `half_hour`: the half-hour of the day, from 1 to 48;
#' - `demand`: the electricity demand (megawatts).
#'
#' @source The data set `SAelectdemand` of the fds package, Shang, H. L.
#'   and Hyndman, R. J., *fds: Functional Data Sets*,
#'   <https://CRAN.R-project.org/package=fds>, licence GPL (>= 2), made into
#'   this data set by the script `data-raw/adelaide_demand.R` of the source
#'   repository of yasomi.
#' @references Magnano, L., Boland, J. W. and Hyndman, R. J. (2008).
#'   Generation of synthetic sequences of half-hourly temperature.
#'   *Environmetrics*, 19(8), 818–835.
#' @examples
#' # the daily curves, one row per day
#' days <- matrix(adelaide_demand$demand, ncol = 48, byrow = TRUE)
#' dim(days)
#' # the mean demand of each half-hour of the day
#' round(colMeans(days))
"adelaide_demand"
