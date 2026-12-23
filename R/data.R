# nolint start: line_length_linter. The URL of the World Bank data.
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
#'   <https://datacatalog.worldbank.org/search/dataset/0037712/world-development-indicators>,
#'   licence [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/),
#'   retrieved through the API of the World Bank by the script
#'   `data-raw/countries.R` of the source repository of yasomi.
#' @references Kohonen, T. (2001). *Self-Organizing Maps* (3rd ed.).
#'   Springer.
#' @examples
#' summary(countries$life_expectancy)
#' table(countries$income)
"countries"
# nolint end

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

#' The French départements at the presidential election of 2022
#'
#' The 96 départements of metropolitan France at the date of the first
#' round of the presidential election of 10 April 2022, described by its
#' results and by 107 socio-economic indicators of INSEE in eleven groups
#' (demography, households, activity, socio-professional categories,
#' commuting, education, housing, income, economic structure, facilities,
#' tourism), in the spirit of the data `presidentielles2002` of the
#' SOMbrero package. [departements_variables] describes each column (group,
#' description, unit, source) and [departements_adjacency] gives the pairs
#' of neighbouring départements.
#'
#' The data are those that existed at the date of the election: stocks at
#' 1 January 2022 (census of 2022, tourist accommodation, populations),
#' annual flows of 2021, the last full year before the election (incomes,
#' births and deaths, business creations, wages), salaried jobs at the end
#' of 2021. Two sources have no edition at that date: Filosofi 2022 was
#' never produced, so the incomes are those of 2021, and the permanent
#' database of facilities (BPE) of 2022 was never published, so the
#' facilities are those of 1 January 2021. The indicators of the census
#' are sums of its bases by IRIS, rounded to four significant digits as
#' all the indicators.
#'
#' Most indicators are percentages of the population given with them. The
#' shares of a partition sum to 100: one of them is redundant. These
#' partitions are the age classes, the diplomas, the six socio-professional
#' categories of the employed persons and the sectors of the salaried jobs.
#' Some indicators are skewed (`density`, `job_ratio`, the tourist
#' accommodation): take their logarithm, and scale the indicators, before
#' training a map. The population is the natural weight of the
#' observations. The strings are written without accents (`"Ariege"`,
#' `"Ile-de-France"`).
#'
#' @format A data frame with 96 rows (départements, in the order of their
#'   codes: `"2A"` and `"2B"`, Corsica, between `"29"` and `"30"`) and 130
#'   columns, in groups:
#'
#' Identification and weights:
#'
#' - `code`: code of the département;
#' - `name`: name of the département;
#' - `region`: region, as since 2016;
#' - `longitude`: longitude of the centroid (degrees);
#' - `latitude`: latitude of the centroid (degrees);
#' - `area`: area (km²);
#' - `population`: municipal population of 2022 (inhabitants);
#'
#' Results of the first round of the presidential election of 10 April 2022
#' (counts):
#'
#' - `registered`: registered voters;
#' - `abstentions`: abstentions;
#' - `blank`: blank votes;
#' - `invalid`: invalid votes, bulletins nuls;
#' - `arthaud`: votes for Nathalie Arthaud;
#' - `roussel`: votes for Fabien Roussel;
#' - `macron`: votes for Emmanuel Macron;
#' - `lassalle`: votes for Jean Lassalle;
#' - `le_pen`: votes for Marine Le Pen;
#' - `zemmour`: votes for Éric Zemmour;
#' - `melenchon`: votes for Jean-Luc Mélenchon;
#' - `hidalgo`: votes for Anne Hidalgo;
#' - `jadot`: votes for Yannick Jadot;
#' - `pecresse`: votes for Valérie Pécresse;
#' - `poutou`: votes for Philippe Poutou;
#' - `dupont_aignan`: votes for Nicolas Dupont-Aignan;
#'
#' Demography (census of 2022, populations of 2016 to 2022, births and deaths
#' of 2021):
#'
#' - `density`: density of the population (inhabitants per km²);
#' - `growth`: mean annual growth of the population, 2016-2022 (%);
#' - `age_0_14`: persons aged 0-14 (% of the population);
#' - `age_15_24`: persons aged 15-24 (% of the population);
#' - `age_25_39`: persons aged 25-39 (% of the population);
#' - `age_40_54`: persons aged 40-54 (% of the population);
#' - `age_55_64`: persons aged 55-64 (% of the population);
#' - `age_65_79`: persons aged 65-79 (% of the population);
#' - `age_80`: persons aged 80 or more (% of the population);
#' - `immigrants`: immigrants, persons born abroad as foreigners (% of the
#'   population);
#' - `foreigners`: foreigners (% of the population);
#' - `birth_rate`: live births in 2021 (per 1,000 inhabitants);
#' - `death_rate`: deaths in 2021 (per 1,000 inhabitants);
#' - `recent_movers`: households settled in their home for less than two years
#'   (% of the households);
#'
#' Households and families (census of 2022):
#'
#' - `living_alone`: persons living alone (% of the persons aged 15 or more);
#' - `married`: married persons (% of the persons aged 15 or more);
#' - `pacs`: persons in a civil union, PACS (% of the persons aged 15 or more);
#' - `divorced`: divorced persons (% of the persons aged 15 or more);
#' - `widowed`: widowed persons (% of the persons aged 15 or more);
#' - `couples_with_children`: couples with children (% of the families);
#' - `couples_without_children`: couples without children (% of the families);
#' - `single_parents`: single-parent families (% of the families);
#' - `step_families`: step-families, with a child of one partner only (% of the
#'   families);
#' - `large_families`: families with three children under 25 or more (% of the
#'   families);
#' - `household_size`: mean number of persons per household;
#'
#' Activity (census of 2022):
#'
#' - `activity_rate`: active persons, employed or unemployed (% of the persons
#'   aged 15-64);
#' - `women_activity_rate`: active women (% of the women aged 15-64);
#' - `unemployment`: unemployed persons, census definition (% of the active
#'   persons aged 15-64);
#' - `youth_unemployment`: unemployed persons, census definition (% of the
#'   active persons aged 15-24);
#' - `part_time`: employed persons working part-time (% of the employed persons
#'   aged 15 or more);
#' - `self_employed`: self-employed persons (% of the employed persons aged 15
#'   or more);
#'
#' Socio-professional categories (census of 2022):
#'
#' - `farmers`: farmers (% of the employed persons aged 15-64);
#' - `craftsmen`: craftsmen, shopkeepers and business owners (% of the employed
#'   persons aged 15-64);
#' - `executives`: executives and higher intellectual professions (% of the
#'   employed persons aged 15-64);
#' - `intermediate`: intermediate professions (% of the employed persons aged
#'   15-64);
#' - `employees`: employees (% of the employed persons aged 15-64);
#' - `workers`: manual workers (% of the employed persons aged 15-64);
#' - `retired`: retired persons (% of the persons aged 15 or more);
#' - `other_inactive`: other persons without a profession, students included (%
#'   of the persons aged 15 or more);
#'
#' Commuting (census of 2022):
#'
#' - `work_in_commune`: employed persons working in their commune of residence
#'   (% of the employed persons aged 15 or more);
#' - `work_elsewhere`: employed persons working in another département (% of
#'   the employed persons aged 15 or more);
#' - `car`: employed persons going to work by car, van or truck (% of the
#'   employed persons aged 15 or more);
#' - `public_transport`: employed persons going to work by public transport (%
#'   of the employed persons aged 15 or more);
#' - `bicycle`: employed persons going to work by bicycle (% of the employed
#'   persons aged 15 or more);
#' - `walking`: employed persons going to work on foot (% of the employed
#'   persons aged 15 or more);
#' - `job_ratio`: jobs in the département per 100 employed residents (jobs per
#'   100);
#'
#' Education (census of 2022):
#'
#' - `no_diploma`: highest diploma: no diploma or primary school certificate (%
#'   of the persons aged 15 or more not in education);
#' - `lower_secondary`: highest diploma: lower secondary diploma, BEPC or
#'   brevet (% of the persons aged 15 or more not in education);
#' - `vocational`: highest diploma: vocational diploma, CAP or BEP (% of the
#'   persons aged 15 or more not in education);
#' - `baccalaureate`: highest diploma: baccalauréat or equivalent (% of the
#'   persons aged 15 or more not in education);
#' - `higher_2`: highest diploma: two years of higher education (% of the
#'   persons aged 15 or more not in education);
#' - `higher_3_4`: highest diploma: three or four years of higher education (%
#'   of the persons aged 15 or more not in education);
#' - `higher_5`: highest diploma: five years of higher education or more (% of
#'   the persons aged 15 or more not in education);
#' - `enrolment_18_24`: persons in education (% of the persons aged 18-24);
#'
#' Housing (census of 2022):
#'
#' - `second_homes`: second homes (% of the dwellings);
#' - `vacant`: vacant dwellings (% of the dwellings);
#' - `houses`: houses (% of the dwellings);
#' - `owners`: main homes occupied by their owners (% of the main homes);
#' - `social_housing`: main homes rented as social housing (% of the main
#'   homes);
#' - `overcrowded`: overcrowded main homes (% of the main homes);
#' - `under_occupied`: markedly under-occupied main homes (% of the main
#'   homes);
#' - `built_before_1946`: main homes built before 1946 (% of the main homes
#'   built before 2020);
#' - `built_since_2006`: main homes built from 2006 to 2019 (% of the main
#'   homes built before 2020);
#' - `no_car`: households without a car (% of the households);
#' - `two_cars`: households with two cars or more (% of the households);
#' - `fuel_oil`: main homes heated by fuel oil (% of the main homes);
#' - `electric_heating`: main homes heated by electricity (% of the main
#'   homes);
#' - `rooms`: mean number of rooms of the main homes (rooms);
#'
#' Income and poverty (Filosofi, incomes of 2021):
#'
#' - `median_income`: median standard of living, disposable income per
#'   consumption unit (euros per year);
#' - `poverty_rate`: poverty rate, below 60 % of the national median (% of the
#'   persons);
#' - `interdecile_ratio`: ratio of the ninth to the first decile of the
#'   standard of living;
#' - `gini`: Gini index of the standard of living;
#' - `taxed_households`: households paying income tax (% of the households);
#' - `income_wages`: share of wages and salaries (% of the disposable income);
#' - `income_self_employment`: share of the income of self-employment (% of the
#'   disposable income);
#' - `income_unemployment`: share of the unemployment benefits (% of the
#'   disposable income);
#' - `income_pensions`: share of the pensions (% of the disposable income);
#' - `income_assets`: share of the income of assets and other income (% of the
#'   disposable income);
#' - `income_benefits`: share of the social benefits (% of the disposable
#'   income);
#' - `income_taxes`: share of the taxes, negative (% of the disposable income);
#'
#' Economic structure (salaried jobs at the end of 2021, business creations and
#' wages of 2021):
#'
#' - `jobs_agriculture`: salaried jobs in agriculture, forestry and fishing (%
#'   of the salaried jobs);
#' - `jobs_industry`: salaried jobs in industry, energy and water included (%
#'   of the salaried jobs);
#' - `jobs_construction`: salaried jobs in construction (% of the salaried
#'   jobs);
#' - `jobs_trade`: salaried jobs in trade and repair of vehicles (% of the
#'   salaried jobs);
#' - `jobs_transport`: salaried jobs in transport and storage (% of the
#'   salaried jobs);
#' - `jobs_hospitality`: salaried jobs in accommodation and food services (% of
#'   the salaried jobs);
#' - `jobs_information_finance`: salaried jobs in information, communication,
#'   finance, insurance and real estate (% of the salaried jobs);
#' - `jobs_business_services`: salaried jobs in scientific, technical,
#'   administrative and support services (% of the salaried jobs);
#' - `jobs_public_services`: salaried jobs in public administration, education,
#'   health and social work (% of the salaried jobs);
#' - `jobs_other_services`: salaried jobs in other services (% of the salaried
#'   jobs);
#' - `business_creations`: business creations in 2021, micro-entrepreneurs
#'   included (per 1,000 inhabitants);
#' - `hourly_wage`: mean net hourly wage in the private sector (euros);
#' - `wage_gender_ratio`: ratio of the mean net hourly wages of women and men;
#' - `wage_executive_ratio`: ratio of the mean net hourly wages of executives
#'   and manual workers;
#'
#' Facilities at 1 January 2021 (BPE 2021):
#'
#' - `general_practitioners`: general practitioners (per 10,000 inhabitants);
#' - `nurses`: nurses (per 10,000 inhabitants);
#' - `pharmacies`: pharmacies (per 10,000 inhabitants);
#' - `elderly_homes`: residential homes for the elderly (per 10,000
#'   inhabitants);
#' - `primary_schools`: nursery and primary schools (per 10,000 inhabitants);
#' - `upper_secondary_schools`: upper secondary schools, lycées (per 10,000
#'   inhabitants);
#' - `supermarkets`: hypermarkets and supermarkets (per 10,000 inhabitants);
#' - `food_shops`: small food shops and bakeries (per 10,000 inhabitants);
#' - `post_offices`: post offices and postal relays (per 10,000 inhabitants);
#' - `cinemas`: cinemas (per 10,000 inhabitants);
#'
#' Tourist accommodation at 1 January 2022:
#'
#' - `hotel_rooms`: hotel rooms (per 1,000 inhabitants);
#' - `campsite_pitches`: campsite pitches (per 1,000 inhabitants);
#' - `other_accommodation`: accommodation units of holiday villages, tourist
#'   residences and hostels (per 1,000 inhabitants).
#'
#' @source Results of the election: Ministère de l'Intérieur, "Élection
#'   présidentielle des 10 et 24 avril 2022 - Résultats définitifs du 1er
#'   tour", file by département,
#'   <https://www.data.gouv.fr/datasets/62581fdf02e05e365ea227a1/> (also
#'   distributed under the Licence Ouverte 2.0 in the "Données des élections
#'   agrégées" of data.gouv.fr).
#'
#'   Indicators: INSEE, licence [Licence Ouverte
#'   2.0](https://www.data.gouv.fr/pages/legal/licences/etalab-2-0): census
#'   of 2022, bases by IRIS (<https://www.insee.fr/fr/statistiques/8647014>,
#'   population; 8647006, activity; 8647010, diplomas; 8647008, couples,
#'   families and households; 8647012, housing) and base of the principal
#'   indicators of employment (8581444); Filosofi 2021 (7756729, 7756855);
#'   Flores 2021 (4991205); Base Tous salariés 2021 (8629963); capacity of
#'   tourist accommodation 2022 (2021703); BPE 2021 (a copy of the file of
#'   INSEE on data.gouv.fr, as INSEE no longer serves it); municipal
#'   populations, births, deaths and business creations through the Melodi
#'   API of INSEE (<https://www.insee.fr/fr/information/8184146>); code officiel
#'   géographique 2022. Areas and centroids: Etalab, "Contours
#'   administratifs" 2024 (from ADMIN EXPRESS of IGN), Licence Ouverte 2.0.
#'
#'   Made into this data set by the script `data-raw/departements.R` of the
#'   source repository of yasomi, which gives the URLs of all the files.
#' @seealso [departements_variables], [departements_adjacency]
#' @examples
#' # the shares of the votes cast for each candidate
#' election <- departements_variables$group == "election"
#' candidates <- setdiff(
#'   departements_variables$variable[election],
#'   c("registered", "abstentions", "blank", "invalid")
#' )
#' shares <- 100 * departements[candidates] / rowSums(departements[candidates])
#' summary(shares[c("macron", "le_pen", "melenchon")])
#' # the indicators of each group
#' table(departements_variables$group)
"departements"

#' Description of the columns of the départements
#'
#' The group, description, unit and source of each column of
#' [departements], in the order of its columns. The groups organise the
#' indicators, for instance for the adaptive weights of groups of
#' variables (`som_adaptive(groups = )`) or for a list of dissimilarities,
#' one per group.
#'
#' @format A data frame with 130 rows (columns of [departements]) and 5
#'   columns:
#'
#' - `variable`: name of the column of [departements];
#' - `group`: group of the column, a factor with 13 levels:
#'   `"identification"`, `"election"`, then the eleven groups of indicators
#'   (`"demography"`, `"households"`, `"activity"`, `"occupations"`,
#'   `"commuting"`, `"education"`, `"housing"`, `"income"`, `"economy"`,
#'   `"facilities"`, `"tourism"`);
#' - `description`: what the column measures (without accents);
#' - `unit`: its unit (empty for the code, the name and the region);
#' - `source`: its source and the year of the data.
#'
#' @source Made with [departements] by the script `data-raw/departements.R`
#'   of the source repository of yasomi.
#' @seealso [departements]
#' @examples
#' # the indicators, by group
#' indicators <- departements_variables[
#'   !departements_variables$group %in% c("identification", "election"),
#' ]
#' groups <- split(indicators$variable, droplevels(indicators$group))
#' lengths(groups)
#' groups$income
"departements_variables"

# nolint start: line_length_linter. The URL of the ferry passengers.
#' Neighbouring French départements
#'
#' The pairs of départements of metropolitan France that share a boundary,
#' and the pairs linked by the regular ferry lines between Corsica and the
#' mainland: the graph of the [departements], for instance for
#' [project_graph()] or a kernel on the graph. Without the ferry lines,
#' Corsica (`"2A"` and `"2B"`) would be a component of its own.
#'
#' The ferry lines are those that carry many passengers all year: from
#' Marseille (Bouches-du-Rhône, `"13"`) and Toulon (Var, `"83"`) to both
#' départements of Corsica, and from Nice (Alpes-Maritimes, `"06"`) to
#' Bastia and L'Île-Rousse (Haute-Corse, `"2B"`). The lines from Nice to
#' Corse-du-Sud (`"2A"`) carried 18,682 passengers in 2021, mostly in
#' summer, and are left out.
#'
#' @format A data frame with 243 rows (pairs) and 4 columns:
#'
#' - `from`, `to`: codes of the two départements (`departements$code`),
#'   `from` first in the order of the rows of [departements];
#' - `link`: `"land"` for a shared boundary (238 pairs), `"sea"` for a
#'   ferry line (5 pairs), a factor;
#' - `passengers`: passengers between the two départements on the regular
#'   lines in 2021, `NA` for the pairs by land.
#'
#' @source Boundaries: Etalab, "Contours administratifs" 2024 (from ADMIN
#'   EXPRESS of IGN, simplified to 100 m), Licence Ouverte 2.0, pairs
#'   sharing a boundary of positive length. Passengers: Ports de commerce
#'   de Corse (CCI de Corse), monthly report on the passengers of December
#'   2021,
#'   <https://www.cci.corsica/wp-content/uploads/2024/07/12-21_Passagers_Detaille.pdf>.
#'   Made into this data set by the script `data-raw/departements.R` of the
#'   source repository of yasomi.
#' @seealso [departements]
#' @examples
#' # the number of neighbours of each département
#' pairs <- departements_adjacency
#' neighbours <- table(factor(c(pairs$from, pairs$to), departements$code))
#' summary(as.vector(neighbours))
#' pairs[pairs$link == "sea", ]
"departements_adjacency"
# nolint end
