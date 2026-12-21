# The French départements at the presidential election of 2022

The 96 départements of metropolitan France at the date of the first
round of the presidential election of 10 April 2022, described by its
results and by 107 socio-economic indicators of INSEE in eleven groups
(demography, households, activity, socio-professional categories,
commuting, education, housing, income, economic structure, facilities,
tourism), in the spirit of the data `presidentielles2002` of the
SOMbrero package.
[departements_variables](https://fabrice-rossi.github.io/yasomi/reference/departements_variables.md)
describes each column (group, description, unit, source) and
[departements_adjacency](https://fabrice-rossi.github.io/yasomi/reference/departements_adjacency.md)
gives the pairs of neighbouring départements.

## Usage

``` r
departements
```

## Format

A data frame with 96 rows (départements, in the order of their codes:
`"2A"` and `"2B"`, Corsica, between `"29"` and `"30"`) and 130 columns,
in groups:

Identification and weights:

- `code`: code of the département;

- `name`: name of the département;

- `region`: region, as since 2016;

- `longitude`: longitude of the centroid (degrees);

- `latitude`: latitude of the centroid (degrees);

- `area`: area (km²);

- `population`: municipal population of 2022 (inhabitants);

Results of the first round of the presidential election of 10 April 2022
(counts):

- `registered`: registered voters;

- `abstentions`: abstentions;

- `blank`: blank votes;

- `invalid`: invalid votes, bulletins nuls;

- `arthaud`: votes for Nathalie Arthaud;

- `roussel`: votes for Fabien Roussel;

- `macron`: votes for Emmanuel Macron;

- `lassalle`: votes for Jean Lassalle;

- `le_pen`: votes for Marine Le Pen;

- `zemmour`: votes for Éric Zemmour;

- `melenchon`: votes for Jean-Luc Mélenchon;

- `hidalgo`: votes for Anne Hidalgo;

- `jadot`: votes for Yannick Jadot;

- `pecresse`: votes for Valérie Pécresse;

- `poutou`: votes for Philippe Poutou;

- `dupont_aignan`: votes for Nicolas Dupont-Aignan;

Demography (census of 2022, populations of 2016 to 2022, births and
deaths of 2021):

- `density`: density of the population (inhabitants per km²);

- `growth`: mean annual growth of the population, 2016-2022 (%);

- `age_0_14`: persons aged 0-14 (% of the population);

- `age_15_24`: persons aged 15-24 (% of the population);

- `age_25_39`: persons aged 25-39 (% of the population);

- `age_40_54`: persons aged 40-54 (% of the population);

- `age_55_64`: persons aged 55-64 (% of the population);

- `age_65_79`: persons aged 65-79 (% of the population);

- `age_80`: persons aged 80 or more (% of the population);

- `immigrants`: immigrants, persons born abroad as foreigners (% of the
  population);

- `foreigners`: foreigners (% of the population);

- `birth_rate`: live births in 2021 (per 1,000 inhabitants);

- `death_rate`: deaths in 2021 (per 1,000 inhabitants);

- `recent_movers`: households settled in their home for less than two
  years (% of the households);

Households and families (census of 2022):

- `living_alone`: persons living alone (% of the persons aged 15 or
  more);

- `married`: married persons (% of the persons aged 15 or more);

- `pacs`: persons in a civil union, PACS (% of the persons aged 15 or
  more);

- `divorced`: divorced persons (% of the persons aged 15 or more);

- `widowed`: widowed persons (% of the persons aged 15 or more);

- `couples_with_children`: couples with children (% of the families);

- `couples_without_children`: couples without children (% of the
  families);

- `single_parents`: single-parent families (% of the families);

- `step_families`: step-families, with a child of one partner only (% of
  the families);

- `large_families`: families with three children under 25 or more (% of
  the families);

- `household_size`: mean number of persons per household;

Activity (census of 2022):

- `activity_rate`: active persons, employed or unemployed (% of the
  persons aged 15-64);

- `women_activity_rate`: active women (% of the women aged 15-64);

- `unemployment`: unemployed persons, census definition (% of the active
  persons aged 15-64);

- `youth_unemployment`: unemployed persons, census definition (% of the
  active persons aged 15-24);

- `part_time`: employed persons working part-time (% of the employed
  persons aged 15 or more);

- `self_employed`: self-employed persons (% of the employed persons aged
  15 or more);

Socio-professional categories (census of 2022):

- `farmers`: farmers (% of the employed persons aged 15-64);

- `craftsmen`: craftsmen, shopkeepers and business owners (% of the
  employed persons aged 15-64);

- `executives`: executives and higher intellectual professions (% of the
  employed persons aged 15-64);

- `intermediate`: intermediate professions (% of the employed persons
  aged 15-64);

- `employees`: employees (% of the employed persons aged 15-64);

- `workers`: manual workers (% of the employed persons aged 15-64);

- `retired`: retired persons (% of the persons aged 15 or more);

- `other_inactive`: other persons without a profession, students
  included (% of the persons aged 15 or more);

Commuting (census of 2022):

- `work_in_commune`: employed persons working in their commune of
  residence (% of the employed persons aged 15 or more);

- `work_elsewhere`: employed persons working in another département (%
  of the employed persons aged 15 or more);

- `car`: employed persons going to work by car, van or truck (% of the
  employed persons aged 15 or more);

- `public_transport`: employed persons going to work by public transport
  (% of the employed persons aged 15 or more);

- `bicycle`: employed persons going to work by bicycle (% of the
  employed persons aged 15 or more);

- `walking`: employed persons going to work on foot (% of the employed
  persons aged 15 or more);

- `job_ratio`: jobs in the département per 100 employed residents (jobs
  per 100);

Education (census of 2022):

- `no_diploma`: highest diploma: no diploma or primary school
  certificate (% of the persons aged 15 or more not in education);

- `lower_secondary`: highest diploma: lower secondary diploma, BEPC or
  brevet (% of the persons aged 15 or more not in education);

- `vocational`: highest diploma: vocational diploma, CAP or BEP (% of
  the persons aged 15 or more not in education);

- `baccalaureate`: highest diploma: baccalauréat or equivalent (% of the
  persons aged 15 or more not in education);

- `higher_2`: highest diploma: two years of higher education (% of the
  persons aged 15 or more not in education);

- `higher_3_4`: highest diploma: three or four years of higher education
  (% of the persons aged 15 or more not in education);

- `higher_5`: highest diploma: five years of higher education or more (%
  of the persons aged 15 or more not in education);

- `enrolment_18_24`: persons in education (% of the persons aged 18-24);

Housing (census of 2022):

- `second_homes`: second homes (% of the dwellings);

- `vacant`: vacant dwellings (% of the dwellings);

- `houses`: houses (% of the dwellings);

- `owners`: main homes occupied by their owners (% of the main homes);

- `social_housing`: main homes rented as social housing (% of the main
  homes);

- `overcrowded`: overcrowded main homes (% of the main homes);

- `under_occupied`: markedly under-occupied main homes (% of the main
  homes);

- `built_before_1946`: main homes built before 1946 (% of the main homes
  built before 2020);

- `built_since_2006`: main homes built from 2006 to 2019 (% of the main
  homes built before 2020);

- `no_car`: households without a car (% of the households);

- `two_cars`: households with two cars or more (% of the households);

- `fuel_oil`: main homes heated by fuel oil (% of the main homes);

- `electric_heating`: main homes heated by electricity (% of the main
  homes);

- `rooms`: mean number of rooms of the main homes (rooms);

Income and poverty (Filosofi, incomes of 2021):

- `median_income`: median standard of living, disposable income per
  consumption unit (euros per year);

- `poverty_rate`: poverty rate, below 60 % of the national median (% of
  the persons);

- `interdecile_ratio`: ratio of the ninth to the first decile of the
  standard of living;

- `gini`: Gini index of the standard of living;

- `taxed_households`: households paying income tax (% of the
  households);

- `income_wages`: share of wages and salaries (% of the disposable
  income);

- `income_self_employment`: share of the income of self-employment (% of
  the disposable income);

- `income_unemployment`: share of the unemployment benefits (% of the
  disposable income);

- `income_pensions`: share of the pensions (% of the disposable income);

- `income_assets`: share of the income of assets and other income (% of
  the disposable income);

- `income_benefits`: share of the social benefits (% of the disposable
  income);

- `income_taxes`: share of the taxes, negative (% of the disposable
  income);

Economic structure (salaried jobs at the end of 2021, business creations
and wages of 2021):

- `jobs_agriculture`: salaried jobs in agriculture, forestry and fishing
  (% of the salaried jobs);

- `jobs_industry`: salaried jobs in industry, energy and water included
  (% of the salaried jobs);

- `jobs_construction`: salaried jobs in construction (% of the salaried
  jobs);

- `jobs_trade`: salaried jobs in trade and repair of vehicles (% of the
  salaried jobs);

- `jobs_transport`: salaried jobs in transport and storage (% of the
  salaried jobs);

- `jobs_hospitality`: salaried jobs in accommodation and food services
  (% of the salaried jobs);

- `jobs_information_finance`: salaried jobs in information,
  communication, finance, insurance and real estate (% of the salaried
  jobs);

- `jobs_business_services`: salaried jobs in scientific, technical,
  administrative and support services (% of the salaried jobs);

- `jobs_public_services`: salaried jobs in public administration,
  education, health and social work (% of the salaried jobs);

- `jobs_other_services`: salaried jobs in other services (% of the
  salaried jobs);

- `business_creations`: business creations in 2021, micro-entrepreneurs
  included (per 1,000 inhabitants);

- `hourly_wage`: mean net hourly wage in the private sector (euros);

- `wage_gender_ratio`: ratio of the mean net hourly wages of women and
  men;

- `wage_executive_ratio`: ratio of the mean net hourly wages of
  executives and manual workers;

Facilities at 1 January 2021 (BPE 2021):

- `general_practitioners`: general practitioners (per 10,000
  inhabitants);

- `nurses`: nurses (per 10,000 inhabitants);

- `pharmacies`: pharmacies (per 10,000 inhabitants);

- `elderly_homes`: residential homes for the elderly (per 10,000
  inhabitants);

- `primary_schools`: nursery and primary schools (per 10,000
  inhabitants);

- `upper_secondary_schools`: upper secondary schools, lycées (per 10,000
  inhabitants);

- `supermarkets`: hypermarkets and supermarkets (per 10,000
  inhabitants);

- `food_shops`: small food shops and bakeries (per 10,000 inhabitants);

- `post_offices`: post offices and postal relays (per 10,000
  inhabitants);

- `cinemas`: cinemas (per 10,000 inhabitants);

Tourist accommodation at 1 January 2022:

- `hotel_rooms`: hotel rooms (per 1,000 inhabitants);

- `campsite_pitches`: campsite pitches (per 1,000 inhabitants);

- `other_accommodation`: accommodation units of holiday villages,
  tourist residences and hostels (per 1,000 inhabitants).

## Source

Results of the election: Ministère de l'Intérieur, "Élection
présidentielle des 10 et 24 avril 2022 - Résultats définitifs du 1er
tour", file by département,
<https://www.data.gouv.fr/datasets/62581fdf02e05e365ea227a1/> (also
distributed under the Licence Ouverte 2.0 in the "Données des élections
agrégées" of data.gouv.fr).

Indicators: INSEE, licence [Licence Ouverte
2.0](https://www.data.gouv.fr/pages/legal/licences/etalab-2-0): census
of 2022, bases by IRIS (<https://www.insee.fr/fr/statistiques/8647014>,
population; 8647006, activity; 8647010, diplomas; 8647008, couples,
families and households; 8647012, housing) and base of the principal
indicators of employment (8581444); Filosofi 2021 (7756729, 7756855);
Flores 2021 (4991205); Base Tous salariés 2021 (8629963); capacity of
tourist accommodation 2022 (2021703); BPE 2021 (a copy of the file of
INSEE on data.gouv.fr, as INSEE no longer serves it); municipal
populations, births, deaths and business creations through the Melodi
API of INSEE (<https://www.insee.fr/fr/information/8184146>); code
officiel géographique 2022. Areas and centroids: Etalab, "Contours
administratifs" 2024 (from ADMIN EXPRESS of IGN), Licence Ouverte 2.0.

Made into this data set by the script `data-raw/departements.R` of the
source repository of yasomi, which gives the URLs of all the files.

## Details

The data are those that existed at the date of the election: stocks at 1
January 2022 (census of 2022, tourist accommodation, populations),
annual flows of 2021, the last full year before the election (incomes,
births and deaths, business creations, wages), salaried jobs at the end
of 2021. Two sources have no edition at that date: Filosofi 2022 was
never produced, so the incomes are those of 2021, and the permanent
database of facilities (BPE) of 2022 was never published, so the
facilities are those of 1 January 2021. The indicators of the census are
sums of its bases by IRIS, rounded to four significant digits as all the
indicators.

Most indicators are percentages of the population given with them. The
shares of a partition sum to 100: one of them is redundant. These
partitions are the age classes, the diplomas, the six socio-professional
categories of the employed persons and the sectors of the salaried jobs.
Some indicators are skewed (`density`, `job_ratio`, the tourist
accommodation): take their logarithm, and scale the indicators, before
training a map. The population is the natural weight of the
observations. The strings are written without accents (`"Ariege"`,
`"Ile-de-France"`).

## See also

[departements_variables](https://fabrice-rossi.github.io/yasomi/reference/departements_variables.md),
[departements_adjacency](https://fabrice-rossi.github.io/yasomi/reference/departements_adjacency.md)

## Examples

``` r
# the shares of the votes cast for each candidate
election <- departements_variables$group == "election"
candidates <- setdiff(
  departements_variables$variable[election],
  c("registered", "abstentions", "blank", "invalid")
)
shares <- 100 * departements[candidates] / rowSums(departements[candidates])
summary(shares[c("macron", "le_pen", "melenchon")])
#>      macron          le_pen         melenchon    
#>  Min.   :17.54   Min.   : 5.538   Min.   :13.21  
#>  1st Qu.:23.76   1st Qu.:22.302   1st Qu.:17.38  
#>  Median :26.79   Median :25.327   Median :19.18  
#>  Mean   :26.71   Mean   :25.147   Mean   :20.03  
#>  3rd Qu.:28.65   3rd Qu.:28.252   3rd Qu.:21.46  
#>  Max.   :37.11   Max.   :39.247   Max.   :49.09  
# the indicators of each group
table(departements_variables$group)
#> 
#> identification       election     demography     households       activity 
#>              7             16             14             11              6 
#>    occupations      commuting      education        housing         income 
#>              8              7              8             14             12 
#>        economy     facilities        tourism 
#>             14             10              3 
```
