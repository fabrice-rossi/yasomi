## French départements: presidential election of 2022 and indicators (#139)
##
## Creates data/departements.rda, data/departements_variables.rda and
## data/departements_adjacency.rda: the 96 départements of metropolitan
## France at the date of the first round of the presidential election of
## 10 April 2022, described by the results of the election and by 107
## indicators of INSEE, with the pairs of neighbouring départements (35 kB
## in all).
##
## Rule for the dates: stocks at 1 January 2022 (census of 2022, tourist
## accommodation, populations), annual flows of 2021, the last full year
## before the election (incomes, births and deaths, business creations,
## wages, ferry passengers), salaried jobs at the end of 2021. Two sources
## have no edition at the date of the election: Filosofi 2022 was never
## produced (Filosofi 2021 is used) and the BPE 2022 was never published
## (the BPE 2021, facilities at 1 January 2021, is used).
##
## Run from the package root:
##
##   Rscript data-raw/departements.R
##
## The script downloads about 200 MB of files into the directory given by
## the environment variable YASOMI_DATA_CACHE (a temporary directory by
## default), and reuses them when they are there. Needs jsonlite and sf (not
## dependencies of yasomi). The sources are open data: Licence Ouverte 2.0
## of Etalab for INSEE, Etalab and IGN; the election results of the
## Ministry of the Interior are free to reuse (articles L321-1 and L322-1 of
## the code des relations entre le public et l'administration) and are
## republished under the Licence Ouverte 2.0 by data.gouv.fr.

cache <- Sys.getenv("YASOMI_DATA_CACHE", tempdir())
dir.create(cache, showWarnings = FALSE, recursive = TRUE)

insee <- "https://www.insee.fr/fr/statistiques/fichier"
urls <- c(
  election = paste0(
    "https://static.data.gouv.fr/resources/election-presidentielle-des-10-",
    "et-24-avril-2022-resultats-definitifs-du-1er-tour/20220414-152356/",
    "resultats-par-niveau-dpt-t1-france-entiere.txt"
  ),
  boundaries = paste0(
    "https://etalab-datasets.geo.data.gouv.fr/contours-administratifs/",
    "2024/geojson/departements-100m.geojson.gz"
  ),
  departements = paste0(insee, "/6051727/departement_2022.csv"),
  regions = paste0(insee, "/6051727/region_2022.csv"),
  population = paste0(insee, "/8647014/base-ic-evol-struct-pop-2022_csv.zip"),
  activity = paste0(
    insee, "/8647006/base-ic-activite-residents-2022_csv.zip"
  ),
  diplomas = paste0(insee, "/8647010/base-ic-diplomes-formation-2022_csv.zip"),
  families = paste0(
    insee, "/8647008/base-ic-couples-familles-menages-2022_csv.zip"
  ),
  housing = paste0(insee, "/8647012/base-ic-logement-2022_csv.zip"),
  employment = paste0(
    insee, "/8581444/base-cc-emploi-pop-active-2022_csv.zip"
  ),
  filosofi = paste0(insee, "/7756729/base-cc-filosofi-2021-geo2024_csv.zip"),
  distribution = paste0(
    insee, "/7756855/indic-struct-distrib-revenu-2021-SUPRA_csv.zip"
  ),
  flores = paste0(insee, "/4991205/TD_FLORES2021_NA17_TREF_NBSAL_CSV.zip"),
  wages = paste0(insee, "/8629963/base-cc-bases-tous-salaries-2021_csv.zip"),
  tourism = paste0(insee, "/2021703/base-cc-tourisme-2022-geo2022-CSV.zip"),
  ## INSEE no longer serves the BPE 2021: this is a copy of its file on
  ## data.gouv.fr (bpe21_ensemble.csv, year 2021, 2.4 million facilities)
  facilities = paste0(
    "https://static.data.gouv.fr/resources/denombrement-des-equipements-",
    "commerce-services-sante-en-2021/20230201-144503/bpe21-ensemble-csv.zip"
  ),
  ferries = paste0(
    "https://www.cci.corsica/wp-content/uploads/2024/07/",
    "12-21_Passagers_Detaille.pdf"
  )
)

## the path of a file downloaded into the directory cache, downloaded once
fetch <- function(url, cache) {
  path <- file.path(cache, basename(url))
  if (!file.exists(path)) {
    utils::download.file(url, path, mode = "wb", quiet = TRUE)
  }
  path
}

## a CSV file of a zip archive, all columns as text
read_zipped <- function(url, pattern, cache) {
  zip <- fetch(url, cache)
  files <- utils::unzip(zip, list = TRUE)$Name
  file <- grep(pattern, files, value = TRUE)
  stopifnot(length(file) == 1)
  dir <- file.path(cache, sub("\\.zip$", "", basename(zip)))
  utils::unzip(zip, files = file, exdir = dir)
  utils::read.csv(file.path(dir, file),
    sep = ";", colClasses = "character",
    check.names = FALSE, encoding = "UTF-8"
  )
}

## a number written with a decimal point or comma (Filosofi)
number <- function(x) as.numeric(chartr(",", ".", x))

## the département of a commune or an IRIS (first two characters, three
## overseas)
departement_of <- function(code) {
  ifelse(substr(code, 1, 2) == "97", substr(code, 1, 3), substr(code, 1, 2))
}

## the sums by département (in within) of the numeric columns of a table
## of communes or IRIS; Paris, Lyon and Marseille are dropped as whole
## communes when their arrondissements are there
sum_by_departement <- function(within, table, code, columns) {
  missing <- setdiff(columns, names(table))
  if (length(missing) > 0) {
    stop("unknown columns: ", paste(missing, collapse = ", "))
  }
  codes <- table[[code]]
  plm <- c("75056" = "^751", "69123" = "^6938", "13055" = "^132")
  for (city in names(plm)) {
    if (any(grepl(plm[[city]], codes))) {
      table <- table[codes != city, , drop = FALSE]
      codes <- table[[code]]
    }
  }
  departement <- departement_of(substr(codes, 1, 5))
  keep <- departement %in% within
  ## empty values count as zero: four communes of the Cantal have empty
  ## rows in the employment base, whose totals do not miss them
  values <- vapply(table[keep, columns, drop = FALSE], function(x) {
    x[x == ""] <- "0"
    as.numeric(x)
  }, numeric(sum(keep)), USE.NAMES = TRUE)
  stopifnot(!anyNA(values))
  sums <- rowsum(values, departement[keep])
  sums[within, , drop = FALSE]
}

## the values of a Melodi data set by département
melodi <- function(dataset, query) {
  url <- sprintf(
    "https://api.insee.fr/melodi/data/%s?GEO=DEP&%s&maxResult=10000",
    dataset, query
  )
  res <- jsonlite::fromJSON(url, simplifyVector = FALSE)
  stopifnot(is.null(res$paging$`next`))
  obs <- res$observations
  data.frame(
    departement = sub("^[0-9]+-DEP-", "", vapply(
      obs, function(o) o$dimensions$GEO, character(1)
    )),
    value = vapply(obs, function(o) o$measures[[1]]$value, numeric(1))
  )
}

## the value of a Melodi data set for each département of within
melodi_values <- function(within, dataset, query) {
  values <- melodi(dataset, query)
  stopifnot(!anyDuplicated(values$departement))
  out <- stats::setNames(values$value, values$departement)[within]
  stopifnot(!anyNA(out))
  out
}

## the départements and the regions (code officiel géographique 2022)
cog <- utils::read.csv(fetch(urls[["departements"]], cache),
  colClasses = "character"
)
regions <- utils::read.csv(fetch(urls[["regions"]], cache),
  colClasses = "character"
)
cog <- cog[!startsWith(cog$DEP, "97"), ]
metropolitan <- cog$DEP
stopifnot(length(metropolitan) == 96)

departements <- data.frame(
  code = cog$DEP,
  name = cog$LIBELLE,
  region = factor(regions$LIBELLE[match(cog$REG, regions$REG)])
)

## the boundaries: areas, centroids and neighbours
boundaries <- fetch(urls[["boundaries"]], cache)
shapes <- sf::st_read(paste0("/vsigzip/", boundaries), quiet = TRUE)
shapes <- shapes[match(metropolitan, shapes$code), ]
stopifnot(identical(shapes$code, metropolitan))
lambert <- sf::st_transform(shapes, 2154)
centroids <- sf::st_coordinates(sf::st_transform(
  sf::st_centroid(sf::st_geometry(lambert)), 4326
))
departements$longitude <- round(unname(centroids[, "X"]), 4)
departements$latitude <- round(unname(centroids[, "Y"]), 4)
departements$area <- round(as.numeric(sf::st_area(lambert)) / 1e6, 1)

## shared edges (not single points)
touching <- sf::st_relate(lambert, pattern = "F***1****")
land <- do.call(rbind, lapply(seq_along(touching), function(i) {
  j <- touching[[i]]
  j <- j[j > i]
  if (length(j) == 0) {
    return(NULL)
  }
  data.frame(from = metropolitan[i], to = metropolitan[j])
}))

## the population of 2022 (weights) and of 2016 and 2021
population <- read_zipped(urls[["population"]], "^base-ic.*\\.CSV$", cache)
census_population <- sum_by_departement(metropolitan, population, "IRIS", c(
  "P22_POP", "P22_POP0014", "P22_POP1824", "P22_POP2539", "P22_POP4054",
  "P22_POP5564", "P22_POP6579", "P22_POP80P", "P22_POP_IMM", "P22_POP_ETR",
  "C22_POP15P", paste0("C22_POP15P_STAT_GSEC", c(32, 40))
))
municipal <- function(year, within) {
  melodi_values(
    within, "DS_POPULATIONS_HISTORIQUES",
    sprintf("TIME_PERIOD=%d&POPREF_MEASURE=PMUN", year)
  )
}
pop_2016 <- municipal(2016, metropolitan)
pop_2021 <- municipal(2021, metropolitan)
pop_2022 <- municipal(2022, metropolitan)
departements$population <- unname(pop_2022)

## the results of the first round
election <- utils::read.csv(fetch(urls[["election"]], cache),
  sep = ";", header = FALSE, skip = 1, colClasses = "character",
  fileEncoding = "latin1"
)
election <- election[match(metropolitan, election$V1), ]
stopifnot(identical(election$V1, metropolitan))
candidates <- c(
  arthaud = "ARTHAUD", roussel = "ROUSSEL", macron = "MACRON",
  lassalle = "LASSALLE", le_pen = "LE PEN", zemmour = "ZEMMOUR",
  melenchon = "MÉLENCHON", hidalgo = "HIDALGO", jadot = "JADOT",
  pecresse = "PÉCRESSE", poutou = "POUTOU", dupont_aignan = "DUPONT-AIGNAN"
)
## each candidate takes six columns (sex, name, first name, votes, two
## percentages) after the 17 columns of the département
for (k in seq_along(candidates)) {
  stopifnot(all(election[[17 + 6 * (k - 1) + 2]] == candidates[[k]]))
}
departements$registered <- as.numeric(election$V4)
departements$abstentions <- as.numeric(election$V5)
departements$blank <- as.numeric(election$V9)
departements$invalid <- as.numeric(election$V12)
for (k in seq_along(candidates)) {
  departements[[names(candidates)[k]]] <-
    as.numeric(election[[17 + 6 * (k - 1) + 4]])
}
expressed <- as.numeric(election$V15)
stopifnot(all(
  rowSums(departements[names(candidates)]) == expressed,
  departements$registered == departements$abstentions +
    departements$blank + departements$invalid + expressed
))

## the description of the columns, filled as they are made
variables <- data.frame(
  variable = c(
    "code", "name", "region", "longitude", "latitude", "area",
    "population", "registered", "abstentions", "blank", "invalid",
    names(candidates)
  ),
  group = c(rep("identification", 7), rep("election", 4 + 12)),
  description = c(
    "code of the département", "name of the département",
    "region, as since 2016", "longitude of the centroid",
    "latitude of the centroid", "area",
    "municipal population of 2022", "registered voters",
    "abstentions", "blank votes", "invalid votes, bulletins nuls",
    paste(
      "votes for",
      c(
        "Nathalie Arthaud", "Fabien Roussel", "Emmanuel Macron",
        "Jean Lassalle", "Marine Le Pen", "Éric Zemmour",
        "Jean-Luc Mélenchon", "Anne Hidalgo", "Yannick Jadot",
        "Valérie Pécresse", "Philippe Poutou", "Nicolas Dupont-Aignan"
      )
    )
  ),
  unit = c(
    "", "", "", "degrees", "degrees", "km²", "inhabitants",
    rep("persons", 4), rep("votes", 12)
  ),
  source = c(
    rep("COG 2022", 3), rep("Etalab boundaries", 3), "Populations 2022",
    rep("Election 2022", 16)
  )
)

## an indicator, rounded to four significant digits (about the precision
## of the census estimates), and its description
indicator <- function(value, group, description, unit, source) {
  value <- signif(unname(value), 4)
  stopifnot(length(value) == 96, all(is.finite(value)))
  list(value = value, description = data.frame(
    group = group, description = description, unit = unit, source = source
  ))
}
indicators <- list()
percent <- function(part, whole) 100 * part / whole

## demography
p <- census_population
indicators[["density"]] <- indicator(
  departements$population / departements$area, "demography",
  "density of the population", "inhabitants per km²", "Populations 2022"
)
indicators[["growth"]] <- indicator(
  100 * ((pop_2022 / pop_2016)^(1 / 6) - 1), "demography",
  "mean annual growth of the population, 2016-2022", "%",
  "Populations 2016-2022"
)
ages <- c(
  age_0_14 = "P22_POP0014", age_25_39 = "P22_POP2539",
  age_40_54 = "P22_POP4054", age_55_64 = "P22_POP5564",
  age_65_79 = "P22_POP6579", age_80 = "P22_POP80P"
)
age_15_24 <- p[, "P22_POP"] - rowSums(p[, ages])
indicators[["age_0_14"]] <- indicator(
  percent(p[, "P22_POP0014"], p[, "P22_POP"]), "demography",
  "persons aged 0-14", "% of the population", "Census 2022"
)
indicators[["age_15_24"]] <- indicator(
  percent(age_15_24, p[, "P22_POP"]), "demography",
  "persons aged 15-24", "% of the population", "Census 2022"
)
labels <- c(
  age_25_39 = "25-39", age_40_54 = "40-54", age_55_64 = "55-64",
  age_65_79 = "65-79", age_80 = "80 or more"
)
for (name in names(labels)) {
  indicators[[name]] <- indicator(
    percent(p[, ages[[name]]], p[, "P22_POP"]), "demography",
    paste("persons aged", labels[[name]]), "% of the population",
    "Census 2022"
  )
}
indicators[["immigrants"]] <- indicator(
  percent(p[, "P22_POP_IMM"], p[, "P22_POP"]), "demography",
  "immigrants, persons born abroad as foreigners",
  "% of the population", "Census 2022"
)
indicators[["foreigners"]] <- indicator(
  percent(p[, "P22_POP_ETR"], p[, "P22_POP"]), "demography",
  "foreigners", "% of the population", "Census 2022"
)
births <- melodi_values(
  metropolitan, "DS_ETAT_CIVIL_NAIS_COMMUNES",
  "TIME_PERIOD=2021&EC_MEASURE=LVB"
)
deaths <- melodi_values(
  metropolitan, "DS_ETAT_CIVIL_DECES_COMMUNES",
  "TIME_PERIOD=2021&EC_MEASURE=DTH"
)
indicators[["birth_rate"]] <- indicator(
  1000 * births / pop_2021, "demography",
  "live births in 2021", "per 1,000 inhabitants", "État civil 2021"
)
indicators[["death_rate"]] <- indicator(
  1000 * deaths / pop_2021, "demography",
  "deaths in 2021", "per 1,000 inhabitants", "État civil 2021"
)

## households and families
families <- read_zipped(urls[["families"]], "^base-ic.*\\.CSV$", cache)
f <- sum_by_departement(metropolitan, families, "IRIS", c(
  "P22_POP15P", "P22_POP15P_PSEUL", "P22_POP15P_MARIEE",
  "P22_POP15P_PACSEE", "P22_POP15P_DIVORCEE", "P22_POP15P_VEUFS",
  "C22_FAM", "C22_COUPAENF", "C22_COUPSENF", "C22_FAMMONO", "C22_FAMRECOMP",
  "C22_NE24F3", "C22_NE24F4P"
))
indicators[["living_alone"]] <- indicator(
  percent(f[, "P22_POP15P_PSEUL"], f[, "P22_POP15P"]),
  "households", "persons living alone", "% of the persons aged 15 or more",
  "Census 2022"
)
for (name in c("married", "pacs", "divorced", "widowed")) {
  column <- c(
    married = "P22_POP15P_MARIEE", pacs = "P22_POP15P_PACSEE",
    divorced = "P22_POP15P_DIVORCEE", widowed = "P22_POP15P_VEUFS"
  )[[name]]
  indicators[[name]] <- indicator(
    percent(f[, column], f[, "P22_POP15P"]), "households",
    c(
      married = "married persons",
      pacs = "persons in a civil union, PACS",
      divorced = "divorced persons", widowed = "widowed persons"
    )[[name]],
    "% of the persons aged 15 or more", "Census 2022"
  )
}
family_types <- c(
  couples_with_children = "C22_COUPAENF",
  couples_without_children = "C22_COUPSENF",
  single_parents = "C22_FAMMONO", step_families = "C22_FAMRECOMP"
)
descriptions <- c(
  couples_with_children = "couples with children",
  couples_without_children = "couples without children",
  single_parents = "single-parent families",
  step_families = "step-families, with a child of one partner only"
)
for (name in names(family_types)) {
  indicators[[name]] <- indicator(
    percent(f[, family_types[[name]]], f[, "C22_FAM"]), "households",
    descriptions[[name]], "% of the families", "Census 2022"
  )
}
indicators[["large_families"]] <- indicator(
  percent(f[, "C22_NE24F3"] + f[, "C22_NE24F4P"], f[, "C22_FAM"]),
  "households", "families with three children under 25 or more",
  "% of the families", "Census 2022"
)

## housing (and the size of the households, the residential mobility)
housing <- read_zipped(urls[["housing"]], "^base-ic.*\\.CSV$", cache)
h <- sum_by_departement(metropolitan, housing, "IRIS", c(
  "P22_LOG", "P22_RP", "P22_RSECOCC", "P22_LOGVAC", "P22_MAISON", "P22_MEN",
  "P22_PMEN", "P22_MEN_ANEM0002", "P22_RP_PROP", "P22_RP_LOCHLMV",
  "C22_RP_SUROCC_MOD", "C22_RP_SUROCC_ACC", "C22_RP_SOUSOCC_MOD",
  "C22_RP_SOUSOCC_ACC", "C22_RP_SOUSOCC_TACC", "C22_RP_NORME",
  "P22_RP_ACH1919", "P22_RP_ACH1945", "P22_RP_ACH2019", "P22_RP_ACHTOT",
  "P22_RP_VOIT1P", "P22_RP_VOIT2P", "P22_RP_CFIOUL", "P22_RP_CELEC",
  "P22_NBPI_RP"
))
indicators[["household_size"]] <- indicator(
  h[, "P22_PMEN"] / h[, "P22_MEN"], "households",
  "mean number of persons per household", "persons", "Census 2022"
)
indicators[["recent_movers"]] <- indicator(
  percent(h[, "P22_MEN_ANEM0002"], h[, "P22_MEN"]),
  "demography", "households settled in their home for less than two years",
  "% of the households", "Census 2022"
)
occupied <- h[, c(
  "C22_RP_SUROCC_MOD", "C22_RP_SUROCC_ACC", "C22_RP_SOUSOCC_MOD",
  "C22_RP_SOUSOCC_ACC", "C22_RP_SOUSOCC_TACC", "C22_RP_NORME"
)]
housing_indicators <- list(
  second_homes = list(
    h[, "P22_RSECOCC"], h[, "P22_LOG"], "second homes",
    "% of the dwellings"
  ),
  vacant = list(
    h[, "P22_LOGVAC"], h[, "P22_LOG"], "vacant dwellings",
    "% of the dwellings"
  ),
  houses = list(
    h[, "P22_MAISON"], h[, "P22_LOG"], "houses",
    "% of the dwellings"
  ),
  owners = list(
    h[, "P22_RP_PROP"], h[, "P22_RP"], "main homes occupied by their owners",
    "% of the main homes"
  ),
  social_housing = list(
    h[, "P22_RP_LOCHLMV"], h[, "P22_RP"], "main homes rented as social housing",
    "% of the main homes"
  ),
  overcrowded = list(
    h[, "C22_RP_SUROCC_MOD"] + h[, "C22_RP_SUROCC_ACC"], rowSums(occupied),
    "overcrowded main homes", "% of the main homes"
  ),
  under_occupied = list(
    h[, "C22_RP_SOUSOCC_ACC"] + h[, "C22_RP_SOUSOCC_TACC"], rowSums(occupied),
    "markedly under-occupied main homes", "% of the main homes"
  ),
  built_before_1946 = list(
    h[, "P22_RP_ACH1919"] + h[, "P22_RP_ACH1945"], h[, "P22_RP_ACHTOT"],
    "main homes built before 1946", "% of the main homes built before 2020"
  ),
  built_since_2006 = list(
    h[, "P22_RP_ACH2019"], h[, "P22_RP_ACHTOT"],
    "main homes built from 2006 to 2019",
    "% of the main homes built before 2020"
  ),
  no_car = list(
    h[, "P22_RP"] - h[, "P22_RP_VOIT1P"], h[, "P22_RP"],
    "households without a car", "% of the households"
  ),
  two_cars = list(
    h[, "P22_RP_VOIT2P"], h[, "P22_RP"], "households with two cars or more",
    "% of the households"
  ),
  fuel_oil = list(
    h[, "P22_RP_CFIOUL"], h[, "P22_RP"], "main homes heated by fuel oil",
    "% of the main homes"
  ),
  electric_heating = list(
    h[, "P22_RP_CELEC"], h[, "P22_RP"], "main homes heated by electricity",
    "% of the main homes"
  )
)
for (name in names(housing_indicators)) {
  spec <- housing_indicators[[name]]
  indicators[[name]] <- indicator(
    percent(spec[[1]], spec[[2]]), "housing", spec[[3]], spec[[4]],
    "Census 2022"
  )
}
indicators[["rooms"]] <- indicator(
  h[, "P22_NBPI_RP"] / h[, "P22_RP"], "housing",
  "mean number of rooms of the main homes", "rooms", "Census 2022"
)

## activity, occupations and commuting
activity <- read_zipped(urls[["activity"]], "^base-ic.*\\.CSV$", cache)
a <- sum_by_departement(metropolitan, activity, "IRIS", c(
  "P22_POP1564", "P22_ACT1564", "P22_CHOM1564", "P22_ACT1524",
  "P22_CHOM1524", "P22_F1564", "P22_FACT1564", "P22_ACTOCC15P",
  "P22_ACTOCC15P_TP", "P22_NSAL15P", "C22_ACTOCC1564",
  paste0("C22_ACTOCC1564_STAT_GSEC", 11:16), "P22_ACTOCC15P_ILT1",
  "P22_ACTOCC15P_ILT3", "P22_ACTOCC15P_ILT4", "P22_ACTOCC15P_ILT5",
  "C22_ACTOCC15P", "C22_ACTOCC15P_VOIT", "C22_ACTOCC15P_TCOM",
  "C22_ACTOCC15P_VELO", "C22_ACTOCC15P_MAR"
))
indicators[["activity_rate"]] <- indicator(
  percent(a[, "P22_ACT1564"], a[, "P22_POP1564"]),
  "activity", "active persons, employed or unemployed",
  "% of the persons aged 15-64", "Census 2022"
)
indicators[["women_activity_rate"]] <- indicator(
  percent(a[, "P22_FACT1564"], a[, "P22_F1564"]),
  "activity", "active women", "% of the women aged 15-64", "Census 2022"
)
indicators[["unemployment"]] <- indicator(
  percent(a[, "P22_CHOM1564"], a[, "P22_ACT1564"]),
  "activity", "unemployed persons, census definition",
  "% of the active persons aged 15-64", "Census 2022"
)
indicators[["youth_unemployment"]] <- indicator(
  percent(a[, "P22_CHOM1524"], a[, "P22_ACT1524"]),
  "activity", "unemployed persons, census definition",
  "% of the active persons aged 15-24", "Census 2022"
)
indicators[["part_time"]] <- indicator(
  percent(a[, "P22_ACTOCC15P_TP"], a[, "P22_ACTOCC15P"]),
  "activity", "employed persons working part-time",
  "% of the employed persons aged 15 or more", "Census 2022"
)
indicators[["self_employed"]] <- indicator(
  percent(a[, "P22_NSAL15P"], a[, "P22_ACTOCC15P"]),
  "activity", "self-employed persons",
  "% of the employed persons aged 15 or more", "Census 2022"
)
occupations <- c(
  farmers = "farmers", craftsmen = "craftsmen, shopkeepers and business owners",
  executives = "executives and higher intellectual professions",
  intermediate = "intermediate professions", employees = "employees",
  workers = "manual workers"
)
for (k in seq_along(occupations)) {
  indicators[[names(occupations)[k]]] <- indicator(
    percent(
      a[, paste0("C22_ACTOCC1564_STAT_GSEC", 10 + k)], a[, "C22_ACTOCC1564"]
    ),
    "occupations", occupations[[k]], "% of the employed persons aged 15-64",
    "Census 2022"
  )
}
indicators[["retired"]] <- indicator(
  percent(p[, "C22_POP15P_STAT_GSEC32"], p[, "C22_POP15P"]), "occupations",
  "retired persons", "% of the persons aged 15 or more", "Census 2022"
)
indicators[["other_inactive"]] <- indicator(
  percent(p[, "C22_POP15P_STAT_GSEC40"], p[, "C22_POP15P"]), "occupations",
  "other persons without a profession, students included",
  "% of the persons aged 15 or more", "Census 2022"
)
indicators[["work_in_commune"]] <- indicator(
  percent(a[, "P22_ACTOCC15P_ILT1"], a[, "P22_ACTOCC15P"]), "commuting",
  "employed persons working in their commune of residence",
  "% of the employed persons aged 15 or more", "Census 2022"
)
indicators[["work_elsewhere"]] <- indicator(
  percent(
    a[, "P22_ACTOCC15P_ILT3"] + a[, "P22_ACTOCC15P_ILT4"] +
      a[, "P22_ACTOCC15P_ILT5"],
    a[, "P22_ACTOCC15P"]
  ),
  "commuting", "employed persons working in another département",
  "% of the employed persons aged 15 or more", "Census 2022"
)
modes <- c(
  car = "C22_ACTOCC15P_VOIT", public_transport = "C22_ACTOCC15P_TCOM",
  bicycle = "C22_ACTOCC15P_VELO", walking = "C22_ACTOCC15P_MAR"
)
descriptions <- c(
  car = "by car, van or truck", public_transport = "by public transport",
  bicycle = "by bicycle", walking = "on foot"
)
for (name in names(modes)) {
  indicators[[name]] <- indicator(
    percent(a[, modes[[name]]], a[, "C22_ACTOCC15P"]), "commuting",
    paste("employed persons going to work", descriptions[[name]]),
    "% of the employed persons aged 15 or more", "Census 2022"
  )
}
employment <- read_zipped(urls[["employment"]], "^base-cc.*\\.CSV$", cache)
e <- sum_by_departement(
  metropolitan, employment, "CODGEO", c("P22_EMPLT", "P22_ACTOCC")
)
indicators[["job_ratio"]] <- indicator(
  100 * e[, "P22_EMPLT"] / e[, "P22_ACTOCC"], "commuting",
  "jobs in the département per 100 employed residents", "jobs per 100",
  "Census 2022"
)

## education
diplomas <- read_zipped(urls[["diplomas"]], "^base-ic.*\\.CSV$", cache)
d <- sum_by_departement(metropolitan, diplomas, "IRIS", c(
  "P22_NSCOL15P", "P22_NSCOL15P_DIPLMIN", "P22_NSCOL15P_BEPC",
  "P22_NSCOL15P_CAPBEP", "P22_NSCOL15P_BAC", "P22_NSCOL15P_SUP2",
  "P22_NSCOL15P_SUP34", "P22_NSCOL15P_SUP5", "P22_POP1824", "P22_SCOL1824",
  "P22_POP1517"
))
stopifnot(isTRUE(all.equal(
  unname(age_15_24), unname(d[, "P22_POP1517"] + d[, "P22_POP1824"]),
  tolerance = 1e-6
)))
levels <- c(
  no_diploma = "DIPLMIN", lower_secondary = "BEPC", vocational = "CAPBEP",
  baccalaureate = "BAC", higher_2 = "SUP2", higher_3_4 = "SUP34",
  higher_5 = "SUP5"
)
descriptions <- c(
  no_diploma = "no diploma or primary school certificate",
  lower_secondary = "lower secondary diploma, BEPC or brevet",
  vocational = "vocational diploma, CAP or BEP",
  baccalaureate = "baccalauréat or equivalent",
  higher_2 = "two years of higher education",
  higher_3_4 = "three or four years of higher education",
  higher_5 = "five years of higher education or more"
)
for (name in names(levels)) {
  indicators[[name]] <- indicator(
    percent(
      d[, paste0("P22_NSCOL15P_", levels[[name]])],
      d[, "P22_NSCOL15P"]
    ),
    "education", paste("highest diploma:", descriptions[[name]]),
    "% of the persons aged 15 or more not in education", "Census 2022"
  )
}
indicators[["enrolment_18_24"]] <- indicator(
  percent(d[, "P22_SCOL1824"], d[, "P22_POP1824"]),
  "education", "persons in education", "% of the persons aged 18-24",
  "Census 2022"
)

## income and poverty (Filosofi 2021)
filosofi <- read_zipped(
  urls[["filosofi"]], "^cc_filosofi_2021_DEP\\.csv$", cache
)
filosofi <- filosofi[match(metropolitan, filosofi$CODGEO), ]
distribution <- read_zipped(
  urls[["distribution"]], "^FILO2021_DISP_DEP\\.csv$", cache
)
distribution <- distribution[match(metropolitan, distribution$CODGEO), ]
stopifnot(
  identical(filosofi$CODGEO, metropolitan),
  identical(distribution$CODGEO, metropolitan)
)
income <- list(
  median_income = list(
    filosofi$MED21, "median standard of living, disposable income per
    consumption unit", "euros per year"
  ),
  poverty_rate = list(
    filosofi$TP6021, "poverty rate, below 60 % of the national median",
    "% of the persons"
  ),
  interdecile_ratio = list(
    filosofi$RD21, "ratio of the ninth to the first decile of the standard
    of living", "ratio"
  ),
  gini = list(
    distribution$GI21, "Gini index of the standard of living", "index"
  ),
  taxed_households = list(
    filosofi$PIMP21, "households paying income tax", "% of the households"
  ),
  income_wages = list(
    filosofi$PTSA21, "share of wages and salaries",
    "% of the disposable income"
  ),
  income_self_employment = list(
    filosofi$PBEN21, "share of the income of self-employment",
    "% of the disposable income"
  ),
  income_unemployment = list(
    filosofi$PCHO21, "share of the unemployment benefits",
    "% of the disposable income"
  ),
  income_pensions = list(
    filosofi$PPEN21, "share of the pensions", "% of the disposable income"
  ),
  income_assets = list(
    filosofi$PPAT21, "share of the income of assets and other income",
    "% of the disposable income"
  ),
  income_benefits = list(
    filosofi$PPSOC21, "share of the social benefits",
    "% of the disposable income"
  ),
  income_taxes = list(
    filosofi$PIMPOT21, "share of the taxes, negative",
    "% of the disposable income"
  )
)
for (name in names(income)) {
  spec <- income[[name]]
  indicators[[name]] <- indicator(
    number(spec[[1]]), "income", gsub("\\s+", " ", spec[[2]]),
    spec[[3]], "Filosofi 2021"
  )
}

## economic structure: salaried jobs by sector (Flores, end of 2021),
## business creations (Sidé 2021) and wages (Base Tous salariés 2021)
flores <- read_zipped(urls[["flores"]], "^TD_FLORES2021.*\\.csv$", cache)
sectors <- list(
  jobs_agriculture = list("EFF_AZ", "agriculture, forestry and fishing"),
  jobs_industry = list(
    c("EFF_DE", paste0("EFF_C", 1:5)), "industry, energy and water included"
  ),
  jobs_construction = list("EFF_FZ", "construction"),
  jobs_trade = list("EFF_GZ", "trade and repair of vehicles"),
  jobs_transport = list("EFF_HZ", "transport and storage"),
  jobs_hospitality = list("EFF_IZ", "accommodation and food services"),
  jobs_information_finance = list(
    c("EFF_JZ", "EFF_KZ", "EFF_LZ"),
    "information, communication, finance, insurance and real estate"
  ),
  jobs_business_services = list(
    "EFF_MN", "scientific, technical, administrative and support services"
  ),
  jobs_public_services = list(
    "EFF_OQ", "public administration, education, health and social work"
  ),
  jobs_other_services = list("EFF_RU", "other services")
)
columns <- unique(c("EFF_TOT", unlist(lapply(sectors, `[[`, 1))))
jobs <- sum_by_departement(metropolitan, flores, "CODGEO", columns)
stopifnot(isTRUE(all.equal(
  unname(jobs[, "EFF_TOT"]), unname(rowSums(jobs[, columns[-1]]))
)))
for (name in names(sectors)) {
  indicators[[name]] <- indicator(
    percent(
      rowSums(jobs[, sectors[[name]][[1]], drop = FALSE]),
      jobs[, "EFF_TOT"]
    ),
    "economy", paste("salaried jobs in", sectors[[name]][[2]]),
    "% of the salaried jobs", "Flores 2021"
  )
}
creations <- melodi_values(
  metropolitan, "DS_SIDE_CREA_DEP_REG_NAT",
  "TIME_PERIOD=2021&ACTIVITY=_T&LEGAL_FORM=_T&SIDE_MEASURE=BURE"
)
indicators[["business_creations"]] <- indicator(
  1000 * creations / pop_2021, "economy",
  "business creations in 2021, micro-entrepreneurs included",
  "per 1,000 inhabitants", "Sidé 2021"
)
wages <- read_zipped(
  urls[["wages"]], "^cc_bases-tous-salaries_2021_DEP\\.csv$", cache
)
wages <- wages[match(metropolitan, wages$CODGEO), ]
stopifnot(identical(wages$CODGEO, metropolitan))
w <- function(column) number(wages[[column]])
indicators[["hourly_wage"]] <- indicator(
  w("SNHM21"), "economy",
  "mean net hourly wage in the private sector", "euros",
  "Base Tous salariés 2021"
)
indicators[["wage_gender_ratio"]] <- indicator(
  w("SNHMF21") / w("SNHMH21"), "economy",
  "ratio of the mean net hourly wages of women and men", "ratio",
  "Base Tous salariés 2021"
)
indicators[["wage_executive_ratio"]] <- indicator(
  w("SNHMC21") / w("SNHMO21"), "economy",
  "ratio of the mean net hourly wages of executives and manual workers",
  "ratio", "Base Tous salariés 2021"
)

## facilities (BPE 2021) per 10,000 inhabitants of 2021
facilities <- read_zipped(urls[["facilities"]], "^bpe21_ensemble\\.csv$", cache)
stopifnot(all(facilities$AN == "2021"))
facilities <- facilities[facilities$DEP %in% metropolitan, ]
counts <- tapply(
  as.numeric(facilities$NB_EQUIP),
  list(factor(facilities$DEP, metropolitan), facilities$TYPEQU), sum,
  default = 0
)
types <- list(
  general_practitioners = list("D201", "general practitioners"),
  nurses = list("D232", "nurses"),
  pharmacies = list("D307", "pharmacies"),
  elderly_homes = list("D401", "residential homes for the elderly"),
  primary_schools = list(
    c("C101", "C102", "C104", "C105"), "nursery and primary schools"
  ),
  upper_secondary_schools = list(
    c("C301", "C302", "C303"), "upper secondary schools, lycées"
  ),
  supermarkets = list(c("B101", "B102"), "hypermarkets and supermarkets"),
  food_shops = list(
    c("B201", "B202", "B203"), "small food shops and bakeries"
  ),
  post_offices = list(
    c("A206", "A207", "A208"), "post offices and postal relays"
  ),
  cinemas = list("F303", "cinemas")
)
for (name in names(types)) {
  codes <- types[[name]][[1]]
  stopifnot(all(codes %in% colnames(counts)))
  indicators[[name]] <- indicator(
    1e4 * rowSums(counts[, codes, drop = FALSE]) / pop_2021,
    "facilities", types[[name]][[2]], "per 10,000 inhabitants", "BPE 2021"
  )
}

## tourism (1 January 2022) per 1,000 inhabitants
tourism <- read_zipped(urls[["tourism"]], "^base-cc-tourisme.*\\.csv$", cache)
t <- sum_by_departement(metropolitan, tourism, "CODGEO", c(
  "HTCH22", "CPGE22", "VVUH22", "RTUH22", "AJCSUH22"
))
indicators[["hotel_rooms"]] <- indicator(
  1000 * t[, "HTCH22"] / pop_2022, "tourism",
  "hotel rooms", "per 1,000 inhabitants", "Tourism 2022"
)
indicators[["campsite_pitches"]] <- indicator(
  1000 * t[, "CPGE22"] / pop_2022, "tourism",
  "campsite pitches", "per 1,000 inhabitants", "Tourism 2022"
)
indicators[["other_accommodation"]] <- indicator(
  1000 * (t[, "VVUH22"] + t[, "RTUH22"] + t[, "AJCSUH22"]) / pop_2022,
  "tourism",
  "accommodation units of holiday villages, tourist residences and hostels",
  "per 1,000 inhabitants", "Tourism 2022"
)

departements[names(indicators)] <- lapply(indicators, `[[`, "value")
variables <- rbind(variables, data.frame(
  variable = names(indicators),
  do.call(rbind, lapply(indicators, `[[`, "description"))
))

groups <- c(
  "identification", "election", "demography", "households", "activity",
  "occupations", "commuting", "education", "housing", "income", "economy",
  "facilities", "tourism"
)
stopifnot(setequal(groups, variables$group))
variables$group <- factor(variables$group, levels = groups)
variables <- variables[order(variables$group), ]
rownames(variables) <- NULL
departements <- departements[variables$variable]
rownames(departements) <- NULL

## the adjacency: shared boundaries and the ferry lines of Corsica (the
## pairs with regular lines all year, passengers of 2021 from the monthly
## report of the ports of Corsica, December 2021)
ferry_text <- system2("pdftotext",
  c("-layout", shQuote(fetch(urls[["ferries"]], cache)), "-"),
  stdout = TRUE
)
ferry_text <- paste(ferry_text, collapse = "\n")
ports <- c(
  AJACCIO = "2A", BASTIA = "2B", "L'ILE-ROUSSE" = "2B",
  "PORTO-VECCHIO" = "2A", PROPRIANO = "2A"
)
mainland <- c(Marseille = "13", Toulon = "83", Nice = "06")
sections <- strsplit(ferry_text, "PORT DE COMMERCE D[E']\\s*'?\\s*")[[1]]
passengers <- matrix(0, 2, 3, dimnames = list(c("2A", "2B"), mainland))
for (section in sections[-1]) {
  port <- trimws(strsplit(section, "\n")[[1]][1])
  if (!port %in% names(ports)) next
  for (city in names(mainland)) {
    ## the line of the city: passengers of December and of the year, each
    ## followed by its change
    count <- "([0-9]{1,3}(?: [0-9]{3})*)"
    pattern <- paste0(
      "\n\\s*", city, "\\s+", count, "\\s+\\S+\\s+", city, "\\s+", count
    )
    match <- regmatches(section, regexec(pattern, section, perl = TRUE))[[1]]
    if (length(match) == 0) next
    passengers[ports[[port]], mainland[[city]]] <-
      passengers[ports[[port]], mainland[[city]]] +
      as.numeric(gsub(" ", "", match[3]))
  }
}
stopifnot(sum(passengers) == 637266 + 1367126 + 275122)
sea <- data.frame(
  from = c("13", "13", "83", "83", "06"),
  to = c("2A", "2B", "2A", "2B", "2B")
)
sea$passengers <- passengers[cbind(sea$to, sea$from)]
land$passengers <- NA_real_
departements_adjacency <- rbind(
  cbind(land, link = "land"), cbind(sea, link = "sea")
)[, c("from", "to", "link", "passengers")]
departements_adjacency$link <- factor(departements_adjacency$link,
  levels = c("land", "sea")
)
## each pair in the order of the départements (2A and 2B come after 29)
swap <- match(departements_adjacency$from, metropolitan) >
  match(departements_adjacency$to, metropolitan)
departements_adjacency[swap, c("from", "to")] <-
  departements_adjacency[swap, c("to", "from")]
departements_adjacency <- departements_adjacency[order(
  match(departements_adjacency$from, metropolitan),
  match(departements_adjacency$to, metropolitan)
), ]
rownames(departements_adjacency) <- NULL
stopifnot(
  nrow(departements_adjacency) == 243,
  all(departements_adjacency$from %in% metropolitan),
  all(departements_adjacency$to %in% metropolitan)
)

departements_variables <- variables

## the strings in ASCII: R CMD check notes the marked UTF-8 strings of the
## data sets
ascii <- function(x) {
  if (is.factor(x)) {
    levels(x) <- ascii(levels(x))
    return(x)
  }
  if (!is.character(x)) {
    return(x)
  }
  x <- gsub("\u00b2", "2", x)
  out <- iconv(x, "UTF-8", "ASCII//TRANSLIT")
  stopifnot(!anyNA(out), !grepl("[?]", out[!grepl("[?]", x)]))
  out
}
departements[] <- lapply(departements, ascii)
departements_variables[] <- lapply(departements_variables, ascii)
departements_adjacency[] <- lapply(departements_adjacency, ascii)
for (table in list(departements, departements_variables)) {
  for (column in table) {
    text <- if (is.factor(column)) levels(column) else column
    if (is.character(text)) stopifnot(all(!grepl("[^ -~]", text)))
  }
}
save(departements, file = "data/departements.rda", compress = "xz")
save(departements_variables,
  file = "data/departements_variables.rda",
  compress = "xz"
)
save(departements_adjacency,
  file = "data/departements_adjacency.rda",
  compress = "xz"
)
