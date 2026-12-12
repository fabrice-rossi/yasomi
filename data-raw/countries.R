## Country development indicators (#60)
##
## Creates data/countries.rda from the World Development Indicators of the
## World Bank (https://datacatalog.worldbank.org/search/dataset/0037712,
## licence CC BY 4.0), through its API (https://api.worldbank.org/v2/).
## Run from the package root:
##
##   Rscript data-raw/countries.R
##
## Each indicator takes the most recent value of 2019-2023. The World Bank
## revises its data: running the script again later may give slightly
## different values; the dataset shipped with the package is the reference.
## Needs jsonlite (not a dependency of yasomi).

indicators <- c(
  life_expectancy = "SP.DYN.LE00.IN",
  fertility = "SP.DYN.TFRT.IN",
  infant_mortality = "SP.DYN.IMRT.IN",
  adolescent_fertility = "SP.ADO.TFRT",
  over_65 = "SP.POP.65UP.TO.ZS",
  population_growth = "SP.POP.GROW",
  urban = "SP.URB.TOTL.IN.ZS",
  gdp_per_capita = "NY.GDP.PCAP.PP.KD",
  agriculture = "NV.AGR.TOTL.ZS",
  trade = "NE.TRD.GNFS.ZS",
  secondary_enrolment = "SE.SEC.ENRR",
  internet = "IT.NET.USER.ZS",
  electricity = "EG.ELC.ACCS.ZS",
  drinking_water = "SH.H2O.BASW.ZS",
  health_expenditure = "SH.XPD.CHEX.GD.ZS",
  female_labour = "SL.TLF.CACT.FE.ZS",
  co2_per_capita = "EN.GHG.CO2.PC.CE.AR5",
  renewable_energy = "EG.FEC.RNEW.ZS",
  forest = "AG.LND.FRST.ZS"
)
years <- 2019:2023
min_population <- 5e5

api <- "https://api.worldbank.org/v2"
fetch <- function(path) {
  jsonlite::fromJSON(paste0(api, path))[[2]]
}

## the economies (the aggregates have no region) and their metadata
meta <- fetch("/country?format=json&per_page=400")
meta <- meta[meta$region$id != "NA", ]

## the most recent value of each indicator over the years
latest <- function(code) {
  res <- fetch(sprintf(
    "/country/all/indicator/%s?date=%d:%d&format=json&per_page=20000",
    code, min(years), max(years)
  ))
  values <- data.frame(
    iso3 = res$countryiso3code, year = as.integer(res$date),
    value = res$value
  )
  values <- values[!is.na(values$value), ]
  values <- values[order(values$iso3, -values$year), ]
  values <- values[!duplicated(values$iso3), ]
  stats::setNames(values$value, values$iso3)
}

population <- latest("SP.POP.TOTL")
values <- lapply(indicators, latest)

countries <- data.frame(
  country = meta$name,
  iso3 = meta$id,
  region = trimws(meta$region$value),
  income = trimws(meta$incomeLevel$value),
  longitude = as.numeric(meta$longitude),
  latitude = as.numeric(meta$latitude),
  population = unname(population[meta$id])
)
for (name in names(indicators)) {
  countries[[name]] <- unname(values[[name]][meta$id])
}
populous <- !is.na(countries$population) &
  countries$population >= min_population
countries <- countries[populous, ]
countries <- countries[order(countries$country), ]
countries$region <- factor(countries$region)
countries$income <- factor(countries$income,
  levels = c(
    "Low income", "Lower middle income", "Upper middle income",
    "High income"
  )
)
rownames(countries) <- NULL
attr(countries, "retrieved") <- Sys.Date()

save(countries, file = "data/countries.rda", compress = "xz")
