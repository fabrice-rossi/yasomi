## Half-hourly electricity demand of Adelaide
##
## Creates data/adelaide_demand.rda from the half-hourly electricity demand
## in Adelaide (South Australia) of the fds package (Shang and Hyndman,
## licence GPL (>= 2)), from Magnano, Boland and Hyndman (2008). Keeps its
## last two years, from 1 April 2005 to 31 March 2007, with the demand
## rounded to the megawatt (at most 0.5 MW from the values of fds, which
## range from 700 to 2900 MW). Run from the package root:
##
##   Rscript data-raw/adelaide_demand.R
##
## Needs fds (not a dependency of yasomi).

demand <- fds::SAelectdemand$y
## the days of fds run from 6 July 1997 to 31 March 2007, one column each
dates <- as.Date("1997-07-06") + seq_len(ncol(demand)) - 1L
stopifnot(dates[length(dates)] == as.Date("2007-03-31"), nrow(demand) == 48)
kept <- dates >= as.Date("2005-04-01")
adelaide_demand <- data.frame(
  date = rep(dates[kept], each = 48L),
  half_hour = rep(1:48, times = sum(kept)),
  demand = as.integer(round(as.vector(demand[, kept])))
)
stopifnot(nrow(adelaide_demand) == 730L * 48L, !anyNA(adelaide_demand))
save(adelaide_demand,
  file = file.path("data", "adelaide_demand.rda"), compress = "xz"
)
