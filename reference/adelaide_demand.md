# Half-hourly electricity demand of Adelaide

The electricity demand of Adelaide (South Australia) every half-hour for
two years, from 1 April 2005 to 31 March 2007: an aggregated load, whose
daily curves vary with the season (heating in winter, air conditioning
in summer, when the demand depends strongly on the temperature) and with
the day of the week.

## Usage

``` r
adelaide_demand
```

## Format

A data frame with 35,040 rows (730 days of 48 half-hours, in time order)
and 3 columns:

- `date`: the day (class `"Date"`);

- `half_hour`: the half-hour of the day, from 1 to 48;

- `demand`: the electricity demand (megawatts).

## Source

The data set `SAelectdemand` of the fds package, Shang, H. L. and
Hyndman, R. J., *fds: Functional Data Sets*,
<https://CRAN.R-project.org/package=fds>, licence GPL (\>= 2), made into
this data set by the script `data-raw/adelaide_demand.R` of the source
repository of yasomi.

## Details

These are the last two years of the data of the fds package, which start
on 6 July 1997, with the demand rounded to the megawatt (at most 0.5 MW
from the values of fds).

## References

Magnano, L., Boland, J. W. and Hyndman, R. J. (2008). Generation of
synthetic sequences of half-hourly temperature. *Environmetrics*, 19(8),
818–835.

## Examples

``` r
# the daily curves, one row per day
days <- matrix(adelaide_demand$demand, ncol = 48, byrow = TRUE)
dim(days)
#> [1] 730  48
# the mean demand of each half-hour of the day
round(colMeans(days))
#>  [1] 1632 1617 1521 1423 1345 1290 1251 1226 1212 1213 1224 1259 1306 1387 1467
#> [16] 1516 1577 1624 1649 1670 1677 1684 1692 1700 1710 1717 1721 1743 1736 1730
#> [31] 1720 1712 1711 1709 1717 1736 1769 1785 1778 1760 1743 1716 1679 1641 1593
#> [46] 1574 1542 1651
```
