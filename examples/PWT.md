Penn World Table: lagged direction, country by country
================

- [Data](#data)
- [One test per country](#one-test-per-country)
- [GDP and productivity](#gdp-and-productivity)
- [Population and GDP](#population-and-gdp)
- [Undervaluation and growth](#undervaluation-and-growth)
- [Distance from the equator](#distance-from-the-equator)
- [Summary](#summary)
- [Reproduce](#reproduce)
- [References](#references)

This page asks three questions of the Penn World Table, one country at a
time. Does GDP growth lead productivity growth? Does population growth
lead GDP growth? Does an undervalued currency lead faster growth? A last
section compares output and growth with distance from the equator.

It replaces a 2019 page built on PWT 9.1. That page read a third element
from `NNS.caus`, which returns only its two named directions, so every
country’s direction came out missing. This version also:

- uses PWT 10.01 from the `pwt10` package;
- works with growth rates. Between trending levels the index spreads
  widely even when the series are unrelated, and Granger tests on
  trending levels are unreliable;
- tests each country’s index with the circular-shift test built into
  `NNS.caus`, and compares the number of significant countries with the
  number chance alone would produce;
- runs Granger tests in both directions on the same data;
- takes capital-city coordinates from the `maps` package;
- drops the `generalCorr` comparison, which failed on growth rates in
  2019.

## Data

PWT 10.01 covers 183 countries from 1950 to 2019. As in 2019, we keep
country-years from 1954 with a population above one million. Growth
rates are annual log differences.

``` r
data("pwt10.01", package = "pwt10")
pwt <- pwt10.01
pwt$isocode <- as.character(pwt$isocode)
pwt$country <- as.character(pwt$country)
pwt <- pwt[pwt$year >= 1954 & !is.na(pwt$pop) & pwt$pop > 1, ]  # pop in millions
pwt <- pwt[order(pwt$isocode, pwt$year), ]

growth <- function(v) c(NA, diff(log(v)))
pwt$gdp_growth <- ave(pwt$rgdpe, pwt$isocode, FUN = growth)  # real GDP, expenditure side
pwt$tfp_growth <- ave(pwt$cwtfp, pwt$isocode, FUN = growth)  # welfare-relevant TFP, USA = 1
pwt$pop_growth <- ave(pwt$pop, pwt$isocode, FUN = growth)
pwt$undervaluation <- -log(pwt$pl_gdpo)                       # exchange rate over PPP, in logs
```

`cwtfp` measures each country’s total factor productivity relative to
the United States, so the United States is 1 in every year and is left
out of the productivity comparison. Rodrik (2008) measures
undervaluation as the exchange rate over purchasing-power parity, the
inverse of the price level `pl_gdpo`; like the 2019 page, we do not
adjust it for income levels as he does.

## One test per country

For each country, `direction_by_country()` keeps the years in which both
series are observed, provided they are consecutive and number at least
30. It then records:

- the index C(cause → effect) from `NNS.caus`, read by name;
- one-sided p-values for each direction from the circular-shift test,
  which compares the observed difference between the two directions with
  the differences obtained after shifting the effect series in time;
- Granger-test p-values for each direction, with the same lag.

``` r
direction_by_country <- function(cause, effect, tau = 1, exclude = character()) {
  rows <- lapply(split(pwt, pwt$isocode), function(d) {
    d <- d[complete.cases(d[, c(cause, effect)]), ]
    if (nrow(d) < 30 || d$isocode[1] %in% exclude || any(diff(d$year) != 1)) return(NULL)
    x <- d[[cause]]
    y <- d[[effect]]
    test <- NNS.caus(x, y, tau = tau, p.value = TRUE, nperm = 199,
                     permute = "shift", seed = 1)
    data.frame(country = d$country[1], years = nrow(d),
               index = test$causation[["C(x--->y)"]],
               p_forward = test$p.value$x_causes_y,
               p_backward = test$p.value$y_causes_x,
               granger_forward = grangertest(y ~ x, order = tau)[2, "Pr(>F)"],
               granger_backward = grangertest(x ~ y, order = tau)[2, "Pr(>F)"])
  })
  do.call(rbind, rows)
}
```

With about 65 years per country, at most about 50 distinct shifts are
far enough from the observed alignment, so the smallest attainable
p-value is about 0.02.

``` r
comparisons <- list(
  "GDP growth → TFP growth" =
    direction_by_country("gdp_growth", "tfp_growth", exclude = "USA"),
  "GDP level → TFP level (2019 form)" =
    direction_by_country("rgdpe", "cwtfp", exclude = "USA"),
  "Population growth → GDP growth" =
    direction_by_country("pop_growth", "gdp_growth"),
  "Undervaluation → GDP growth, 3-year lag" =
    direction_by_country("undervaluation", "gdp_growth", tau = 3)
)
```

If no country had a lagged relation, each test would come out
significant at the 5% level in about one country in twenty. The last
column gives the count that chance would not exceed in 95% of cases,
treating countries as independent.

``` r
tally <- function(r) c(
  Countries = nrow(r),
  "Index above 0.5" = sum(r$index > 0.5),
  "NNS forward" = sum(r$p_forward < 0.05),
  "NNS backward" = sum(r$p_backward < 0.05),
  "Granger forward" = sum(r$granger_forward < 0.05),
  "Granger backward" = sum(r$granger_backward < 0.05),
  "Chance, 95th percentile" = qbinom(0.95, nrow(r), 0.05))
counts <- t(sapply(comparisons, tally))
knitr::kable(counts)
```

|                                         | Countries | Index above 0.5 | NNS forward | NNS backward | Granger forward | Granger backward | Chance, 95th percentile |
|:----------------------------------------|----------:|----------------:|------------:|-------------:|----------------:|-----------------:|------------------------:|
| GDP growth → TFP growth                 |        91 |              57 |          11 |            0 |              26 |                8 |                       8 |
| GDP level → TFP level (2019 form)       |        91 |              71 |           3 |           18 |              21 |               20 |                       8 |
| Population growth → GDP growth          |       119 |              71 |           6 |           10 |              29 |               17 |                      10 |
| Undervaluation → GDP growth, 3-year lag |       119 |              74 |           8 |           11 |              22 |                9 |                      10 |

<div class="figure" style="text-align: center">

<img src="PWT_files/figure-gfm/index-figure-1.png" alt="Each country's index C(cause → effect), one dot per country. Blue: the forward direction is significant at 5%. Black: the backward direction is. Gray: neither."  />
<p class="caption">
Each country’s index C(cause → effect), one dot per country. Blue: the
forward direction is significant at 5%. Black: the backward direction
is. Gray: neither.
</p>

</div>

## GDP and productivity

The 2019 page took it as given that real GDP drives total factor
productivity: economies of scale need scale first. In growth rates,
`NNS.caus` finds the forward direction significant in 11 of 91
countries, where chance would rarely give more than 8, and the backward
direction in 0. The forward countries are Angola, Chile, Ecuador,
Finland, Germany, Italy, Nigeria, Portugal, South Africa, Switzerland
and Venezuela (Bolivarian Republic of). Granger tests agree on the
direction: 26 forward against 8 backward.

In levels, as in 2019, the index exceeds 0.5 for 71 of the 91 countries.
That looks like strong support, but the shift test finds the forward
direction significant in only 3 countries and the backward direction in
18. Two trending series give indices far from 0.5 whatever their
relation, so the share above 0.5 is no evidence. The shift test is also
less reliable here: shifting a trending series moves the end of the
trend next to its start.

TFP is measured from GDP and from capital and labor inputs, so the two
series are linked by construction. A lag from GDP growth to TFP growth
is consistent with the 2019 hypothesis but does not establish it.

## Population and GDP

The 2019 page concluded that population does not drive GDP. With growth
rates, `NNS.caus` finds the forward direction significant in 6 of 119
countries and the backward direction in 10, both within reach of chance
(10). Granger tests reject in 29 countries forward and 17 backward, more
than chance in both directions. The two tests ask different questions:
Granger tests whether past population growth improves a linear forecast
of GDP growth given GDP growth’s own past, while `NNS.caus` compares the
two lagged directions without conditioning on either series’ past.
Neither result singles out population as a driver.

## Undervaluation and growth

Rodrik (2008) found that undervalued currencies go with faster growth,
especially in developing countries. With the 3-year lag of the 2019
page, `NNS.caus` finds the forward direction significant in 8 of 119
countries and the backward direction in 11, against a chance level of
10. Granger tests reject in 22 countries forward and 9 backward.
Rodrik’s result comes from panel regressions on five-year averages with
an income adjustment; country-by-country annual tests like these are a
much weaker design and cannot confirm or reject it.

## Distance from the equator

Hall and Jones (1999) found that output per worker rises with distance
from the equator, which they used as a proxy for the reach of Western
European institutions. The 2019 page compared GDP growth across three
latitude bands instead, using every country-year as an observation. Here
each country counts once.

Capital-city coordinates come from `maps::world.cities` (maps 3.4.2),
matched to PWT country codes with `countrycode`. Where a country has two
capital entries we keep the more populous city. We keep countries with
complete data for 1970 to 2019, the period PWT covers for most
countries, and measure growth per person.

``` r
data("world.cities", package = "maps")
capitals <- world.cities[world.cities$capital == 1, ]
capitals$isocode <- suppressWarnings(
  countrycode(capitals$country.etc, "country.name", "iso3c"))
capitals <- capitals[!is.na(capitals$isocode), ]
capitals <- capitals[order(capitals$isocode, -capitals$pop), ]
capitals <- capitals[!duplicated(capitals$isocode), ]

window <- pwt10.01[pwt10.01$year >= 1970 & pwt10.01$year <= 2019, ]
window$isocode <- as.character(window$isocode)
countries <- do.call(rbind, lapply(split(window, window$isocode), function(d) {
  d <- d[order(d$year), ]
  if (nrow(d) != 50 || anyNA(d[, c("rgdpe", "pop", "emp")]) || min(d$pop) <= 1)
    return(NULL)
  data.frame(isocode = d$isocode[1], country = as.character(d$country[1]),
             growth = mean(diff(log(d$rgdpe / d$pop))),
             pop_growth = mean(diff(log(d$pop))),
             output_per_worker = d$rgdpe[50] / d$emp[50])
}))
countries <- merge(countries, capitals[, c("isocode", "lat")], by = "isocode")
countries$distance <- abs(countries$lat)
countries$band <- cut(countries$distance,
                      quantile(countries$distance, c(0, 1/3, 2/3, 1)),
                      include.lowest = TRUE,
                      labels = c("Nearest the equator", "Middle", "Farthest"))
nrow(countries)
#> [1] 95
```

<div class="figure" style="text-align: center">

<img src="PWT_files/figure-gfm/latitude-figure-1.png" alt="Left: output per worker in 2019. Right: average annual growth of real GDP per person, 1970 to 2019, with the mean of each third of the countries by distance from the equator."  />
<p class="caption">
Left: output per worker in 2019. Right: average annual growth of real
GDP per person, 1970 to 2019, with the mean of each third of the
countries by distance from the equator.
</p>

</div>

``` r
# Output per worker and distance
c(NNS.dep = NNS.dep(countries$distance, log(countries$output_per_worker))$Dependence,
  spearman = cor(countries$distance, countries$output_per_worker, method = "spearman"))
#>   NNS.dep  spearman 
#> 0.7122140 0.7040013

# Growth by band
aggregate(growth ~ band, countries, function(g) round(c(countries = length(g), mean = mean(g)), 4))
#>                  band growth.countries growth.mean
#> 1 Nearest the equator          32.0000      0.0154
#> 2              Middle          31.0000      0.0205
#> 3            Farthest          32.0000      0.0266
NNS.ANOVA(control = split(countries$growth, countries$band), means.only = TRUE,
          pairwise = TRUE, plot = FALSE)
#>                     Nearest the equator    Middle   Farthest
#> Nearest the equator          1.00000000 0.5610203 0.06092309
#> Middle                       0.56102027 1.0000000 0.31638557
#> Farthest                     0.06092309 0.3163856 1.00000000
kruskal.test(growth ~ band, countries)
#> 
#>  Kruskal-Wallis rank sum test
#> 
#> data:  growth by band
#> Kruskal-Wallis chi-squared = 8.3319, df = 2, p-value = 0.01552
```

Output per worker rises with distance from the equator, as Hall and
Jones found: the dependence is 0.71. Growth per person also rises with
distance, from 1.5% a year in the third of countries nearest the equator
to 2.7% in the farthest third (Kruskal-Wallis p = 0.016). `NNS.ANOVA`
reports a certainty, an agreement index between 0 and 1 rather than a
p-value, for each pair of bands. It is 0.56 between the nearest and
middle thirds, 0.32 between the middle and farthest, and 0.06 between
the nearest and farthest: the two ends differ most.

The 2019 page found the farthest band growing slowest. It grouped
countries by signed latitude, so the southern hemisphere fell in the
first band; it used total GDP, which also grows with population, and
population grew faster near the equator (2.4% a year against 0.7% in the
farthest third); and it pooled country-years from different periods.

## Summary

- Read `NNS.caus` results by name: `C(x--->y)` and `C(y--->x)`.
- In growth rates, GDP growth leads TFP growth in more countries than
  chance would give, and TFP growth leads GDP growth in none. In
  trending levels, the same comparison is uninformative.
- Under `NNS.caus`, neither population growth nor undervaluation leads
  GDP growth in more countries than chance would give. Granger tests
  reject that forward direction in more countries than chance would
  give, for both.
- Output per worker and growth per person both rise with distance from
  the equator in PWT 10.01, the second unlike in the 2019 page.
- These are lagged associations between national aggregates. They do not
  control for common shocks or for third variables.

## Reproduce

Build this page from the repository root. It takes about a minute.

``` sh
Rscript examples/build-examples.R PWT.Rmd
```

``` r
sessionInfo()
#> R version 4.3.3 (2024-02-29)
#> Platform: x86_64-pc-linux-gnu (64-bit)
#> Running under: Ubuntu 24.04.5 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.0 
#> LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8    LC_NUMERIC=C        LC_TIME=C          
#>  [4] LC_COLLATE=C        LC_MONETARY=C       LC_MESSAGES=C      
#>  [7] LC_PAPER=C          LC_NAME=C           LC_ADDRESS=C       
#> [10] LC_TELEPHONE=C      LC_MEASUREMENT=C    LC_IDENTIFICATION=C
#> 
#> time zone: Etc/UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] countrycode_1.9.0 maps_3.4.2        lmtest_0.9-40     zoo_1.8-12       
#> [5] pwt10_10.01-0     NNS_14.3.1       
#> 
#> loaded via a namespace (and not attached):
#>  [1] digest_0.6.34      fastmap_1.1.1      xfun_0.41          lattice_0.22-5    
#>  [5] knitr_1.45         htmltools_0.5.7    RcppParallel_6.2.1 rmarkdown_2.25    
#>  [9] cli_3.6.6          grid_4.3.3         compiler_4.3.3     highr_0.10        
#> [13] tools_4.3.3        evaluate_1.0.5     Rcpp_1.1.2         yaml_2.3.8        
#> [17] rlang_1.3.0
```

## References

Feenstra, R. C., Inklaar, R. and Timmer, M. P. (2015). The next
generation of the Penn World Table. *American Economic Review* 105(10),
3150–3182. <https://www.rug.nl/ggdc/productivity/pwt/>

Hall, R. E. and Jones, C. I. (1999). Why do some countries produce so
much more output per worker than others? *Quarterly Journal of
Economics* 114(1), 83–116.

Rodrik, D. (2008). The real exchange rate and economic growth.
*Brookings Papers on Economic Activity* 2008(2), 365–412.
<https://doi.org/10.1353/eca.0.0020>

Viole, F. and Nawrocki, D. (2013). Causation.
<https://ssrn.com/abstract=2273756>
