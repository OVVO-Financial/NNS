# Build the data used by examples/prophet_NNS_comparison.Rmd:
#
#   Rscript examples/data/fetch_prophet_comparison.R
#
# retail_sales_monthly.csv: US retail and food services sales, not seasonally
#   adjusted, in millions of dollars (Census Bureau, FRED series RSAFSNA), for
#   January 1992 to May 2016, the 293 months of the retail sales file among
#   prophet's examples, which the archived page used. The Census Bureau
#   revises the series, and these values differ somewhat from that file's.
# spy_daily.csv: daily closes and adjusted closes of the SPDR S&P 500 ETF
#   (SPY) from Yahoo Finance, 3 January 2007 to 31 October 2017, the range
#   quantmod::getSymbols returned by default for the archived page, dated
#   1 November 2017. Yahoo rescales past adjusted closes after each dividend,
#   so a later download gives the same series times a constant.
#
# The example reads the committed files, so it does not change from one build
# to the next. Rerun this script only to replace them.

script_dir <- function() {
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1])))
  else getwd()
}
out_dir <- script_dir()

# Retail sales from FRED.
raw <- utils::read.csv("https://fred.stlouisfed.org/graph/fredgraph.csv?id=RSAFSNA",
                       na.strings = c("", "."), stringsAsFactors = FALSE)
retail <- data.frame(date = as.Date(raw[[1]]), sales = as.numeric(raw[[2]]))
retail <- retail[retail$date >= as.Date("1992-01-01") &
                   retail$date <= as.Date("2016-05-01"), ]
if (nrow(retail) != 293 || anyNA(retail$sales)) stop("Expected 293 complete months of RSAFSNA")
utils::write.csv(data.frame(date = format(retail$date), sales = retail$sales),
                 file.path(out_dir, "retail_sales_monthly.csv"),
                 row.names = FALSE, quote = FALSE)

# SPY from Yahoo Finance. getSymbols treats `to` as exclusive.
spy <- quantmod::getSymbols("SPY", src = "yahoo", from = as.Date("2007-01-01"),
                            to = as.Date("2017-11-01"), auto.assign = FALSE)
spy <- data.frame(date = format(zoo::index(spy)),
                  close = round(as.numeric(quantmod::Cl(spy)), 2),
                  adjusted = round(as.numeric(quantmod::Ad(spy)), 4))
spy <- spy[is.finite(spy$adjusted), ]
if (spy$date[1] != "2007-01-03" || spy$date[nrow(spy)] != "2017-10-31") {
  stop("Unexpected SPY date range: ", spy$date[1], " to ", spy$date[nrow(spy)])
}
utils::write.csv(spy, file.path(out_dir, "spy_daily.csv"), row.names = FALSE, quote = FALSE)

provenance <- c(
  paste("Downloaded:", format(Sys.Date())),
  "",
  sprintf("retail_sales_monthly.csv: FRED series RSAFSNA (Advance Retail Sales: Retail Trade and Food Services, not seasonally adjusted, millions of dollars; source US Census Bureau), %d months, %s to %s. Columns: date (first day of the month), sales.",
          nrow(retail), format(retail$date[1]), format(retail$date[nrow(retail)])),
  "",
  sprintf("spy_daily.csv: Yahoo Finance daily data for SPY (SPDR S&P 500 ETF Trust), downloaded with quantmod::getSymbols, %d trading days, %s to %s. Columns: date, close, adjusted (close adjusted for dividends and splits).",
          nrow(spy), spy$date[1], spy$date[nrow(spy)])
)
writeLines(provenance, file.path(out_dir, "prophet_comparison_provenance.txt"))
cat(provenance, sep = "\n")
