# Build the daily index snapshots used by the S&P 500 and Nasdaq
# similar-period examples:
#
#   Rscript examples/data/fetch_yahoo_indices.R
#
# Downloads the daily closes of the S&P 500 (^GSPC, from 1950) and the Nasdaq
# Composite (^IXIC, from its first day in 1971) from Yahoo Finance through the
# fixed end date below, and writes one CSV per index with columns date and
# close. For an index the adjusted close equals the close; the script checks
# this. The examples read the committed snapshots, so they do not change from
# one build to the next. Rerun this script, with a new end date, only to
# replace them.

end_date <- as.Date("2026-12-11")

indices <- list(
  sp500 = list(symbol = "^GSPC", from = as.Date("1950-01-01"),
               name = "S&P 500 index"),
  nasdaq = list(symbol = "^IXIC", from = as.Date("1971-01-01"),
                name = "Nasdaq Composite index")
)

script_dir <- function() {
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1])))
  else getwd()
}

out_dir <- script_dir()
provenance <- c(
  "Source: Yahoo Finance daily index data, downloaded with quantmod::getSymbols.",
  paste("Downloaded:", format(Sys.Date())),
  paste("End date requested:", format(end_date)),
  "Columns: date, close (index level at the close).",
  "")

for (key in names(indices)) {
  spec <- indices[[key]]
  # getSymbols treats `to` as exclusive, so ask for the day after the end date.
  prices <- quantmod::getSymbols(spec$symbol, src = "yahoo", from = spec$from,
                                 to = end_date + 1, auto.assign = FALSE)
  close <- as.numeric(quantmod::Cl(prices))
  adjusted <- as.numeric(quantmod::Ad(prices))
  if (!isTRUE(all.equal(close, adjusted))) stop(spec$symbol, ": adjusted close differs from close")
  # Levels are quoted to two decimals; rounding removes floating-point noise.
  snapshot <- data.frame(date = format(zoo::index(prices)), close = round(close, 2))
  snapshot <- snapshot[is.finite(snapshot$close), ]
  if (any(snapshot$date > format(end_date))) stop(spec$symbol, ": rows after the end date")
  file <- file.path(out_dir, paste0(key, "_daily.csv"))
  utils::write.csv(snapshot, file, row.names = FALSE, quote = FALSE)
  provenance <- c(provenance, sprintf("%s (%s): %s, %d trading days, %s to %s.",
                                      basename(file), spec$symbol, spec$name,
                                      nrow(snapshot), snapshot$date[1],
                                      snapshot$date[nrow(snapshot)]))
}

writeLines(provenance, file.path(out_dir, "yahoo_indices_provenance.txt"))
cat(provenance, sep = "\n")
