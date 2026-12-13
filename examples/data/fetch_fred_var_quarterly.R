# Build the quarterly FRED data used by examples/VAR_example.Rmd
#
#   Rscript examples/data/fetch_fred_var_quarterly.R
#
# These are the three series of Lutz Kilian's VAR illustration: the federal
# funds rate, real GNP and the GNP deflator. FRED revises its data, so a later
# run gives different values. The example reads the committed snapshot,
# fred_var_quarterly.csv, and states its download date. Rerun this script only
# to replace that snapshot.
#
# The monthly funds rate is averaged over each quarter. Quarters are dated by
# their first month. The panel starts in the third quarter of 1954, the first
# full quarter of the funds rate, and ends with the last quarter in which all
# three series are published.

series <- c(
  FEDFUNDS = "Effective federal funds rate (percent, monthly, averaged over the quarter)",
  GNPC96 = "Real gross national product (billions of chained 2017 dollars, quarterly)",
  GNPDEF = "Gross national product implicit price deflator (2017 = 100, quarterly)"
)

script_dir <- function() {
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1])))
  else getwd()
}

read_fred <- function(id) {
  url <- paste0("https://fred.stlouisfed.org/graph/fredgraph.csv?id=", id)
  raw <- utils::read.csv(url, na.strings = c("", "."), stringsAsFactors = FALSE)
  obs <- data.frame(date = as.Date(raw[[1]]), value = as.numeric(raw[[2]]))
  obs[is.finite(obs$value), ]
}

quarter_start <- function(date) {
  d <- as.POSIXlt(date)
  d$mon <- 3L * (d$mon %/% 3L)
  d$mday <- 1L
  as.Date(d)
}

to_quarterly <- function(obs) {
  quarter <- quarter_start(obs$date)
  months <- tapply(obs$date, quarter, length)
  values <- tapply(obs$value, quarter, mean)
  spacing <- stats::median(as.numeric(diff(obs$date)))
  # A monthly series counts only in quarters with all three months published.
  if (spacing <= 31) values <- values[months == 3]
  values
}

download_date <- Sys.Date()
quarterly <- lapply(names(series), function(id) {
  message("Downloading ", id)
  to_quarterly(read_fred(id))
})
names(quarterly) <- names(series)

common <- Reduce(intersect, lapply(quarterly, names))
common <- sort(common[common >= "1954-07-01"])
panel <- data.frame(quarter = as.Date(common))
for (id in names(series)) panel[[id]] <- unname(quarterly[[id]][common])

out_dir <- script_dir()
utils::write.csv(panel, file.path(out_dir, "fred_var_quarterly.csv"), row.names = FALSE)
utils::write.csv(data.frame(series = names(series), description = unname(series)),
                 file.path(out_dir, "fred_var_quarterly_series.csv"), row.names = FALSE)
writeLines(c(paste("Source: FRED, Federal Reserve Bank of St. Louis,",
                   "https://fred.stlouisfed.org/"),
             paste("Downloaded:", format(download_date)),
             paste("Quarters:", format(min(panel$quarter)), "to", format(max(panel$quarter)))),
           file.path(out_dir, "fred_var_quarterly_provenance.txt"))
