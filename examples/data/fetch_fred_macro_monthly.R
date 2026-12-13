# Build the monthly FRED panel used by
# examples/Causal_Inference_Amongst_Macroeconomic_Variables_Using_NNS.Rmd
#
#   Rscript examples/data/fetch_fred_macro_monthly.R
#
# FRED revises its data, so a later run gives different values. The example
# reads the committed snapshot, fred_macro_monthly.csv, and states its
# download date. Rerun this script only to replace that snapshot.
#
# Each column keeps its own release schedule. A month with no published value
# stays NA, so the panel shows the mixed frequencies and the ragged end that
# NNS.VAR completes in the example.
#   - Monthly series are used as published.
#   - Daily and weekly series are averaged over each month. The current
#     month has not finished and is left out.
#   - Quarterly series are placed in the last month of their quarter.

series <- c(
  # Federal Reserve policy
  WALCL = "Federal Reserve total assets (millions of dollars, weekly)",
  FEDFUNDS = "Effective federal funds rate (percent, monthly)",
  # Labor market
  PAYEMS = "Nonfarm payroll employment (thousands, monthly)",
  UNRATE = "Unemployment rate (percent, monthly)",
  JTSJOL = "Job openings (thousands, monthly)",
  ICSA = "Initial unemployment claims (weekly)",
  # Prices
  CPIAUCSL = "Consumer price index (monthly)",
  CPILFESL = "Consumer price index excluding food and energy (monthly)",
  PCEPI = "PCE price index (monthly)",
  PCEPILFE = "PCE price index excluding food and energy (monthly)",
  IR = "Import price index (monthly)",
  IQ = "Export price index (monthly)",
  # Output, spending and production
  GDPC1 = "Real gross domestic product (billions of chained dollars, quarterly)",
  PCEC96 = "Real personal consumption expenditures (monthly)",
  DSPIC96 = "Real disposable personal income (monthly)",
  RSAFS = "Retail and food services sales (monthly)",
  INDPRO = "Industrial production index (monthly)",
  TCU = "Capacity utilization (percent, monthly)",
  DGORDER = "Durable goods orders (monthly)",
  BUSINV = "Total business inventories (monthly)",
  ULCNFB = "Nonfarm business unit labor costs (quarterly)",
  # Housing and construction
  HOUST = "Housing starts (thousands, monthly)",
  PERMIT = "Building permits (thousands, monthly)",
  TTLCONS = "Total construction spending (monthly)",
  # Trade
  BOPTEXP = "Exports of goods and services (monthly)",
  BOPTIMP = "Imports of goods and services (monthly)",
  # Manufacturing surveys
  GACDISA066MSFRBNY = "Empire State Manufacturing Survey, general business conditions (monthly)",
  GACDFSA066MSFRBPHI = "Philadelphia Fed Manufacturing Business Outlook Survey, general activity (monthly)",
  # Treasury market
  DGS10 = "10-year Treasury yield (percent, daily)",
  T10Y2Y = "10-year minus 2-year Treasury yield spread (percentage points, daily)"
)

# PCEC96, the shortest series, begins in January 2007.
start <- as.Date("2007-01-01")
download_date <- Sys.Date()
current_month <- as.Date(format(download_date, "%Y-%m-01"))
months <- seq(start, current_month, by = "month")
months <- months[months < current_month]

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

to_monthly <- function(obs) {
  month <- format(obs$date, "%Y-%m-01")
  spacing <- stats::median(as.numeric(diff(obs$date)))
  if (spacing <= 8) {
    # Daily or weekly observations: the monthly average.
    values <- tapply(obs$value, month, mean)
  } else if (spacing <= 31) {
    values <- stats::setNames(obs$value, month)
  } else {
    # Quarterly observations are dated by the first month of the quarter.
    first <- as.POSIXlt(obs$date)
    stopifnot(all(first$mon %in% c(0L, 3L, 6L, 9L)))
    first$mon <- first$mon + 2L
    values <- stats::setNames(obs$value, format(as.Date(first), "%Y-%m-01"))
  }
  unname(values[format(months)])
}

panel <- data.frame(date = months)
for (id in names(series)) {
  message("Downloading ", id)
  panel[[id]] <- as.numeric(to_monthly(read_fred(id)))
}

out_dir <- script_dir()
utils::write.csv(panel, file.path(out_dir, "fred_macro_monthly.csv"),
                 row.names = FALSE, na = "")

observed_range <- function(id, f) format(f(panel$date[is.finite(panel[[id]])]))
dictionary <- data.frame(
  series = names(series),
  description = unname(series),
  first_month = vapply(names(series), observed_range, "", f = min),
  last_month = vapply(names(series), observed_range, "", f = max)
)
utils::write.csv(dictionary, file.path(out_dir, "fred_macro_monthly_series.csv"),
                 row.names = FALSE)
writeLines(c(paste("Source: FRED, Federal Reserve Bank of St. Louis,",
                   "https://fred.stlouisfed.org/"),
             paste("Downloaded:", format(download_date)),
             paste("Months:", format(min(months)), "to", format(max(months)))),
           file.path(out_dir, "fred_macro_monthly_provenance.txt"))
message("Wrote ", file.path(out_dir, "fred_macro_monthly.csv"))
