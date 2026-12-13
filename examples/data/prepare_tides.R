# Build examples/data/tides_6min.csv.gz from the water levels kept on this
# repository's data branch, and check their timing.
#
# Run from the repository root:
#   git fetch origin Data-and-Simulation-Routines
#   git show origin/Data-and-Simulation-Routines:Datasets/tides_csv.csv > /tmp/tides_csv.csv
#   Rscript examples/data/prepare_tides.R /tmp/tides_csv.csv
#
# The source file has NOAA CO-OPS water-level columns: "Date", "Time (GMT)",
# "Predicted (ft)", "Preliminary (ft)" and "Verified (ft)", plus two derived
# columns, tide_feet and dt. It does not record the station or the datum.

source_file <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(source_file)) stop("Give the path to tides_csv.csv")
d <- read.csv(source_file, stringsAsFactors = FALSE)

gmt <- as.POSIXct(paste(d$Date, d$Time..GMT.), format = "%Y/%m/%d %H:%M", tz = "UTC")

# One reading every six minutes, with no gaps or repeats.
stopifnot(!anyNA(gmt), all(diff(as.numeric(gmt)) == 360))

# tide_feet is the verified level where NOAA had verified it and the
# preliminary level otherwise (from 1 July 2019 here).
observed <- ifelse(is.na(d$Verified..ft.), d$Preliminary..ft., d$Verified..ft.)
stopifnot(isTRUE(all.equal(observed, d$tide_feet)), !anyNA(observed))
stamp <- function(t) format(t, "%Y-%m-%d %H:%M")
cat("Readings:", length(gmt), "from", stamp(min(gmt)), "to", stamp(max(gmt)), "GMT\n")
cat("Preliminary rather than verified:", sum(is.na(d$Verified..ft.)), "readings from",
    stamp(min(gmt[is.na(d$Verified..ft.)])), "GMT\n")

# dt is not GMT: it is the same instant written as US Eastern local time
# (EST or EDT) with no zone. Read as UTC, it is 4 or 5 hours early, and the
# hour repeated when daylight saving time ends appears twice.
eastern <- as.POSIXct(d$dt, tz = "America/New_York")
stopifnot(sum(as.numeric(eastern) != as.numeric(gmt), na.rm = TRUE) <= sum(duplicated(d$dt)))
as_utc <- as.POSIXct(d$dt, tz = "UTC")
cat("dt read as UTC minus GMT, hours:",
    paste(sort(unique(round(as.numeric(difftime(as_utc, gmt, units = "hours"))))), collapse = ", "),
    "\nRepeated dt values:", sum(duplicated(d$dt)), "\n")

out <- data.frame(time_gmt = stamp(gmt),
                  observed_ft = observed,
                  noaa_predicted_ft = d$Predicted..ft.)
con <- gzfile("examples/data/tides_6min.csv.gz", "w")
write.csv(out, con, row.names = FALSE, quote = FALSE)
close(con)
cat("Wrote examples/data/tides_6min.csv.gz\n")
