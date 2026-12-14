# Render rebuilt examples from the repository root:
#
#   Rscript examples/build-examples.R                     # every example below
#   Rscript examples/build-examples.R Regression_Residuals.Rmd   # one example
#
# Each example knits to GitHub-flavored Markdown beside its source, with its
# figures in <name>_files/. The examples site renders that Markdown to HTML at
# the example's original address (tools/stage_examples_site.sh). The rendered
# Markdown is committed, so the site build does not rerun these analyses.
# Install the current NNS first, e.g. R CMD INSTALL . from the repository root.

examples <- c(
  "Causal_Inference_Amongst_Macroeconomic_Variables_Using_NNS.Rmd",
  "Regression_Residuals.Rmd",
  "PWT.Rmd",
  "VAR_example.Rmd",
  "Bias_and_CI.Rmd",
  "DatasaurusDozen.Rmd",
  "7_Econometric_Reasons.Rmd",
  "xgboost_example.Rmd",
  "Boston_Housing.Rmd",
  "Curve_Fitting.Rmd",
  "Time_Series_Classification_Expanded.Rmd",
  "Time_Series_Classification_Expanded--Nasdaq-.Rmd",
  "Time_Series_Classification.Rmd",
  "tides.Rmd",
  "Sunspots_example.Rmd",
  "Logistic_Comparison.Rmd",
  "prophet_NNS_comparison.Rmd",
  "NNS_MI_vs_MICE.Rmd",
  "Partial Moments Equivalences.Rmd"
)

requested <- commandArgs(trailingOnly = TRUE)
if (length(requested)) {
  unknown <- setdiff(basename(requested), examples)
  if (length(unknown)) stop("Not a rebuilt example: ", paste(unknown, collapse = ", "))
  examples <- basename(requested)
}

if (!requireNamespace("rmarkdown", quietly = TRUE)) stop("Install rmarkdown to render the examples.")
if (!rmarkdown::pandoc_available()) stop("Pandoc is required.")
if (!file.exists(file.path("examples", examples[1]))) stop("Run from the repository root.")

# Knit in a UTF-8 locale, so that non-ASCII text in R output, such as arrows,
# is not escaped as <U+...> when R starts in the C locale.
utf8_locale <- ""
if (!isTRUE(l10n_info()[["UTF-8"]])) {
  for (locale in c("C.UTF-8", "C.utf8", "en_US.UTF-8")) {
    if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", locale)))) {
      utf8_locale <- locale
      break
    }
  }
}

# Each example knits in a new R session, so packages one example attaches
# cannot mask functions in the next or appear in its sessionInfo(). rmarkdown
# knits a source whose name has spaces from a copy whose name has dashes.
# Naming the output, and keeping intermediate files in examples/, keeps each
# page at its source's address.
render_example <- function(example, locale) {
  if (nzchar(locale)) Sys.setlocale("LC_CTYPE", locale)
  rmarkdown::render(file.path("examples", example), envir = new.env(parent = globalenv()),
                    output_file = sub("[.]Rmd$", ".md", example), output_dir = "examples",
                    intermediates_dir = "examples", quiet = TRUE)
  invisible(NULL)
}
for (example in examples) {
  message("Rendering ", example, " with NNS ", utils::packageVersion("NNS"))
  xfun::Rscript_call(render_example, list(example, utf8_locale),
                     fail = paste("Rendering", example, "failed"))
}
