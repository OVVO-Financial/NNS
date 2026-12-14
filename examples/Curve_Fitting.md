NNS vs. Taylor Approximation and Piecewise Linear Regression
================

This page refreshes an archived example with NNS 14.3.1; the code is
unchanged and the figure is redrawn by this build.

These examples highlight the differences in curve fitting between three
methods, all applied to the same sine wave:

- **Taylor approximation.** A Taylor polynomial is close to the function
  only near the point of expansion, here the mean of x. NNS fits the
  entire function.
- **Linear regression segments.** Separate linear segments leave gaps
  between them. The gaps shrink as the number of segments grows, but the
  fit never becomes continuous, because each regression needs a minimum
  number of observations. NNS needs far fewer steps than the
  corresponding linear segmentation.

Each row of the figure below shows one method with one to five terms:
`NNS.reg` of order 1 to 5, Taylor polynomials of degree 1 to 5, and 1 to
5 linear regressions on equal segments of x.

``` r
library(pracma)

x <- seq(0, 4 * pi, pi / 100)
y <- sin(x)
N <- 5
par(mfrow = c(3, N))

# NNS
for (i in 1:N) {
  NNS.reg(x, y, order = i)
}

# Taylor
f.x <- function(x) sin(x)
for (i in 1:N) {
  p <- taylor(f.x, mean(x), i)
  yp <- polyval(p, x)
  plot(x, y, col = "steelblue", ylim = c(-1.5, 1.5),
       main = paste0("Taylor Degree ", i))
  lines(x, yp, col = "red", type = "l", lwd = 3)
}

# Linear regression segments, splitting the data into i equal parts
xy <- data.frame(x = x, y = y)
for (i in 1:N) {
  if (i == 1) {
    # Single linear regression
    plot(xy$x, xy$y, col = "steelblue", main = "1 Linear Regression")
    abline(lm(y ~ x, data = xy), col = "red", lwd = 3)
  } else {
    # Cut the data into i equal segments
    xy$grp <- cut(xy$x, breaks = i, include.lowest = TRUE)
    # Interaction (x * grp) gives each segment its own slope and intercept
    m <- lm(y ~ x * grp, data = xy)
    xy$pred <- predict(m)
    plot(xy$x, xy$y, col = "steelblue", main = paste(i, "Linear Regressions"))
    # Draw each segment separately so lines do not join across breaks
    for (g in levels(xy$grp)) {
      dat <- subset(xy, grp == g)
      dat <- dat[order(dat$x), ]
      lines(dat$x, dat$pred, col = "red", lwd = 3)
    }
  }
}
```

<img src="Curve_Fitting_files/figure-gfm/curve-fitting-1.png" style="display: block; margin: auto;" />

## Reproduce

Build this page from the repository root. It takes a few seconds and
needs the `pracma` package for the Taylor polynomials.

``` sh
Rscript examples/build-examples.R Curve_Fitting.Rmd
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
#> [1] pracma_2.4.4 NNS_14.3.1  
#> 
#> loaded via a namespace (and not attached):
#>  [1] compiler_4.3.3     fastmap_1.1.1      cli_3.6.6          tools_4.3.3       
#>  [5] htmltools_0.5.7    yaml_2.3.8         Rcpp_1.1.2         rmarkdown_2.25    
#>  [9] highr_0.10         knitr_1.45         xfun_0.41          digest_0.6.34     
#> [13] RcppParallel_6.2.1 rlang_1.3.0        evaluate_1.0.5
```
