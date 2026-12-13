Regression residuals: fitted and held out
================

- [Data](#data)
- [Models](#models)
- [The linear process](#the-linear-process)
- [The quadratic process](#the-quadratic-process)
- [What the residuals show](#what-the-residuals-show)
- [Reproduce](#reproduce)

A residual plot puts a model’s predictions on the x-axis and its
residuals, actual minus predicted, on the y-axis. A smoother through the
residuals should stay near zero across the whole range of predictions.
Where it bends away, the model is missing part of the structure.
[Win-Vector explains why the predictions belong on the
x-axis](http://www.win-vector.com/blog/2019/09/why-do-we-plot-predictions-on-the-x-axis/).

This page replaces a 2019 example. That page meant to show
cross-validated `NNS` residuals, but it passed the training rows to
`NNS.stack` as test rows and then overwrote the result with the fitted
values of `NNS.reg`. Its “CV” plots showed fitted residuals.

Here every model gets two sets of residuals:

- **Fitted.** Each observation is predicted by a model fitted to all 100
  observations, itself included.
- **Held out.** Each observation is predicted by a model fitted to the
  other 99 (leave-one-out).

A flexible model can follow the noise in its own training data, so its
fitted residuals look better than its held-out residuals. Only the
held-out residuals show how the model predicts an observation it has not
seen.

## Data

Two processes like those on the 2019 page, with 100 observations each.

``` r
set.seed(34524)
n <- 100
x1 <- runif(n)
x2 <- runif(n)
noise <- 0.25 * rnorm(n)
x3 <- runif(n)

# Linear: noise standard deviation 0.25
linear <- list(X = data.frame(x1, x2), y = x1 + x2 + noise)

# Quadratic in x3. As on the 2019 page, the noise is scaled by 0.25 again,
# so its standard deviation is 0.0625.
quadratic <- list(X = data.frame(x1, x2, x3), y = x1 + x2 + 2 * x3^2 + 0.25 * noise)
```

## Models

Each model is a function that is fitted to `X` and `y` and predicts the
rows of `new`.

- **Linear regression** (`lm`): the correct form for the linear process;
  it cannot bend for the quadratic one.
- **`NNS.reg`** with its default settings.
- **`NNS.stack`**: cross-validates the number of nearest regression
  points of a multivariate `NNS.reg` fit and the predictors kept by a
  dimension-reduction fit, then blends the two.
- **Kernel regression** (`np::npreg`): local-constant, with bandwidths
  chosen by least-squares cross-validation. The bandwidths are chosen
  again for every held-out fit.

``` r
models <- list(
  "Linear regression" = function(X, y, new)
    predict(lm(y ~ ., data = cbind(X, y = y)), newdata = new),
  "NNS.reg" = function(X, y, new)
    NNS.reg(X, y, point.est = new, plot = FALSE, residual.plot = FALSE,
            ncores = 1, point.only = TRUE)$Point.est,
  "NNS.stack" = function(X, y, new)
    NNS.stack(X, y, IVs.test = new, status = FALSE, ncores = 1)$stack,
  "Kernel regression" = function(X, y, new)
    npreg(bws = npregbw(xdat = X, ydat = y), exdat = new)$mean
)
```

For `NNS.reg`, predicting the training rows returns exactly its fitted
values `Fitted.xy$y.hat`. Note that `NNS.reg` reports its residuals as
`y.hat - y`; this page uses `y - y.hat` for every model.

``` r
held_out <- function(model, X, y)
  vapply(seq_along(y), function(i)
    model(X[-i, , drop = FALSE], y[-i], X[i, , drop = FALSE]), numeric(1))

residual_table <- function(process) do.call(rbind, lapply(names(models), function(m) {
  fitted <- models[[m]](process$X, process$y, process$X)
  held <- held_out(models[[m]], process$X, process$y)
  rbind(data.frame(model = m, kind = "Fitted", prediction = fitted,
                   residual = process$y - fitted),
        data.frame(model = m, kind = "Held out", prediction = held,
                   residual = process$y - held))
}))

set.seed(20261213)  # the bandwidth search uses random starting values
results <- list(linear = residual_table(linear), quadratic = residual_table(quadratic))
```

## The linear process

<div class="figure" style="text-align: center">

<img src="Regression_Residuals_files/figure-gfm/linear-figure-1.png" alt="Residuals against predictions for the linear process. Black lines are lowess smoothers; the gray line is zero."  />
<p class="caption">
Residuals against predictions for the linear process. Black lines are
lowess smoothers; the gray line is zero.
</p>

</div>

|                   | Fitted RMSE | Held-out RMSE | Fitted mean | Held-out mean |
|:------------------|------------:|--------------:|------------:|--------------:|
| Linear regression |       0.262 |         0.270 |       0.000 |         0.000 |
| NNS.reg           |       0.224 |         0.326 |       0.007 |        -0.012 |
| NNS.stack         |       0.236 |         0.278 |       0.000 |        -0.001 |
| Kernel regression |       0.250 |         0.286 |      -0.005 |        -0.007 |

The noise has a standard deviation of 0.25, so no model can predict much
better than that. `NNS.reg` with its default settings fits more closely
than that in sample, with a fitted RMSE of 0.224: part of its fit is
noise. Held out, its RMSE rises to 0.326, the largest of the four.
`NNS.stack` holds out at 0.278, between the linear model (0.270), which
has the correct form here, and the kernel regression (0.286).

Every smoother stays close to zero. All mean residuals are within 0.012
of zero, so the mean alone does not separate the models.

## The quadratic process

<div class="figure" style="text-align: center">

<img src="Regression_Residuals_files/figure-gfm/quadratic-figure-1.png" alt="Residuals against predictions for the quadratic process. Black lines are lowess smoothers; the gray line is zero."  />
<p class="caption">
Residuals against predictions for the quadratic process. Black lines are
lowess smoothers; the gray line is zero.
</p>

</div>

|                   | Fitted RMSE | Held-out RMSE | Fitted mean | Held-out mean |
|:------------------|------------:|--------------:|------------:|--------------:|
| Linear regression |       0.158 |         0.165 |       0.000 |         0.001 |
| NNS.reg           |       0.107 |         0.318 |      -0.005 |        -0.009 |
| NNS.stack         |       0.115 |         0.154 |       0.015 |        -0.006 |
| Kernel regression |       0.073 |         0.154 |       0.002 |         0.009 |

Here the noise standard deviation is 0.0625. The linear model cannot
bend, and its smoother curves away from zero at both ends in the fitted
and the held-out residuals alike. Its held-out RMSE is 0.165.

`NNS.stack` and the kernel regression follow most of the curve, both
holding out at 0.154. Their held-out smoothers are not flat, though:
both pull toward the middle at the edges of the data. `NNS.stack`
under-predicts the largest values, and the kernel regression
over-predicts the smallest. With 100 observations in three dimensions,
both remain well above the noise level.

`NNS.reg` with its default settings again looks good in sample, at
0.107, but holds out at 0.318, worse than the linear model. A fitted
residual plot cannot show this.

## What the residuals show

- Fitted residuals flatter flexible models. Compare models on held-out
  residuals.
- A smoother that bends away from zero in the held-out residuals, as the
  linear model’s does for the quadratic process, points to structure the
  model misses.
- For prediction, use `NNS.stack`, which chooses its settings by
  cross-validation, rather than a default `NNS.reg` fit. Its held-out
  residuals here are close to those of the kernel regression.
- Residual means near zero say little: every model here has them.

## Reproduce

Build this page from the repository root. It takes about a minute.

``` sh
Rscript examples/build-examples.R Regression_Residuals.Rmd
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
#> [1] C
#> 
#> time zone: Etc/UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] np_0.80-3  NNS_14.3.1
#> 
#> loaded via a namespace (and not attached):
#>  [1] digest_0.6.34      fastmap_1.1.1      Matrix_1.6-5       xfun_0.41         
#>  [5] lattice_0.22-5     splines_4.3.3      knitr_1.45         htmltools_0.5.7   
#>  [9] RcppParallel_6.2.1 rmarkdown_2.25     cli_3.6.6          grid_4.3.3        
#> [13] compiler_4.3.3     highr_0.10         quantreg_5.97      boot_1.3-32       
#> [17] tools_4.3.3        SparseM_1.84-2     evaluate_1.0.5     survival_3.5-8    
#> [21] Rcpp_1.1.2         yaml_2.3.8         quadprog_1.5-8     rlang_1.3.0       
#> [25] MASS_7.3-60.0.1    MatrixModels_0.5-3
```
