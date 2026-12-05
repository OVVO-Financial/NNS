<img src="vignettes/images/NNS_hex_sticker.png" width="150" style="border: none; outline: none; margin: 0; padding: 0; display: block;"/>




[![packageversion](https://img.shields.io/badge/NNS%20version-14.2-blue.svg?style=flat-square)](https://github.com/OVVO-Financial/NNS/commits/NNS-Beta-Version)   [![Licence](https://img.shields.io/badge/licence-GPL--3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0.en.html)   [![Lean proofs](https://github.com/OVVO-Financial/NNS/actions/workflows/lean.yml/badge.svg?branch=NNS-Beta-Version)](https://github.com/OVVO-Financial/NNS/actions/workflows/lean.yml)

<h2 style="margin: 0; padding: 0; border: none; height: 40px;"></h2>

# NNS
NNS (Nonlinear Nonparametric Statistics) leverages partial moments – the fundamental [elements of variance](https://github.com/OVVO-Financial/NNS/blob/NNS-Beta-Version/examples/Partial%20Moments%20Equivalences.md) that [asymptotically approximate the area of f(x)](https://ovvo-financial.github.io/NNS/book/numerical-integration-via-partial-moments.html) – to provide a robust foundation for nonlinear analysis while maintaining linear equivalences.  Designed for real-world data that violates symmetry, linearity, or distributional assumptions.

NNS delivers a comprehensive suite of advanced statistical techniques, including:
  - Numerical Integration & Numerical Differentiation
  - Partitional & Hierarchical Clustering
  - Nonlinear Correlation & Dependence
  - Causal Analysis
  - Nonlinear Regression & Classification
  - ANOVA
  - Seasonality & Autoregressive Modeling
  - Normalization 
  - Stochastic Superiority / Dominance
  - Advanced Monte Carlo Sampling


Companion R-package and datasets to: 
#### Viole, F. and Nawrocki, D. (2013) "*Nonlinear Nonparametric Statistics: Using Partial Moments*" (ISBN: 1490523995)

2nd edition available here: https://ovvo-financial.github.io/NNS/book/

[Watch the chapter-by-chapter NNS video series](https://www.youtube.com/playlist?list=PLIcjK7rT4IwM&si=Qo1H872wzbEIZrjX): A pedagogical introduction to the intuition, mathematics, and applications of NNS.


#### For a direct quantitative finance implementation of NNS, see [OVVO Labs](https://ovvolabs.com/)


## Formally verified in Lean 4
[![Lean proofs](https://github.com/OVVO-Financial/NNS/actions/workflows/lean.yml/badge.svg?branch=NNS-Beta-Version)](https://github.com/OVVO-Financial/NNS/actions/workflows/lean.yml)

The partial-moment mathematics behind NNS is machine-checked in [Lean 4](https://lean-lang.org/) with [Mathlib](https://github.com/leanprover-community/mathlib4). Claims from the book, the help pages and the vignettes are stated as Lean theorems, each linked to the passage it checks. Continuous integration rebuilds every proof with `lake build --wfail`, so an unfinished proof (`sorry`) fails the build, and confirms that the claim index matches the proofs.

At NNS 14.2 the [claim index](https://github.com/OVVO-Financial/NNS/blob/NNS-Beta-Version/lean/README.md#claim-index) holds **398 claims**:

| Status | Claims |
|---|---:|
| Proved as stated | 378 |
| Proved with stated conditions, such as a positive total or an integrable variable | 19 |
| Partly proved: C303, that the `NNS.ANOVA` tail targets are exact expectiles (proved to the solver's tolerance) | 1 |

Most theorems hold for any probability distribution with the moments involved, a sample's empirical distribution included. Some of the results:

| Result | Claim |
|---|---|
| Mean: `E[X] = UPM(1, 0, X) - LPM(1, 0, X)` | C022 |
| Variance: `Var(X) = UPM(2, E[X], X) + LPM(2, E[X], X)` | C023 |
| CDF: `P(X <= t) = LPM(0, t, X)` | C029 |
| Covariance: `PM.matrix(1, 1, "mean", X)` returns `CUPM + CLPM - DUPM - DLPM` as the population covariance matrix, and as `cov(X)` with `pop_adj = TRUE` | C433 |
| Second-order stochastic dominance (every increasing concave utility prefers X) holds exactly when the integrated CDF of X never exceeds that of Y | C331 |

The proofs cover the mathematics; the package tests cover the R code. To build the proofs yourself, see [lean/README.md](https://github.com/OVVO-Financial/NNS/blob/NNS-Beta-Version/lean/README.md).


## Current Version
Current [![NNS](https://img.shields.io/badge/NNS--blue.svg)](https://cran.r-project.org/package=NNS) CRAN version is  [![CRAN\_Status\_Badge](https://www.r-pkg.org/badges/version/NNS)](https://www.r-pkg.org/badges/version/NNS)

## Installation
[![NNS](https://img.shields.io/badge/NNS--blue.svg)](https://cran.r-project.org/package=NNS) requires [![minimal R version](https://img.shields.io/badge/R%3E%3D-3.6.0-6666ff.svg)](https://cran.r-project.org/).  See https://cran.r-project.org/ or [![installr](https://img.shields.io/badge/installr-0.18.0-blue.svg)](https://cran.r-project.org/package=installr) for upgrading to latest R release.

```r
library(remotes); remotes::install_github('OVVO-Financial/NNS', ref = "NNS-Beta-Version")
```
or via CRAN
```r
install.packages('NNS')
```

## Examples
Please see https://github.com/OVVO-Financial/NNS/blob/NNS-Beta-Version/examples/index.md for basic partial moments equivalences, hands-on statistics, machine learning and econometrics examples.

## Citation
```
@Manual{,
    title = {NNS: Nonlinear Nonparametric Statistics},
    author = {Fred Viole},
    year = {2016},
    note = {R package version 14.2},
    url = {https://CRAN.R-project.org/package=NNS},
  }
```

## Thank you for your interest in NNS!
![](https://cranlogs.r-pkg.org/badges/NNS)
![](https://cranlogs.r-pkg.org/badges/grand-total/NNS)
