# Boundary extrapolation in `NNS.reg`: validation

Beyond the first or last regression point, a univariate `NNS.reg` fit
continues along a boundary trend anchored at that point. NNS 14.0 to 14.2
used the slope of the single terminal segment. When the two outermost
regression points are a rounding error apart, that slope is the response
difference divided by about one ulp, and predictions outside the data reach
the order of 1e14. The trend is now the rise over the run of the two
nearest numerically resolvable segments: segments whose run is at most
`64 * .Machine$double.eps * max(max(abs(x)), diff(range(x)))` are skipped. With one
usable segment the trend is that segment's slope, and with none it is 0.
NNS-python implements the same estimator and reproduces it bit for bit.

This directory holds the scripts behind that choice. Nothing here is part of
the package build (`tools` is in `.Rbuildignore`).

| Script | Purpose |
| --- | --- |
| `generate_parity_fixture.R` | Writes `tests/testthat/fixtures/boundary-extrapolation-parity.csv`, the R/NNS-python fixture of exact hexadecimal doubles. |
| `estimators.R` | Standalone versions of the boundary rules compared below. |
| `tolerance_validation.R` | Checks the tolerance on exact lines and on injected near-coincident points. |
| `empirical_comparison.R`, `analyze_empirical.R` | Compares the rules on simulated data, with separate validation and test seeds. |
| `k_sensitivity.R` | Measures how the segment count K behaves against noise and sample size. |
| `quantization_stress.R`, `analyze_quantization_stress.R` | Runs the quantization stress test through the full `NNS.reg` / `NNS.stack` pipeline. |
| `validate_rule_swap.R` | Checks that swapping a boundary rule into the installed package changes nothing else. |

Run the scripts with the package installed from this branch. Each writes its
`.rds` output to the working directory. The results below are from R 4.3.3
with the reference BLAS on x86-64 Linux.

The rules compared:

- **single**: the terminal segment's slope (NNS 14.0 to 14.2).
- **historical**: the rule of NNS 13.0 and earlier. It takes the mean of the
  first or last two distinct values in the derivative table, after replacing
  `Inf` with 1 and `NA` with 0.
- **K = 2**: the adopted rule. **K = 3..5** are the same rule with more segments.
- **constant**: flat extrapolation, a reference only.
- **constant-safeguarded** (stress test only): the single rule, but with a
  zero slope when the terminal segment is below the tolerance or its slope is
  not finite.

A prediction counts as a *failure* when it is not finite, or when its error
exceeds 100 times the range of the training response. All errors are
unclipped.

## Tolerance

`tolerance_validation.R`:

- **Exact lines.** Fits `y = 3x + 2` at offsets from -1e6 to 1e15 and ranges
  from 1e-300 to 1e300, with 3, 10 or 100 points.
  - In all 173 configurations where every segment resolves, the relative
    slope error is at most one eighth of `4 * ulp(max|y|) / min|dy|`, the
    rounding already present in the response values. Where that bound is
    below 1e-12, the error is at most 3.7e-14.
  - Where the whole design lies within the tolerance, no segment resolves and
    the trend is flat by design. An example is 100 points spread over 1e-12
    at offset 1, which are 45 ulps apart.
- **Injected points.** Adds a terminal point k ulps beyond a 20-point line
  with a unit jump in y.
  - Up to k = 64 the point is excluded at every offset (0 to 1e9) and range
    (1e-3 to 1e3). The trend error at 10% of the range beyond the boundary is
    then at most 4.6e-13, against up to 8.8e14 for the single rule.
  - From k = 128 the segment can resolve. This always happens at the upper
    boundary; at the lower boundary, whose coordinate is smaller than the
    scale, it happens only at some offsets. A resolved segment counts,
    diluted by its neighbour's run: the error is at most 1.9, against
    2.1e11 to 6.9e12 for the single rule.

## Simulation study

`empirical_comparison.R` covers 12 data-generating processes (DGPs):

- smooth: linear, quadratic, sinusoidal;
- heavy-tailed: noisy nonlinear;
- irregular design;
- heteroskedastic;
- threshold;
- predictors compressed to 7 or 13 levels;
- `order` 1 to 3;
- a seasonal time series and a random walk;
- `ulp_split_boundary`, where each training boundary appears twice one ulp
  apart with independent responses.

Each DGP is run at n = 50, 200 and 1000, with 150 validation and 150 test
seeds. Predictions are scored at 2, 5, 10 and 20% of the range beyond each
boundary against the noise-free truth. The time series are scored beyond the
last point only, and the random walk against its realized path.

Test split, pooled over the 11 ordinary DGPs (36,000 predictions):

| Rule | RMSE | MAE | Bias | Max abs | Failures |
| --- | ---: | ---: | ---: | ---: | ---: |
| single | 14.40 | 2.50 | 0.175 | 778 | 0.067% |
| historical | 7.97 | 1.60 | 0.093 | 388 | 0.019% |
| **K = 2** | **4.82** | **1.09** | **0.065** | **183** | **0** |
| K = 3 | 3.99 | 0.92 | 0.082 | 156 | 0 |
| K = 4 | 3.34 | 0.77 | -0.008 | 142 | 0 |
| K = 5 | 2.94 | 0.73 | 0.017 | 107 | 0 |
| constant | 2.05 | 0.64 | -0.246 | 48.9 | 0 |

`ulp_split_boundary` (3,600 predictions):

| Rule | RMSE | MAE | Max abs | Failures |
| --- | ---: | ---: | ---: | ---: |
| single | 3.0e18 | 2.6e17 | 1.5e20 | 100% |
| historical | 1.5e18 | 1.3e17 | 7.3e19 | 100% |
| **K = 2** | **41.2** | **13.6** | **925** | **0.19%** |
| K = 2 without tolerance | 658 | 78.3 | 28,300 | 2.9% |
| K = 3 | 17.6 | 6.8 | 218 | 0 |
| K = 5 | 8.2 | 3.4 | 106 | 0 |
| constant | 0.45 | 0.36 | 1.5 | 0 |

Across the 36 (DGP, n) cells of the test split:

- K = 2 beats the single rule in 28 cells (median RMSE ratio 0.48).
- It beats the historical rule in 27 (median ratio 0.78).
- The single rule is better at every n for predictors compressed to a few
  levels and for low partition orders. It is also better for the quadratic
  and sinusoidal DGPs at n = 50. In these cases terminal segments are long
  and curvature dominates.

In `ulp_split_boundary` the K = 2 failures (6 of the 450 test fits) do not
come from the one-ulp pair, which is skipped. They come from the next two
segments: resolvable but statistically tiny. With `order = "max"` these
segments span 5e-6 to 3e-4 of the unit range, so response noise gives slopes
in the thousands.

### Segment count

Validation split:

- K = 3, 4 and 5 beat K = 2 in 30 of 36 cells.
- Their geometric-mean RMSE ratios are 0.81, 0.70 and 0.65.

So the pre-registered screening rule (better in at least two thirds of cells
and a ratio below 0.95) favours a larger K. The test split agrees: K = 3, 4
and 5 beat K = 2 in 29, 30 and 30 cells.

`k_sensitivity.R` (fresh seeds, five functions, noise multipliers 0.1 to 2)
shows the trade-off:

- Larger K lowers variance when the sample is large. At n = 200 and 1000
  with a noise multiplier of at most 0.5, K = 5 is the best of K = 1 to 5
  for every function.
- Larger K raises bias under curvature when regression points are few. At
  n = 50 with low noise, the single segment beats every K > 1 for four of
  the five functions.
- Pooled over n, constant extrapolation beats every K for the logistic
  function at all noise levels, and for the linear function at the highest
  noise.

The default stays at K = 2, as the specification requires. A larger default
needs validation independent of this study, whose simulations come from the
same author as the estimator.

## Quantization stress test

The experiment that exposed the failure is not in either repository.
`quantization_stress.R` is a reconstruction of its mechanism:

- **Data.**
  - Four predictors `Z ~ U(0, 1)` and noise `N(0, 0.25^2)`.
  - Two DGPs: linear, `y = sum(Z) + e`, and nonlinear,
    `y = Z1 + 2 Z2^2 + sin(2 pi Z3) + 0.5 Z4 + e`.
  - 300 rows, 180 for training and 120 for testing, over 100 seeds.
- **Grids.** Predictors are rounded to steps of 1/L: dyadic grids
  L = 4, 8, 16; non-dyadic grids L = 5, 10, 20, 100; or not rounded.
- **Models.**
  - `NNS.reg` with an equal-weight index and `order = "max"`
    (`reg_equal_max`); the same with the default order; and a
    correlation-weighted index with `order = "max"` (`reg_cor_max`).
  - `NNS.stack`: Method 2 with an equal-weight index and `order = "max"`;
    Method 2 with a correlation-weighted index; and the default stack.
- **Rule swap.** Each boundary rule replaces the package's
  `.nns_reg_boundary_slope`. Partitions, folds, threshold selection and
  in-range predictions are otherwise identical.
  - `validate_rule_swap.R` checks the swap. With the original rule swapped
    in, it reproduces the unmodified NNS 14.2 package bit for bit on five
    model calls, 6 seeds and 3 grids.

**Mechanism.** On a non-dyadic grid, rows whose values have the same exact
total have mathematically equal index values. Examples are
`(1, 0.9, 0.7, 1)` and `(1, 1, 0.7, 0.9)`, or `(1, 0.8, 1, 0.6)` and
`(0.8, 1, 0.8, 0.8)`. Each sum is rounded in column order, so the two values
can differ by one ulp, and `order = "max"` keeps both as regression points
with different responses. All 40 near-coincident pairs checked were of this
kind.

How often this happens in the training fit:

- in 24%, 18% and 12% of seeds at L = 5, 10 and 20;
- never on dyadic grids, at L = 100 or without rounding;
- never with the correlation-weighted index or with the default order.

Pooled RMSE over 12,000 test predictions per cell, unclipped, with the
failure rate in brackets. Columns:

- original (NNS 14.0 to 14.2);
- constant-safeguarded;
- historical (NNS 13.0 and earlier);
- corrected (K = 2);
- constant (reference only).

**`NNS.reg`, equal-weight index, `order = "max"`**

| DGP | Grid | Original | Const.-safeguarded | Historical | Corrected | Constant |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| linear | 1/5 | 9.8e12 [0.13%] | 0.301 | 6.1e12 [0.21%] | 0.299 | 0.300 |
| linear | 1/10 | 1.3e13 [0.17%] | 0.306 | 1.4e13 [0.35%] | 0.302 | 0.300 |
| linear | 1/20 | 1.5e13 [0.11%] | 0.343 | 8.7e12 [0.21%] | 0.316 | 0.311 |
| linear | 1/100 | 1.13 | 1.13 | 0.648 | 0.337 | 0.324 |
| linear | none | 2.33 | 2.33 | 1.30 | 0.346 | 0.322 |
| nonlinear | 1/5 | 2.1e13 [0.13%] | 1.08 | 1.2e13 [0.21%] | 1.08 | 1.08 |
| nonlinear | 1/10 | 3.6e13 [0.17%] | 1.16 | 2.2e13 [0.35%] | 1.15 | 1.15 |
| nonlinear | 1/20 | 2.1e13 [0.11%] | 1.26 | 1.2e13 [0.21%] | 1.21 | 1.21 |
| nonlinear | 1/100 | 2.87 | 2.87 | 1.92 | 1.29 | 1.27 |
| nonlinear | none | 12.6 [0.02%] | 12.6 [0.02%] | 6.34 [0.01%] | 1.30 | 1.28 |

**`NNS.stack` Method 2, equal-weight index, `order = "max"`**

| DGP | Grid | Original | Const.-safeguarded | Historical | Corrected | Constant |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| linear | 1/5 | 9.8e12 [0.12%] | 0.301 | 5.1e12 [0.16%] | 0.299 | 0.300 |
| linear | 1/10 | 1.3e13 [0.14%] | 0.306 | 1.5e13 [0.22%] | 0.302 | 0.300 |
| linear | 1/20 | 9.3e12 [0.09%] | 0.357 | 7.4e12 [0.14%] | 0.322 | 0.311 |
| linear | 1/100 | 1.14 | 1.14 | 0.654 | 0.342 | 0.324 |
| linear | none | 1.54 | 1.54 | 1.29 | 0.347 | 0.322 |
| nonlinear | 1/5 | 0.865 | 0.865 | 0.864 | 0.864 | 0.864 |
| nonlinear | 1/10 | 0.909 | 0.901 | 2.0e13 [0.23%] | 0.899 | 0.895 |
| nonlinear | 1/20 | 7.6e12 [0.01%] | 0.983 | 9.0e12 [0.06%] | 0.965 | 0.960 |
| nonlinear | 1/100 | 12.1 [0.01%] | 12.1 [0.01%] | 4.1e11 [0.02%] | 1.19 | 1.04 |
| nonlinear | none | 8.23 [0.01%] | 8.23 [0.01%] | 5.10 | 1.27 | 1.03 |

On dyadic grids the five rules differ by at most 0.021 RMSE in these two
configurations. For comparison, `lm` scores 0.25 to 0.29 (linear) and 0.54 to
0.60 (nonlinear), and the training mean 0.64 and 1.02.

**Other configurations**

- **`reg_cor_max`** has no near-coincident pairs, but its terminal segment
  is one noisy pair of points.
  - Original: RMSE 0.41 to 2.08 (linear) and 1.04 to 7.58 (nonlinear).
  - Historical: up to 5.9 (linear) and 12.3 (nonlinear).
  - Corrected: 0.34 to 0.49 (linear) and 0.72 to 0.77 (nonlinear).
- **Default-order fits and the default stack.** All rules agree within 0.01
  RMSE, except on the two coarsest grids of the nonlinear DGP:
  - Method 2 with the correlation-weighted index: original 0.964 against
    corrected 0.616 at L = 4, and 0.735 against 0.611 at L = 5.
  - The default stack: original 0.705 against corrected 0.543 at L = 4, and
    0.522 against 0.513 at L = 5.
- **Largest single error, corrected rule.** 7.4 (linear `reg_equal_max`,
  unrounded) and 58.9 (nonlinear Method 2 stack, unrounded). For the same
  cells: original 191 and 850; constant 1.3 and 3.8.
- **Test rows the rule changes.** In single fits these are the rows beyond
  the training index range: 0.6% to 1.3% of test rows. In stacks the rule
  also enters cross-validated selection, so more rows change: up to 55% for
  the default stack, mostly by small amounts.

**Findings**

- **Original and historical rules.** Both fail through the full pipeline
  whenever a near-coincident pair forms and a test point lies beyond it. The
  historical rule replaced only an exactly infinite coefficient, so the huge
  finite slope of a one-ulp segment passed through it.
- **Constant safeguard.** Guarding the terminal segment alone removes those
  failures. It keeps the single segment's variance, so it does not fix the
  unrounded and L = 100 cells.
- **Corrected rule.** It has no failures in any cell. Where splits occur,
  its RMSE is within 3.4% of constant extrapolation's.
- **Constant extrapolation.** Its RMSE is lower than the corrected rule's in
  75 of the 96 cells. The largest gap is a third: linear `reg_cor_max` at
  L = 5, 0.485 against 0.363. Next is the nonlinear Method 2 stack with
  unrounded predictors, 1.27 against 1.03, where a few seeds' terminal
  segments are short and noisy. Constant extrapolation is not adopted: the
  specification rules it out as a substitute for the slope estimator, and it
  would discard a genuine trend.
