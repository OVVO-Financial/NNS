# Changelog

## NNS 13.3 (development changes)

CRAN release: 2026-10-30

### Statistical targets and interpretation

- Preserve the distinction between frequency probabilities (degree
  zero), directional deviation-area shares (positive degrees), and their
  induced laws. Correct one-sided probability bounds, divergent-moment
  labels, finite-moment conditions, prediction-interval claims, and the
  scope of dependence/causation.
- ANOVA retains its separate mean, median, and distribution-profile
  targets. Median comparisons now handle CDF jumps, and degenerate
  area-balance cases use explicit agreement semantics. Certainty remains
  a descriptive score; inferential calibration must match the target and
  sampling design.
- `NNS.FSD(type = "continuous")` keeps the same numerical degree-one
  criterion but labels it Omega/expectile order. Its result strings now
  use `OMEGA`, not `FSD`; callers comparing strings should update.
  Discrete FSD strings and numeric dominance indicators/set/cluster
  structures are unchanged.

### Regression, classification, and derivatives

- Univariate `NNS.reg` again extrapolates along a boundary trend from
  more than one regression segment, as NNS 13.0 and earlier did: beyond
  the regression points the fit continues from the fitted endpoint along
  the rise over the run of the two segments nearest that boundary. NNS
  14.0-14.2 extended only the first or last segment, so a regression
  point one rounding error from a boundary divided a response difference
  by about 1e-16: with quantized predictors whose
  `dim.red.method = "equal"` index splits by one ulp at its maximum,
  `NNS.reg(..., order = "max")` and
  `NNS.stack(..., method = 2, order = "max")` predicted 2.4e14 for a
  response near 3 (now 3.23). Segments are taken by proximity to the
  boundary, so equal slopes on separate segments both count (13.0
  averaged the last two *distinct* coefficients); they are weighted by
  their runs; and a segment whose run is at most
  `64 * .Machine$double.eps * max(max(abs(x)), diff(range(x)))` is
  passed over. In 36 simulated designs scored on held-out boundary
  queries, the two-segment trend had a lower RMSE than the single
  segment in 28 (median ratio 0.48) and than the 13.0 rule in 27 (median
  ratio 0.78); the single segment stayed more accurate on coarsely
  compressed predictors without near-coincident points. In a
  reconstruction of the quantization stress test (predictors rounded to
  grids from 1/4 to 1/100, 100 seeds), equal-weight `order = "max"` fits
  with the 14.2 rule failed on up to 0.17% of held-out rows on the 1/5,
  1/10 and 1/20 grids, with errors up to 3e15; the new trend had no
  failures in any configuration. The scripts and full results are in
  `tools/boundary-extrapolation` in the source repository. In-range
  fits, the `derivative` table and `gradient` column, smoothing splines,
  multivariate regression, classification and `NNS.ARMA` are unchanged.
  Dimension-reduction fits, `NNS.stack` Method 2 and single-predictor
  Method 1 (fold scoring and final fit), `NNS.boost` and `NNS.VAR` where
  they use those fits (including `NNS.boost`’s single-predictor learners
  and `NNS.VAR`’s threshold scoring and leading-gap fills), and
  `NNS.CDF(type = "hazard")` at a `target` outside the data change
  wherever they evaluate beyond the regression points. NNS-python
  implements the same estimator bit for bit.
- `NNS.reg` now sums the dimension-reduction index X\* column by column
  in double precision, the order of the reference BLAS, instead of
  calling the platform’s matrix product; `NNS.stack` uses the same sum
  when its compiled path is off. Results under the reference BLAS are
  unchanged. On CRAN’s arm64 macOS checks the matrix product rounded the
  two quantized rows above to the same index value, so `NNS.reg`
  predicted 3.19 where `NNS.stack(..., method = 2)`, whose compiled path
  sums in a fixed order, predicted 3.23.
- `NNS.reg` and `NNS.stack` accept `type = "REG"` to select numeric
  regression explicitly. Forecasting, derivative, and hazard-smoothing
  helpers use this contract even when a response has only two values;
  they retain fractional predictions on the original scale.
- Nominal classification retains class probabilities in predictor cells
  and combines those probabilities before choosing labels. Numeric class
  labels are not interpolation coordinates. Probability outputs and
  descriptive prediction sets expose the target; factor/character output
  codes use `class.levels`.
- `NNS.stack` classification blends its two models with weights
  proportional to their squared objective scores (inverse squares when
  `objective = "min"`), as in NNS 13.0, and tunes the binary threshold
  for that blend. The weight had been the value in 0, 0.01, …, 1 with
  the best out-of-fold objective, which gave one model all the weight
  when it was ahead by a single out-of-fold row: on an iris split with
  out-of-fold accuracies of 0.942 and 0.949 (130 and 131 of 138 rows),
  the weights were 0 and 1, and the stack missed a test row that the
  13.0 weights (0.496 and 0.504) classify correctly.
- `NNS.reg`, `NNS.stack` and `NNS.boost` match complete predictor names
  in any order and use positional matching when the test and training
  columns share no names. The known Excel CSV UTF-8 first-header
  artifact (`Male` becoming `X...Male`) is repaired before name
  matching. Arbitrary partial renames or misspelled predictors now fail
  instead of being silently treated as positional matches.
- Classification `NNS.stack` reports `NNS.dim.red.threshold` as the
  coefficient cutoff at which `NNS.reg` on the training data keeps the
  tuned number of predictors, as regression stacks do: one number when
  the class indices share it, as two-class indices always do, and
  otherwise one cutoff per class, which `NNS.reg` accepts as
  `threshold`. It had been `NA`, which `NNS.reg` rejected. When all
  cells are the best neighbour count, the stack reports their number
  rather than `NA`.
- `NNS.reg` treats `threshold = NULL` or `NA` as 0 and `n.best = NA` as
  the default, so `NA` values reported by `NNS.stack` can be passed
  back.
- Binary numeric coordinates retain distinct terminal cells in both R
  and native regression paths, including dummy columns in mixed
  predictor designs.
- Stack’s multivariate component searches selected predictor
  coordinates; its dimension-reduction component separately uses the
  synthetic index. Complexity selection uses both response orientations
  without changing the underlying directional statistics. These
  corrections can change fitted predictions.
- Distance kernels use consistent exponential rates and sample rank
  scales across scalar, bulk, and parallel paths. Partial derivatives
  use admissible local support and explicit boundary differences.
  Unsupported multivariate `NNS.CDF(type = "hazard")` requests now fail
  instead of returning CDF/survival as if it were density/survival.
- Stack’s multivariate component keeps the same coordinates in every
  fold, so a predictor that is constant in one fold no longer stops the
  search. A declared factor level with no training rows is a valid test
  value, a single test row with a factor predictor is accepted, and
  categorical `NNS.reg` honours an explicit `n.best`.
- Nominal classification reuses each fold’s cells and sorted distances
  for every neighbour count and skips fitted classes in point-only
  calls. It is still slower than the former class-code regression: for
  three classes, two predictors and `folds = 2`, `NNS.stack` takes 1.3 s
  and `NNS.boost` 1.3 s at n = 1000 (0.9 s and 0.12 s before), and 5.8 s
  and 8.0 s at n = 5000 (2.6 s and 1.2 s before).
- The default neighbour count of multivariate `NNS.reg`
  (`n.best = NULL`) is `floor((1 - D) * sqrt(R))` for R regression
  points, instead of `sqrt(n)`
  ([\#153](https://github.com/OVVO-Financial/NNS/issues/153)). At a
  fixed order the number of regression points stops growing with n, so
  the `sqrt(n)` count averaged over nearly every point and pulled class
  probabilities, fitted values and `dy.d_` partial derivatives toward
  their means as n grew. On simulated two-predictor problems with known
  targets, at n = 5000 the mean absolute error falls from 0.17 to 0.04
  for class probabilities and from 0.17 to 0.03 for regression, the
  error of the best fixed count, and it halves for a `dy.d_` partial
  derivative. With four predictors, where the number of regression
  points grows with n, the two rules give similar errors. Explicit
  `n.best` and `NNS.stack`’s cross-validated count are unaffected.
- Gravity retains its location blend with corrected quartiles and
  observed bin centers. Mode retains distinct continuous and class
  behavior. Changes to these defaults can affect regression,
  optimization, and forecasts.

### Forecasting and scenarios

- ARMA validation support is selected from training observations only.
  Nonlinear shrinkage follows the same intended mean blend as linear
  shrinkage, and a single shrunk lag refits recursively. Long-horizon
  runtime and path bands can therefore differ from earlier releases.
- The optimizer’s objective describes its returned internal validation
  forecast. `NNS.ARMA.optim` no longer adds the gravity bias shift by
  default (`bias.correction = "none"`). The former rule estimated the
  shift on the validation window and accepted it whenever it improved
  the objective on that same window; it is removed. On rolling-origin
  forecasts of nine series the shift made held-out MASE worse on eight,
  under the former rule and under `bias.correction = "split"`, which
  estimates it on the first half of the window and accepts it on the
  second and remains an option. Base-model tuning still requires
  independent outer evaluation. Raw/corrected forecasts and bias
  metadata are available for assessment.
- `NNS.ARMA.optim` and the nonlinear `NNS.ARMA` methods run faster. The
  nonlinear step’s weighted rise and run were means of a vector about
  k^3/3 long for k regression points; they are now computed in closed
  form, which agrees with the former value to rounding. The optimizer
  computes each validation forecast once, partitions no longer build
  their data frames through R, and small partial-moment kernels run on
  the calling thread; these leave results bit-identical. On a synthetic
  monthly series of 8000 observations the optimizer took 13 s, against
  126 s in 13.3 and 210 s before this change; the AirPassengers example
  takes 0.10 s, against 0.30 s and 0.39 s.
- Long series forecast faster with the same results. When every lag is
  at least `h`, no forecast reaches a lag’s component series, so
  `NNS.ARMA`’s linear method forecasts several lags directly, as it did
  one lag, and combines them step by step as before; `NNS.ARMA.optim`’s
  linear search makes these calls. `NNS.seas` scores its lags on several
  threads, and its fundamental-period jackknife sorts all components at
  once. The tides example (222,000 six-minute observations, 200
  candidate periods) took 11 min on one core with 13.0 and 13 min before
  this change; it now takes 1.0 min, or 0.7 min with the default cores.
- `NNS.VAR` again completes a variable whose latest values are missing
  with the `NNS.stack` fit on the time index used in NNS 13.0: every
  missing value takes the value of the nearest regression point on the
  index, the newest observation keeps its own regression point, and
  values after it extend the gradient at that boundary. In the 13.1-13.3
  betas the multivariate regression behind that fit merged the newest
  observation into the previous cell, stopped extending past the data,
  and later partitioned the index more coarsely, so quarterly real GDP
  in a monthly panel was filled at 21,474 for November 2022 after an
  observed 22,273 (13.0: 22,316). On one- and two-month trailing gaps in
  12 FRED series (origins 2016-2022), the restored fill’s median error
  is 0.88 mean absolute monthly changes for monthly series and 1.09 for
  quarterly series (13.0: 0.88 and 1.06). When only earlier values are
  missing they are still interpolated linearly.
- VAR keeps its two-stage forecast design and uses prefix-generated
  predictors for chronological validation by default.
  `validation = "observed"` is the compatibility option. Known
  contemporaneous outcomes and imputed future targets are not used as
  deployment-validation inputs or ground truth.
- `NNS.seas` reports the fundamental period as `best.period`: the
  smallest period that divides the lowest-scoring lag (or nearly divides
  it, for a non-integer period) and scores within two jackknife standard
  errors of it, from paired delete-one differences. The lowest score
  often fell on a multiple of the true period; a monthly sine with noise
  now returns 12 instead of 36 to 108, and `NNS.ARMA`’s automatic lag
  follows. The period is listed first in `all.periods` and `periods`.
  `NNS.ARMA` does not run the permutation test; pass
  `NNS.seas(x, p.value = TRUE)$best.period` as `seasonal.factor` for a
  significance-filtered lag.
- Seasonality adds absolute dispersion for interval-scale data while
  retaining the historical automatic CV/Gini default. Selected
  predictive periods need not be fundamental physical periods;
  permutation interpretations require an appropriate null.
- Monte Carlo exponent grids stay within requested bounds and reject
  invalid exponents. Constant/singleton superiority groups and exactly
  zero bootstrap residuals are handled explicitly. Bootstrap residual
  expansion is separately configurable. The default forced-mean scale is
  an iid reference, not a universal serial-dependence uncertainty
  calibration.

### Numerical, documentation, and reproducibility repairs

- Fix mixed-degree co-partial moments, validate paired lengths before
  native parallel work, and make integer-degree VaR root stopping scale
  invariant.
- Fix target hazard evaluation, stochastic-dominance cluster ordering,
  residual clusters, efficient-set order dependence, and caller
  column-name mutation.
- Replace unsupported example rankings and inference claims with
  explicit targets and corrected executable workflows. Forecast examples
  reserve test outcomes; fitted-contrast uncertainty includes model
  refitting. Add revised editable companions for the historical PDFs,
  preserve originals, and record that the original editable sources were
  not recovered.
- Call `R_forceSymbols()` when the package loads, as R-devel’s check of
  native routine registration asks. Compiled routines are now reachable
  only through their registered symbols, not by name in a character
  string.

### Speed

- The same results, faster. Every output of the 130-case reference run
  over all exported functions is identical to the previous build, as are
  1,500 random `NNS.reg` calls, 11,000 random partitions, 4,000 random
  copulas and 24,000 random multivariate prediction problems (x86-64
  Linux; other platforms run the same arithmetic in the same order).
  Across the 77 reference cases that take at least 20 ms the median
  speedup is 1.7x on one thread.
- `NNS.part` (3-5x): each cell is a range of one index array over
  presorted values, split by a binary search, instead of every
  observation being relabelled and every cell re-sorted at every level.
  `NNS.dep` and `NNS.norm` gain about 2x from it.
- `NNS.copula` computes its dependence in one compiled call. It runs
  twice per regressor in the default `order` of `NNS.reg`, which was
  most of a short series’ regression time: single-predictor `NNS.reg` is
  2-4x faster, `NNS.ARMA` and `NNS.ARMA.optim` 1.8-2.5x, `NNS.VAR` 2.2x,
  and regression with `NNS.stack` 1.3-2.9x and `NNS.boost` 1.7-1.9x.
- Multivariate `NNS.reg` finds each point’s nearest regression points
  without measuring its distance to all of them, and no longer predicts
  every training row when only the `point.est` estimates are returned
  (`point.only = TRUE`, which `NNS.stack`’s final fits and `dy.d_` now
  use). On 20,000 rows a full fit is 1.1x (2 predictors) to 2x (5
  predictors) faster, and point estimates alone 4x to 14x (32x with
  `n.best = 1`).
- `NNS.reg` and `NNS.part` no longer build fitted values, tables, sorted
  copies and axis labels that the call does not return.
- Removed internal code that nothing called: the compiled
  `fast_lm_mult`, `is.fcl`, `downSample`, `upSample`,
  `NNS_reg_points_cpp`, `NNS_mreg_reduce_cpp`, `NNS_distance_path_cpp`
  and `NNS_distance_bulk_cpp`, and the R helper `.grouped_gravity`.
- A second pass moved the remaining interpreted loops into compiled
  code, again with identical results: 3,000 random classification fits,
  12,000 random `LPM.VaR` / `UPM.VaR` calls, 1,500 random `NNS.ANOVA`
  calls, 1,000 random `dy.d_` calls, 5,000 random `NNS.meboot` /
  `NNS.MC` calls, 4,000 random `NNS.dep` calls and 260 random
  `NNS.stack` / `NNS.boost` runs match the previous build, including
  their warnings and random number use. The compiled code repeats R’s
  own arithmetic: `sum`, `mean`, `var`, `cumsum`, `rowSums` and
  `colMeans` accumulate in long double as R’s do, the weighted class
  shares use the BLAS call `crossprod` makes, and the root finder and
  minimizer are R’s `uniroot` and `optimize` algorithms.
- Classification: the class-probability prediction loop is compiled.
  `NNS.reg` with a class response is 6-12x faster, `NNS.stack`
  classification 1.8-4.4x and `NNS.boost` classification 2.8x.
- `LPM.VaR` and `UPM.VaR` solve integer degrees 1 to 4 in compiled code.
  `NNS.ANOVA(robust = TRUE)` is 6.6x faster and `dy.d_`, which also
  builds the stencils of all its evaluation points together, 2.5-10x.
- `NNS.meboot` solves its `rho` targets in compiled code: `NNS.meboot`
  and `NNS.MC` are 4-5x faster, `NNS.SS` with a confidence interval 3.1x
  and `NNS.ARMA` prediction intervals 7x.
- `NNS.dep` groups cell labels instead of sorting them, and on a matrix
  or with `p.value = TRUE` splits each variable once rather than once
  per pair: matrices are 2.2x faster (2.9x with `asym = TRUE`), p-values
  2.1x, and a pair of 100,000 observations 1.6x. `NNS.norm` gains 2.2x.
- `ncores = NULL` in multivariate `NNS.reg` uses one fewer than the
  available cores for large predictions. Small fits still use one
  thread. `NNS.reg` and `NNS.stack` cap automatic thread counts at the
  RcppParallel session limit when set. Estimates do not depend on the
  number of cores. Under the `R CMD check` core limit, automatic thread
  counts are two at most; an explicit `ncores` is used as given. The
  default TBB backend honors this count. TinyThread uses its own worker
  count for parallel predictions. The package now links the BLAS that R
  uses.
