NNS.boost and XGBoost on the same splits
================

- [German credit](#german-credit)
- [Mushrooms](#mushrooms)
- [Summary](#summary)
- [Reproduce](#reproduce)
- [References](#references)

This page compares `NNS.boost` with XGBoost (Chen and Guestrin 2016) on
two classification problems, fitting both on the same rows and scoring
both on the same held-out rows. It replaces an archived page whose
comparisons were not like for like:

- its XGBoost call named the objective `object` and the learning rate
  `best:eta`. Neither is an XGBoost parameter (the current version warns
  that they are not used), so that model minimised squared error at the
  default learning rate;
- it computed both methods’ AUC from rounded predictions. The AUC of 0/1
  predictions is their balanced accuracy, and rounding throws away the
  ranking that XGBoost’s probabilities provide;
- it compared 1,000 random splits with an unpaired t-test, although each
  split scored both methods on the same rows. Splits also share training
  rows, which makes a naive test overconfident (Nadeau and Bengio 2003);
- its mushroom comparison stopped XGBoost after two rounds of depth-2
  trees, the settings of XGBoost’s quick-start example;
- its `NNS.boost` calls used `representative.sample`, `ncores` and
  `subcores`, which no longer exist;
- it downloaded the UCI credit-approval data when it ran. This page uses
  the German credit data, also from the UCI repository, as shipped in
  the `caret` package, so it builds without a download.

## German credit

The data describe 1,000 loan applicants, 300 of them bad credit risks,
with 61 predictors, most of them 0/1 indicators. Two indicators are
constant and are dropped.

``` r
data(GermanCredit, package = "caret")
X <- GermanCredit[, setdiff(names(GermanCredit), "Class")]
X <- as.matrix(X[, vapply(X, function(v) length(unique(v)) > 1, logical(1))])
y <- as.integer(GermanCredit$Class == "Bad")   # 1 = bad credit risk
dim(X)
#> [1] 1000   59
table(y)
#> y
#>   0   1 
#> 700 300
```

Each of 50 random splits trains on 700 applicants and tests on the other
300. Every method sees the same split:

- **majority class**: predicts that every applicant is a good risk;
- **logistic regression**: `glm` on all predictors;
- **XGBoost**: logistic objective, learning rate 0.05, tree depth chosen
  from 2, 4 and 6 and the number of rounds by five-fold cross-validated
  log loss on the training rows, stopping 50 rounds after the last
  improvement;
- **NNS.boost**: response coded 0/1, `epochs = 100` as on the archived
  page, other arguments at their defaults. The default, twice the number
  of training rows (1,400 here), takes seven to eight times as long.

``` r
auc <- function(actual, score) {
  r <- rank(score)
  n1 <- sum(actual == 1)
  n0 <- sum(actual == 0)
  (sum(r[actual == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
balanced_accuracy <- function(actual, predicted)
  (mean(predicted[actual == 1] == 1) + mean(predicted[actual == 0] == 0)) / 2

fit_xgboost <- function(X_train, y_train, X_test) {
  train <- xgb.DMatrix(X_train, label = y_train, nthread = 1)
  candidates <- lapply(c(2, 4, 6), function(depth) {
    params <- xgb.params(objective = "binary:logistic", eval_metric = "logloss",
                         eta = 0.05, max_depth = depth, nthread = 1)
    cv <- xgb.cv(params, train, nrounds = 2000, nfold = 5,
                 early_stopping_rounds = 50, verbose = FALSE)
    list(params = params, rounds = cv$early_stop$best_iteration,
         loss = min(cv$evaluation_log$test_logloss_mean))
  })
  best <- candidates[[which.min(sapply(candidates, `[[`, "loss"))]]
  model <- xgb.train(best$params, train, nrounds = best$rounds, verbose = 0)
  predict(model, xgb.DMatrix(X_test, nthread = 1))
}

one_split <- function(train) {
  X_train <- X[train, ]; y_train <- y[train]
  X_test <- X[-train, ]; y_test <- y[-train]
  logistic <- suppressWarnings(predict(
    glm(y ~ ., data = data.frame(y = y_train, X_train), family = binomial),
    data.frame(X_test), type = "response"))
  boosted <- fit_xgboost(X_train, y_train, X_test)
  nns <- NNS.boost(X_train, y_train, X_test, epochs = 100,
                   feature.importance = FALSE, status = FALSE)$results
  classes <- list("majority class" = rep(0, length(y_test)),
                  "logistic regression" = as.numeric(logistic > 0.5),
                  "XGBoost" = as.numeric(boosted > 0.5),
                  "NNS.boost" = nns)
  list(accuracy = sapply(classes, function(p) mean(p == y_test)),
       balanced = sapply(classes, function(p) balanced_accuracy(y_test, p)),
       auc = c("logistic regression" = auc(y_test, logistic),
               "XGBoost" = auc(y_test, boosted)),
       nns_values = sort(unique(nns)))
}

set.seed(2026)
splits <- replicate(50, sample(nrow(X), 700), simplify = FALSE)
results <- lapply(splits, one_split)
```

``` r
accuracy <- t(sapply(results, `[[`, "accuracy"))
balanced <- t(sapply(results, `[[`, "balanced"))
auc_values <- t(sapply(results, `[[`, "auc"))
unique(unlist(lapply(results, `[[`, "nns_values")))
#> [1] 0 1
summary_table <- rbind(
  "accuracy" = colMeans(accuracy),
  "accuracy, sd across splits" = apply(accuracy, 2, sd),
  "balanced accuracy" = colMeans(balanced),
  "AUC" = c(NA, colMeans(auc_values), NA))
round(summary_table, 3)
#>                            majority class logistic regression XGBoost NNS.boost
#> accuracy                            0.704               0.750   0.748     0.731
#> accuracy, sd across splits          0.019               0.018   0.023     0.024
#> balanced accuracy                   0.500               0.674   0.651     0.612
#> AUC                                    NA               0.775   0.778        NA
```

`NNS.boost` returned only 0 and 1 on every split: for a binary response
it predicts classes, not probabilities, so it has no AUC beyond its
balanced accuracy. The two probability models are thresholded at 0.5 for
accuracy and balanced accuracy, and their AUCs come from the unrounded
probabilities.

<div class="figure" style="text-align: center">

<img src="xgboost_example_files/figure-gfm/accuracy-figure-1.png" alt="Test accuracy of each method on the 50 splits. Each point is one split; the black mark is the mean."  />
<p class="caption">
Test accuracy of each method on the 50 splits. Each point is one split;
the black mark is the mean.
</p>

</div>

### Paired differences

Each split scores every method on the same rows, so the comparison is of
paired differences. Because the 50 training sets overlap, the standard
error below uses the correction of Nadeau and Bengio (2003): the
variance of the differences is multiplied by
$1/J + n_\text{test}/n_\text{train}$, with $J = 50$ splits, instead of
$1/J$.

``` r
paired <- function(a, b) {
  d <- accuracy[, a] - accuracy[, b]
  se <- sqrt((1 / length(d) + 300 / 700) * var(d))
  c(mean = mean(d), corrected_se = se, t = mean(d) / se,
    p = 2 * pt(-abs(mean(d) / se), df = length(d) - 1),
    share_higher = mean(d > 0))
}
comparisons <- rbind(
  "NNS.boost - XGBoost" = paired("NNS.boost", "XGBoost"),
  "NNS.boost - logistic regression" = paired("NNS.boost", "logistic regression"),
  "NNS.boost - majority class" = paired("NNS.boost", "majority class"),
  "XGBoost - logistic regression" = paired("XGBoost", "logistic regression"),
  "XGBoost - majority class" = paired("XGBoost", "majority class"))
round(comparisons, 3)
#>                                   mean corrected_se      t     p share_higher
#> NNS.boost - XGBoost             -0.017        0.015 -1.153 0.254         0.20
#> NNS.boost - logistic regression -0.019        0.018 -1.033 0.307         0.22
#> NNS.boost - majority class       0.027        0.012  2.202 0.032         0.92
#> XGBoost - logistic regression   -0.002        0.016 -0.135 0.893         0.38
#> XGBoost - majority class         0.044        0.013  3.316 0.002         0.98
```

On average, XGBoost classified 74.8% of the test applicants correctly,
logistic regression 75.0%, `NNS.boost` 73.1% and the majority class
70.4%. `NNS.boost` was 1.7 percentage points less accurate than XGBoost
on average, with a corrected standard error of 1.5 points (p = 0.25),
and was more accurate on 20% of the splits. Against always predicting a
good risk, `NNS.boost` gained 2.7 points (p = 0.03) and XGBoost 4.4 (p =
0.002).

## Mushrooms

The `agaricus` data in the xgboost package describe mushrooms by 126 0/1
features, with a training set of 6,513 and a test set of 1,611 labelled
edible or poisonous. The archived page stopped XGBoost after two rounds,
which reproduces its AUC of 0.980:

``` r
data(agaricus.train, package = "xgboost")
data(agaricus.test, package = "xgboost")
train <- xgb.DMatrix(agaricus.train$data, label = agaricus.train$label, nthread = 1)
test_x <- xgb.DMatrix(agaricus.test$data, nthread = 1)
test_y <- agaricus.test$label

quick_start <- xgb.train(
  xgb.params(max_depth = 2, eta = 1, objective = "binary:logistic", nthread = 1),
  train, nrounds = 2, verbose = 0)
quick <- predict(quick_start, test_x)
c(AUC = auc(test_y, quick), accuracy = mean((quick > 0.5) == test_y))
#>       AUC  accuracy 
#> 0.9799301 0.9782744
```

With its default depth and learning rate and the number of rounds chosen
by five-fold cross-validation, as for the credit data, XGBoost
classifies every test mushroom correctly. So does `NNS.boost`, with the
same settings as above.

``` r
set.seed(2026)
params <- xgb.params(objective = "binary:logistic", eval_metric = "logloss",
                     nthread = 1)
cv <- xgb.cv(params, train, nrounds = 2000, nfold = 5,
             early_stopping_rounds = 50, verbose = FALSE)
cv$early_stop$best_iteration
#> [1] 418
tuned <- predict(xgb.train(params, train, nrounds = cv$early_stop$best_iteration,
                           verbose = 0), test_x)
c(AUC = auc(test_y, tuned), accuracy = mean((tuned > 0.5) == test_y))
#>      AUC accuracy 
#>        1        1

nns <- NNS.boost(as.matrix(agaricus.train$data), agaricus.train$label,
                 as.matrix(agaricus.test$data), epochs = 100,
                 feature.importance = FALSE, status = FALSE)$results
c(accuracy = mean(nns == test_y))
#> accuracy 
#>        1
```

The archived page’s gap on this data set, a perfect `NNS.boost` against
an XGBoost AUC of 0.98, came from stopping XGBoost after two rounds.

## Summary

- On the German credit data, with both methods fit and scored on the
  same 50 splits, `NNS.boost` averaged 73.1% accuracy and XGBoost 74.8%;
  logistic regression averaged 75.0% and predicting the majority class
  70.4%.
- `NNS.boost` returns classes for a binary response, so its AUC is its
  balanced accuracy, 0.612 on average, against 0.651 for XGBoost’s
  predictions at a 0.5 threshold. XGBoost’s probabilities also rank
  applicants, with an average AUC of 0.778.
- On the mushroom data, both methods classify all 1,611 test mushrooms
  correctly once XGBoost has enough rounds.

## Reproduce

Build this page from the repository root. It takes about a quarter of an
hour and needs the `xgboost` and `caret` packages; `caret` supplies only
the data.

``` sh
Rscript examples/build-examples.R xgboost_example.Rmd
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
#> [1] xgboost_3.2.1.1 NNS_14.3.1     
#> 
#> loaded via a namespace (and not attached):
#>  [1] digest_0.6.34      fastmap_1.1.1      xfun_0.41          Matrix_1.6-5      
#>  [5] lattice_0.22-5     knitr_1.45         htmltools_0.5.7    RcppParallel_6.2.1
#>  [9] rmarkdown_2.25     cli_3.6.6          grid_4.3.3         data.table_1.14.10
#> [13] compiler_4.3.3     highr_0.10         tools_4.3.3        evaluate_1.0.5    
#> [17] Rcpp_1.1.2         yaml_2.3.8         jsonlite_2.0.0     rlang_1.3.0
```

## References

Chen, T. and Guestrin, C. (2016). XGBoost: a scalable tree boosting
system. *Proceedings of the 22nd ACM SIGKDD International Conference on
Knowledge Discovery and Data Mining*, 785–794.
<https://doi.org/10.1145/2939672.2939785>

Hofmann, H. Statlog (German Credit Data). UCI Machine Learning
Repository. Distributed as `GermanCredit` in the `caret` package.

Nadeau, C. and Bengio, Y. (2003). Inference for the generalization
error. *Machine Learning*, 52(3), 239–281.
<https://doi.org/10.1023/A:1024068626366>
