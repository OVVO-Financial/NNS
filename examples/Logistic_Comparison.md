NNS classification and logistic regression on a held-out test set
================

- [Data](#data)
- [Models](#models)
- [Results on the test set](#results-on-the-test-set)
- [What the models use](#what-the-models-use)
- [Summary](#summary)
- [Reproduce](#reproduce)
- [References](#references)

This page fits `NNS.stack` classifiers, a logistic regression and a
random forest to one training set and compares their predictions for the
same held-out patients. It replaces an archived page:

- the archived page used the RetailMart data from John Foreman’s book
  *Data Smart* (Wiley, 2013), which are not in this repository, and
  showed no code creating its training objects. This page uses the Pima
  diabetes data in the `MASS` package, which come with a standard
  training set and test set, so it builds without a download;
- its test set dropped incomplete predictor rows and incomplete outcomes
  in separate steps, which keeps them aligned only if the same rows are
  incomplete in both. Every row here is complete, and predictors and
  outcomes are taken from the same rows;
- it rounded the stacked NNS estimates by hand and coded the classes 1
  and 2 for NNS but 0 and 1 for the other models. `NNS.stack` now
  returns classes and class probabilities on the response’s own codes.

## Data

The data describe women of Pima Indian heritage aged 21 or over, living
near Phoenix, Arizona, and tested for diabetes by World Health
Organization criteria (Smith et al. 1988). `MASS` (Venables and Ripley
2002) splits them as in Ripley (1996): 200 women for training and 332
for testing, with seven predictors: number of pregnancies, plasma
glucose concentration, diastolic blood pressure, triceps skin-fold
thickness, body mass index, diabetes pedigree function and age.

``` r
library(MASS)
predictors <- c("npreg", "glu", "bp", "skin", "bmi", "ped", "age")
train <- Pima.tr
test <- Pima.te
y_train <- as.integer(train$type == "Yes")   # 1 = diabetic
y_test <- as.integer(test$type == "Yes")
c(train = nrow(train), train_diabetic = sum(y_train),
  test = nrow(test), test_diabetic = sum(y_test))
#>          train train_diabetic           test  test_diabetic 
#>            200             68            332            109
c(incomplete_train_rows = sum(!complete.cases(train)),
  incomplete_test_rows = sum(!complete.cases(test)))
#> incomplete_train_rows  incomplete_test_rows 
#>                     0                     0
```

## Models

- **logistic regression**: `glm` on all seven predictors;
- **NNS.stack, defaults**: `type = "CLASS"` and the default
  cross-validated tuning;
- **NNS.stack, archived settings**: also `balance = TRUE` and
  `order = "max"`, as on the archived page;
- **random forest**: `randomForest` (Breiman 2001) with its default 500
  trees;
- **majority class**: predicts that no woman is diabetic.

Each model gives a class and a probability of diabetes for every test
woman. The classes come from a 0.5 threshold, except for `NNS.stack`,
which tunes its own threshold on the training data.

``` r
logistic_fit <- glm(type ~ ., data = train, family = binomial)
logistic <- predict(logistic_fit, test, type = "response")

nns_default <- NNS.stack(train[, predictors], y_train, test[, predictors],
                         type = "CLASS", status = FALSE)
nns_archived <- NNS.stack(train[, predictors], y_train, test[, predictors],
                          type = "CLASS", balance = TRUE, order = "max",
                          status = FALSE)
c(default = nns_default$probability.threshold,
  archived_settings = nns_archived$probability.threshold)
#>           default archived_settings 
#>              0.44              0.66

library(randomForest)
set.seed(2026)
forest <- predict(randomForest(type ~ ., data = train), test, type = "prob")[, "Yes"]

classes <- list(
  "logistic regression" = as.integer(logistic > 0.5),
  "NNS.stack, defaults" = nns_default$stack,
  "NNS.stack, archived settings" = nns_archived$stack,
  "random forest" = as.integer(forest > 0.5),
  "majority class" = rep(0L, nrow(test)))
probabilities <- list(
  "logistic regression" = logistic,
  "NNS.stack, defaults" = nns_default$probabilities[, "1"],
  "NNS.stack, archived settings" = nns_archived$probabilities[, "1"],
  "random forest" = forest)
```

## Results on the test set

``` r
library(pROC)
balanced_accuracy <- function(actual, predicted)
  (mean(predicted[actual == 1] == 1) + mean(predicted[actual == 0] == 0)) / 2
rocs <- lapply(probabilities, function(p) roc(y_test, p, quiet = TRUE,
                                              direction = "<"))
results <- data.frame(
  accuracy = sapply(classes, function(p) mean(p == y_test)),
  balanced = sapply(classes, function(p) balanced_accuracy(y_test, p)),
  sensitivity = sapply(classes, function(p) mean(p[y_test == 1] == 1)),
  specificity = sapply(classes, function(p) mean(p[y_test == 0] == 0)),
  AUC = c(sapply(rocs, function(r) as.numeric(auc(r))), NA))
round(results, 3)
#>                              accuracy balanced sensitivity specificity   AUC
#> logistic regression             0.801    0.751       0.606       0.897 0.866
#> NNS.stack, defaults             0.768    0.719       0.578       0.861 0.814
#> NNS.stack, archived settings    0.708    0.637       0.431       0.843 0.781
#> random forest                   0.771    0.722       0.578       0.865 0.820
#> majority class                  0.672    0.500       0.000       1.000    NA
```

<div class="figure" style="text-align: center">

<img src="Logistic_Comparison_files/figure-gfm/auc-figure-1.png" alt="Area under the ROC curve on the 332 test women, with DeLong 95% confidence intervals for each AUC on its own. The paired tests below compare the AUCs directly."  />
<p class="caption">
Area under the ROC curve on the 332 test women, with DeLong 95%
confidence intervals for each AUC on its own. The paired tests below
compare the AUCs directly.
</p>

</div>

Confusion matrices, with actual classes in rows:

``` r
lapply(classes[1:4], function(p)
  table(actual = factor(y_test, 0:1, c("no", "yes")),
        predicted = factor(p, 0:1, c("no", "yes"))))
#> $`logistic regression`
#>       predicted
#> actual  no yes
#>    no  200  23
#>    yes  43  66
#> 
#> $`NNS.stack, defaults`
#>       predicted
#> actual  no yes
#>    no  192  31
#>    yes  46  63
#> 
#> $`NNS.stack, archived settings`
#>       predicted
#> actual  no yes
#>    no  188  35
#>    yes  62  47
#> 
#> $`random forest`
#>       predicted
#> actual  no yes
#>    no  193  30
#>    yes  46  63
```

### Paired comparisons

Every model classified the same 332 women, so the comparisons are
paired. McNemar’s test (1947) uses only the women whom exactly one of
two models classified correctly; DeLong’s test (DeLong et al. 1988, in
`pROC`, Robin et al. 2011) compares two AUCs measured on the same women.

``` r
mcnemar_exact <- function(a, b) {
  right_a <- classes[[a]] == y_test
  right_b <- classes[[b]] == y_test
  only_a <- sum(right_a & !right_b)
  only_b <- sum(!right_a & right_b)
  c(first_only = only_a, second_only = only_b,
    McNemar_p = binom.test(only_a, only_a + only_b)$p.value)
}
delong <- function(a, b) roc.test(rocs[[a]], rocs[[b]], method = "delong")$p.value
pairs <- rbind(
  "NNS defaults vs logistic" = c("NNS.stack, defaults", "logistic regression"),
  "NNS archived vs logistic" = c("NNS.stack, archived settings", "logistic regression"),
  "NNS defaults vs forest" = c("NNS.stack, defaults", "random forest"),
  "forest vs logistic" = c("random forest", "logistic regression"))
paired <- t(apply(pairs, 1, function(ab)
  c(mcnemar_exact(ab[1], ab[2]), AUC_diff = results[ab[1], "AUC"] - results[ab[2], "AUC"],
    DeLong_p = delong(ab[1], ab[2]))))
round(paired, 3)
#>                          first_only second_only McNemar_p AUC_diff DeLong_p
#> NNS defaults vs logistic         13          24     0.099   -0.052    0.000
#> NNS archived vs logistic         18          49     0.000   -0.085    0.000
#> NNS defaults vs forest           21          22     1.000   -0.006    0.703
#> forest vs logistic               11          21     0.110   -0.046    0.002
```

## What the models use

`NNS.stack` combines a nearest-neighbour regression on the selected
predictors with a dimension-reduction regression on one synthetic
predictor per class. The synthetic predictor weights each predictor by
its Spearman correlation with the class and drops those below a tuned
threshold. With the defaults, the equation for the diabetic class keeps:

``` r
coefficients <- nns_default$NNS.dim.red.coefficients[["1"]]
coefficients[coefficients$Coefficient != 0, ]
#>      Variable Coefficient
#> 2         glu   0.4742934
#> 7         age   0.3835566
#> 8 DENOMINATOR   2.0000000
nns_default$NNS.dim.red.threshold
#> [1] 0.3835566
```

The logistic regression, for comparison:

``` r
round(summary(logistic_fit)$coefficients, 4)
#>             Estimate Std. Error z value Pr(>|z|)
#> (Intercept)  -9.7731     1.7704 -5.5203   0.0000
#> npreg         0.1032     0.0647  1.5949   0.1107
#> glu           0.0321     0.0068  4.7319   0.0000
#> bp           -0.0048     0.0185 -0.2571   0.7971
#> skin         -0.0019     0.0225 -0.0852   0.9321
#> bmi           0.0836     0.0428  1.9526   0.0509
#> ped           1.8204     0.6655  2.7353   0.0062
#> age           0.0412     0.0221  1.8643   0.0623
```

## Summary

- On the 332 test women, logistic regression classified 80.1% correctly,
  `NNS.stack` with its defaults 76.8%, with the archived page’s settings
  70.8%, the random forest 77.1% and the majority class 67.2%.
- Logistic regression also ranked the women best, with an AUC of 0.866
  against 0.814 for `NNS.stack` with its defaults (DeLong p \< 0.001).
  Its accuracy advantage over `NNS.stack` rests on 24 women it alone
  classified correctly against 13 (McNemar p = 0.10).
- The default `NNS.stack` equation for the diabetic class keeps glu and
  age, the predictors with the largest rank correlations with diabetes
  in the training set, and drops the rest.
- A single test set of 332 women cannot show how the methods compare on
  other data.

## Reproduce

Build this page from the repository root. It takes a few seconds and
needs the `randomForest` and `pROC` packages; `MASS` ships with R.

``` sh
Rscript examples/build-examples.R Logistic_Comparison.Rmd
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
#> [1] pROC_1.18.5          randomForest_4.7-1.1 MASS_7.3-60.0.1     
#> [4] NNS_14.3.1          
#> 
#> loaded via a namespace (and not attached):
#>  [1] digest_0.6.34      fastmap_1.1.1      xfun_0.41          knitr_1.45        
#>  [5] htmltools_0.5.7    RcppParallel_6.2.1 rmarkdown_2.25     cli_3.6.6         
#>  [9] compiler_4.3.3     highr_0.10         plyr_1.8.9         tools_4.3.3       
#> [13] evaluate_1.0.5     Rcpp_1.1.2         yaml_2.3.8         rlang_1.3.0
```

## References

Breiman, L. (2001). Random forests. *Machine Learning*, 45(1), 5–32.
<https://doi.org/10.1023/A:1010933404324>

DeLong, E. R., DeLong, D. M. and Clarke-Pearson, D. L. (1988). Comparing
the areas under two or more correlated receiver operating characteristic
curves: a nonparametric approach. *Biometrics*, 44(3), 837–845.
<https://doi.org/10.2307/2531595>

McNemar, Q. (1947). Note on the sampling error of the difference between
correlated proportions or percentages. *Psychometrika*, 12(2), 153–157.
<https://doi.org/10.1007/BF02295996>

Ripley, B. D. (1996). *Pattern Recognition and Neural Networks*.
Cambridge University Press. <https://doi.org/10.1017/CBO9780511812651>

Robin, X., Turck, N., Hainard, A., Tiberti, N., Lisacek, F., Sanchez,
J.-C. and Müller, M. (2011). pROC: an open-source package for R and S+
to analyze and compare ROC curves. *BMC Bioinformatics*, 12, 77.
<https://doi.org/10.1186/1471-2105-12-77>

Smith, J. W., Everhart, J. E., Dickson, W. C., Knowler, W. C. and
Johannes, R. S. (1988). Using the ADAP learning algorithm to forecast
the onset of diabetes mellitus. *Proceedings of the Annual Symposium on
Computer Application in Medical Care*, 261–265.

Venables, W. N. and Ripley, B. D. (2002). *Modern Applied Statistics
with S*, 4th edition. Springer.
<https://doi.org/10.1007/978-0-387-21706-2>
