---
title: "Introduction to marginal generalized raking"
author: "Brian Williamson"
date: "2026-12-09"
output: 
  rmarkdown::html_vignette: 
    keep_md: true
    toc: true
    toc_depth: 3
bibliography: papers.bib
vignette: >
  %\VignetteIndexEntry{Introduction to marginal generalized raking}
  %\VignetteEngine{knitr::rmarkdown}
  %\VignetteEncoding{UTF-8}
---
  


## Introduction

Generalized raking (GR) was originally developed in the survey statistics literature to incorporate auxiliary information in estimation [@deville1992calibration;@devaud2019deville]. Recently, it has been used in the biostatistical and epidemiological literature to estimate regression coefficients in parametric models in cases with missing data, including missing data by design (e.g., two-phase studies) [@breslow2009improved_long; @breslow2009using_long]. In this literature, the GR estimator uses influence functions to calibrate initial inverse probability weights for estimation of regression coefficients. We propose _marginal_ GR (MGR), which is aimed towards estimating marginal parameters (e.g., the average treatment effect (ATE)). We generalize the influence function-based theory for GR to marginal estimands. For more details, see the [paper](https://doi.org/10.48550/arXiv.2607.29629) [@williamson2026marginal].

In this vignette, we illustrate how to use the `survey` package to calibrate the weights for an estimator of the ATE using simulated data inspired by a real study of the association between maternal weight gain during pregnancy and the risk of childhood obesity [@shepherd2023multiwave_long].

## Data and scientific question

Our dataset comes from the `optimall` package [@yang2025optimum]. In this hypothetical example, the study data are obtained from electronic health records. These are known to be error-prone and do not have all variables of interest. Ideally, manual chart review would be used to validate the error-prone variables and obtain the additional variables of interest that are missing. However, chart review is expensive and time-consuming, so the original study team determined that they could only afford to validate 750 of 10,335 mother-child pairs. As in the main paper, we will refer to the 10,335 pairs as the phase 1 data (and the error-prone variables as the phase 1 variables), and the 750 pairs with validated and complete variables as the phase 2 data. 



Our scientific aim is to estimate the ATE of increasing maternal weight by greater than 18kg on childhood obesity. This is a binary exposure. We also focus on a binary outcome, which is childhood obesity by age 6 years [@shepherd2023multiwave_long].


``` r
library("dplyr")
```

```
## 
## Attaching package: 'dplyr'
```

```
## The following objects are masked from 'package:stats':
## 
##     filter, lag
```

```
## The following objects are masked from 'package:base':
## 
##     intersect, setdiff, setequal, union
```

``` r
library("tidyr")
# load the maternal weight dataset
data(MatWgt_Sim, package = "optimall")
head(MatWgt_Sim)
```

```
##     id mat_weight_est  race diabetes obesity mat_weight_true
## 1 7667      12.954711 Asian        0       0       10.768935
## 2 8554       9.607124 Asian        0       1        8.892049
## 3 6324      10.998284 Asian        0       0       12.075861
## 4 8320      10.702210 Asian        0       0       10.887584
## 5 8543       6.485988 Asian        1       0        7.331542
## 6  127      13.338445 Asian        0       1       12.936826
```
Maternal race, diabetes, and estimated maternal weight (`mat_weight_est`) are inexpensive to collect and are thus available on all mother-child pairs. However, determining the true maternal weight requires validation. This example dataset contains the true weight change for all 10,335 mothers (`mat_weight_true`), which may or may not have a relationship with the other covariates. 

For this example, we assume that we do not have access to the full dataset with `mat_weight_true` measured on all mothers. Instead, we have `mat_weight_est` on all mothers, which is estimated maternal weight (in [@shepherd2023multiwave_long], estimated maternal weight trajectories using functional principal components analysis based on observed weights and obtained predicted values at conception and delivery). We only have `mat_weight_true` on a validation subsample, which for simplicity we assume is stratified based only on the outcome of childhood obesity:

``` r
# create phase 1 data 
phase1 <- subset(MatWgt_Sim, select = -mat_weight_true)
# select cases and controls
cases <- phase1 %>% 
  filter(obesity == 1)
controls <- phase1 %>% 
  filter(obesity == 0)
# create validation subsample
set.seed(20261130)
phase2_indicator_cases <- sample(1:nrow(cases), size = 750/2, replace = FALSE)
phase2_indicator_controls <- sample(1:nrow(controls), size = 750/2, replace = FALSE)
phase2 <- dplyr::bind_rows(
  cases[phase2_indicator_cases, ],
  controls[phase2_indicator_controls, ]
)
# create two-phase dataset
data <- MatWgt_Sim %>% 
  mutate(validated = as.numeric(id %in% phase2$id),
         mat_weight_true = ifelse(validated == 1, mat_weight_true, NA),
         race = factor(race, levels = c("White", "Asian", "Black", "Other")))
# inspect
head(data)
```

```
##     id mat_weight_est  race diabetes obesity mat_weight_true validated
## 1 7667      12.954711 Asian        0       0        10.76894         1
## 2 8554       9.607124 Asian        0       1              NA         0
## 3 6324      10.998284 Asian        0       0              NA         0
## 4 8320      10.702210 Asian        0       0              NA         0
## 5 8543       6.485988 Asian        1       0              NA         0
## 6  127      13.338445 Asian        0       1        12.93683         1
```

``` r
sum(data$validated)
```

```
## [1] 750
```


## Estimating the ATE of increasing maternal weight by greater than 18kg on childhood obesity

First, we define the binary exposure variable of interest:

``` r
weight_threshold <- 18
# on the two-phase sample
data$greater_weight_est <- as.numeric(data$mat_weight_est > weight_threshold)
data$greater_weight_true <- as.numeric(data$mat_weight_true > weight_threshold)
# on the original dataset; we will use this for comparison below
MatWgt_Sim$greater_weight_true <- as.numeric(MatWgt_Sim$mat_weight_true > weight_threshold)
```

### Estimating the missing-data model

The first step is to estimate the probability of being included in the validation subsample. Even though we know the true probability of selection, using estimated weights has been shown to be more efficient [@robins1994estimation]. We include the outcome in this model due to the sampling design.


``` r
# fit the regression model
valid_fit <- glm("validated ~ race + diabetes + obesity + mat_weight_est + greater_weight_est",
                 data = data, family = "binomial")
prob_obs_init <- predict(valid_fit, type = "response")
# summary of the initial IPCW weights
summary(prob_obs_init)
```

```
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
## 0.03428 0.04604 0.04763 0.07257 0.05439 0.21130
```

### Estimating the treatment propensity model

The second step is to estimate the treatment propensity model. We only need to do this for the two-phase sample, because we will use g-computation to estimate the ATE for the fully unvalidated and fully validated data (for comparison with MGR).


``` r
ps_true <- "greater_weight_true ~ race + diabetes"
# using the phase 2 subsample
ps_fit <- glm(ps_true, data = data, subset = (validated == 1), family = "binomial",
              weights = prob_obs_init)
```

```
## Warning in eval(family$initialize): non-integer #successes in a binomial glm!
```

``` r
ps_1 <- predict(ps_fit, type = "response")
```

### Estimating the outcome regression model

The third step is to estimate the outcome regression model. We can do this in the whole cohort using the unvalidated data; using the validated data (for comparison); and using the phase 2 subsample.


``` r
outcome_model_true <- "obesity ~ greater_weight_true + race + diabetes"
outcome_model_unvalidated <- "obesity ~ greater_weight_est + race + diabetes"
# using the unvalidated data
or_fit_unvalidated <- glm(outcome_model_unvalidated, data = data, family = "binomial")
# using the validated data
or_fit_validated <- glm(outcome_model_true, data = MatWgt_Sim, family = "binomial")
# using the phase 2 data
or_fit <- glm(outcome_model_true, data = data, subset = (validated == 1),
              family = "binomial", weights = prob_obs_init)
```

```
## Warning in eval(family$initialize): non-integer #successes in a binomial glm!
```

### Calibrating the weights

The final step, for the MGR estimator with outcome regression and propensity score estimated in the phase 2 data, is to calibrate the missing-data weights. This requires estimating the ideal-data influence functions, which we do using multiple imputation with 10 imputed datasets. For this procedure we use a special version of imputation that creates predictions for all subjects (including those with phase 2 data), because the auxiliary variables for calibration can only include functions of phase 1 data (and no phase 2 data). Further, here we calibrate based on the marginal influence functions, which is why we have a different number of calibration variables than the number of variables in the outcome regression model. We also calibrate based on the strata (childhood obesity).

``` r
# define complete-case dataset
phase_1_formula <- "~ race + diabetes + greater_weight_est"
strata_form <- "~ obesity"
# set up some useful objects for later on
or_plus_auxiliary <- data[, c("race", "diabetes", "obesity", "greater_weight_true")]
data_cc <- or_plus_auxiliary %>% 
  na.omit()
fully_observed_cols <- (colSums(is.na(or_plus_auxiliary)) == 0)
fully_observed_data <- or_plus_auxiliary[complete.cases(or_plus_auxiliary), fully_observed_cols]
# get outcome regression predictions
data1 <- data0 <- data_cc
data1$greater_weight_true <- 1
data0$greater_weight_true <- 0
preds <- predict(or_fit, type = "response")
preds_1 <- predict(or_fit, data = data1, type = "response")
preds_0 <- predict(or_fit, data = data0, type = "response")
# get initial estimates of the exposure-specific means
mu1_init <- mean(preds_1)
mu0_init <- mean(preds_0)
# estimate the ideal-data IFs. Involves imputation.
set.seed(202611301)
all_eifs <- get_all_eifs(data = data, fully_observed_data = fully_observed_data, 
                         Q = preds, Q_1 = preds_1, Q_0 = preds_0,
                         g_1 = ps_1, g_0 = 1 - ps_1, delta = data$validated,
                         prob_obs = prob_obs_init, type = "aipw",
                         psi_1 = mu1_init, psi_0 = mu0_init, 
                         coefficient_of_interest = "greater_weight_true",
                         missing_indicator = "validated", family = "binomial",
                         outcome_name = "obesity", glm_fit = or_fit, 
                         or_data = or_plus_auxiliary, fully_observed_cols = fully_observed_cols,
                         outcome_formula = outcome_model_true, tx_formula = ps_true,
                         phase_1_formula = phase_1_formula, use_imputation = TRUE, 
                         use_meat = FALSE, n_imp = 10)
# calibrate the weights, using survey
library("survey")
all_calibrated_weights <- get_all_calibrated_weights(
  data = data, missing_indicator = "validated", ip_weights = 1 / prob_obs_init,
  raking_variables = list("eif_1" = all_eifs$projection_1, 
                          "eif_0" = all_eifs$projection_0,
                          "eif_rd" = all_eifs$projection_rd),
  rake_on_outcome = TRUE, conditional = FALSE, rake_on_exposure = FALSE,
  rake_on_covars = FALSE, calibrate_separate = FALSE, rescale_miss = FALSE,
  tx_type = "ipw", family = "binomial", outcome_name = "obesity",
  errorprone_outcome_name = "obesity", exposure_name = "greater_weight_true", 
  stratified = TRUE, strata_form = strata_form
)
final_prob_obs_1 <- 1 / all_calibrated_weights$tx_mean_1
final_prob_obs_0 <- 1 / all_calibrated_weights$tx_mean_0
```

### ATE: unvalidated data
We estimate the ATE in the unvalidated data using g-computation as follows:

``` r
data1_unvalidated <- data0_unvalidated <- data
data1_unvalidated$greater_weight_est <- 1
data0_unvalidated$greater_weight_est <- 0
exposure_mean_0_unvalidated <- mean(
  predict(or_fit_unvalidated, newdata = data0_unvalidated, type = "response")
)
exposure_mean_1_unvalidated <- mean(
  predict(or_fit_unvalidated, newdata = data1_unvalidated, type = "response")
)
ate_unvalidated <- exposure_mean_1_unvalidated - exposure_mean_0_unvalidated
# SE, obtained using bootstrap
get_gcomp_se <- function(data, indices, formula, validated = TRUE) {
  d <- data[indices, ]
  fit <- glm(formula, data = d, family = "binomial")
  d1 <- d0 <- d
  if (validated) {
    d1$greater_weight_true <- 1
    d0$greater_weight_true <- 0
  } else {
    d1$greater_weight_est <- 1
    d0$greater_weight_est <- 0
  }
  mu1 <- predict(fit, newdata = d1, type = "response")
  mu0 <- predict(fit, newdata = d0, type = "response")
  mean(mu1 - mu0)
}
library("boot")
set.seed(20261209)
boot_results <- boot(data = data, statistic = get_gcomp_se, R = 2000, 
                     formula = outcome_model_unvalidated, validated = FALSE)
ate_unvalidated_se <- sd(boot_results$t[, 1])
ci_init <- as.numeric(ate_unvalidated + ate_unvalidated_se %o% qnorm(c(0.025, 0.975)))
ate_unvalidated_ci <- sprintf("(%.3f, %.3f)", ci_init[1], ci_init[2])
```
We use the bootstrap for variance estimation because the influence function for a g-computation estimator is not the same as the influence function for our MGR estimator.

### ATE: fully-validated data
We estimate the ATE in the validated data as follows:

``` r
data1_validated <- data0_validated <- MatWgt_Sim
data1_validated$greater_weight_true <- 1
data0_validated$greater_weight_true <- 0
exposure_mean_0_validated <- mean(
  predict(or_fit_validated, newdata = data0_validated, type = "response")
)
exposure_mean_1_validated <- mean(
  predict(or_fit_validated, newdata = data1_validated, type = "response")
)
ate_validated <- exposure_mean_1_validated - exposure_mean_0_validated
# SE, obtained using bootstrap
set.seed(20261209)
boot_results_validated <- boot(data = MatWgt_Sim, statistic = get_gcomp_se, R = 2000, 
                               formula = outcome_model_true, validated = TRUE)
ate_validated_se <- sd(boot_results_validated$t[, 1])
ci_init <- as.numeric(ate_validated + ate_validated_se %o% qnorm(c(0.025, 0.975)))
ate_validated_ci <- sprintf("(%.3f, %.3f)", ci_init[1], ci_init[2])
```
Again, we use the bootstrap for variance estimation.

### ATE: partially-validated data
We estimate the ATE in the partially-validated data using MGR as follows:

``` r
# estimate the treatment-specific means, get SEs and CIs
mu1 <- sum(
  (1 / final_prob_obs_1) / mean(1 / final_prob_obs_1) * (
    as.numeric(data_cc$greater_weight_true == 1) * (1 / ps_1) * (data_cc$obesity - preds) + preds_1
  )
) / sum(1 / final_prob_obs_1)
mu0 <- sum(
  (1 / final_prob_obs_0) / mean(1 / final_prob_obs_0) * (
    as.numeric(data_cc$greater_weight_true == 0) * (1 / (1 - ps_1)) * (data_cc$obesity - preds) + preds_0
  )
) / sum(1 / final_prob_obs_0)
ate_mgr <- mu1 - mu0
# get standard errors using the efficient influence function
final_ps_list <- get_propensity_score(data = data_cc[, c("greater_weight_true", "race", "diabetes")],
                                      formula = ps_true, model = "parametric",
                                      variable = "greater_weight_true", use_weights = TRUE,
                                      weights = final_prob_obs_1)
final_or_list <- get_outcome_regression(data = data_cc[, c("obesity", "greater_weight_true", 
                                                           "race", "diabetes")], 
                                        formula = outcome_model_true, model = "parametric",
                                        coefficient_of_interest = "greater_weight_true",
                                        family = binomial(), use_weights = TRUE,
                                        weights = final_prob_obs_1)
prob_obs_long <- prob_obs_init
prob_obs_long[data$validated == 1] <- final_prob_obs_1
final_observed_if_mu_1 <- observed_data_eif(
  delta = data$validated, prob_obs = prob_obs_long, full_eif = all_eifs$par_if_mu_1,
  eif_projection = all_eifs$projection_1
)
final_observed_if_mu_0 <- observed_data_eif(
  delta = data$validated, prob_obs = prob_obs_long, full_eif = all_eifs$par_if_mu_0,
  eif_projection = all_eifs$projection_0
)
final_observed_if_ate <- observed_data_eif(
  delta = data$validated, prob_obs = prob_obs_long, full_eif = all_eifs$par_if_rd,
  eif_projection = all_eifs$projection_rd
)
se_mu_1 <- as.numeric(sqrt(crossprod(matrix(final_observed_if_mu_1))) / (nrow(data)))
se_mu_0 <- as.numeric(sqrt(crossprod(matrix(final_observed_if_mu_0))) / (nrow(data)))
ate_mgr_se <- as.numeric(sqrt(crossprod(matrix(final_observed_if_ate))) / (nrow(data)))
# confidence interval
ci_init <- as.numeric(ate_mgr + ate_mgr_se %o% qnorm(c(0.025, 0.975)))
ate_mgr_ci <- sprintf("(%.3f, %.3f)", ci_init[1], ci_init[2])
```

### Results
We present the results below:

``` r
tibble::tibble(
  "Estimator" = c("Unvalidated", "Fully-validated", "MGR"),
  "Estimate" = c(ate_unvalidated, ate_validated, ate_mgr),
  "SE" = c(ate_unvalidated_se, ate_validated_se, ate_mgr_se),
  "95% CI" = c(ate_unvalidated_ci, ate_validated_ci, ate_mgr_ci)
)
```

```
## # A tibble: 3 × 4
##   Estimator       Estimate     SE `95% CI`       
##   <chr>              <dbl>  <dbl> <chr>          
## 1 Unvalidated      -0.0209 0.0134 (-0.047, 0.005)
## 2 Fully-validated  -0.0116 0.0136 (-0.038, 0.015)
## 3 MGR              -0.0112 0.0353 (-0.080, 0.058)
```

## Appendix: helper functions

We use the same helper functions as in the main manuscript simulations and data analysis. You can see these functions [here](https://github.com/bdwilliamson/mgr_parametric_supplementary/blob/main/00_utils.R).

The top-level helper functions that we call in this vignette are provided below in the order in which they appear in the vignette:

``` r
# get efficient intluence functions --------------------------------------------
# get nonparametric, parametric ideal-data EIFs and observed-data EIFs
# @param data the dataset used for fitting the outcome regression model. complete cases
# @param fully_observed_data data (complete cases) on columns that are always observed
# @param Q predictions from outcome regression model (A as observed)
# @param Q_1 predictions from outcome regression model (A = 1)
# @param Q_0 predictions from outcome regression model (A = 0)
# @param g_1 propensity score for treatment (A = 1)
# @param g_0 propensity score for not treatment (A = 0)
# @param delta indicator of being fully observed (1 = observed)
# @param prob_obs the probability of being fully observed
# @param type type of outcome/tx propensity estimator
# @param psi_1 an initial estimator of outcome mean under A = 1
# @param psi_0 an initial estimator of outcome mean under A = 0
# @param coefficient_of_interest character of treatment name
# @param outcome_name the name of the outcome variable
# @param glm_fit the working glm outcome regression model fit
# @param or_data dataset (complete cases) for the outcome regression
# @param fully_observed_cols the columns that are always observed
# @param outcome_formula the outcome regression formula
# @param tx_formula the treatment-assignment formula
# @param phase_1_formula the variables fully observed in phase 1
# @param use_meat logical, if true uses sandwich::meat (outer product of empirical estimating functions)
#         rather than bread (empirical Hessian)
# @param use_imputation logical, if true use MI to estimate EIF projection
# @param use_hal logical, use HAL to estimate EIF projection
# @param use_basis logical, use basis expansion to estimate EIF projection
# @param use_projection_intercept logical, use an intercept in estimating EIF projection
# @return all IFs for treatment-specific means, ATE, RR, OR
get_all_eifs <- function(data = NULL,
                         fully_observed_data = NULL,
                         Q = rep(1, nrow(data)),
                         Q_1 = rep(1, nrow(data)),
                         Q_0 = rep(1, nrow(data)),
                         g_1 = rep(1, nrow(data)),
                         g_0 = 1 - g_1,
                         delta = rep(1, nrow(data)),
                         prob_obs = rep(1, nrow(data)),
                         type = "ipw",
                         psi_1 = 0,
                         psi_0 = 0,
                         coefficient_of_interest = "A",
                         missing_indicator = "Delta",
                         outcome_name = "Y",
                         family = gaussian(),
                         glm_fit = NULL,
                         or_data = NULL,
                         fully_observed_cols = NULL,
                         outcome_formula = "Y ~ X",
                         tx_formula = "X ~ Z",
                         phase_1_formula = NULL,
                         use_meat = TRUE,
                         use_imputation = FALSE,
                         use_hal = FALSE,
                         use_basis = FALSE,
                         use_projection_intercept = FALSE,
                         rescale_miss = FALSE, rescale_ps = FALSE, n_imp = 10) {
  dat_cc <- data[complete.cases(data), ]
  # get full-data EIFs
  full_data_eifs <- get_ideal_data_eifs(data = data, Q = Q, Q_1 = Q_1, Q_0 = Q_0,
                                        g_1 = g_1, g_0 = g_0, type = type,
                                        psi_1 = psi_1, psi_0 = psi_0,
                                        coefficient_of_interest = coefficient_of_interest,
                                        outcome_name = outcome_name, glm_fit = glm_fit,
                                        use_meat = use_meat)
  par_if_mu_1 <- full_data_eifs$if_1
  par_if_mu_0 <- full_data_eifs$if_0
  par_if_rd <- full_data_eifs$if_rd
  par_if_rr <- full_data_eifs$if_rr
  par_if_or <- full_data_eifs$if_or
  par_if_rr_nolog <- full_data_eifs$if_rr_nolog
  # estimate the IF projections
  if (use_imputation) {
    # estimate using MI
    mi_eifs <- estimate_eif_projection_mi(
      outcome_formula = outcome_formula, tx_formula = tx_formula,
      phase_1_formula = phase_1_formula,
      data = data, missing_indicator = missing_indicator,
      coefficient_of_interest = coefficient_of_interest,
      outcome_name = outcome_name, n_imp = n_imp, conditional = FALSE,
      use_sl = FALSE, model = "parametric", sl_args = list(),
      family = family, miss_prob = prob_obs, tx_type = type, 
      rescale_miss = rescale_miss, rescale_ps = rescale_ps,
      use_meat = use_meat
    )
    if_projections_1 <- mi_eifs$eif_1
    if_projections_0 <- mi_eifs$eif_0
    if_projections_rd <- mi_eifs$eif_rd
    if_projections_rr <- mi_eifs$eif_rr
    if_projections_rr_nolog <- mi_eifs$eif_rr_nolog
    if_projections_or <- mi_eifs$eif_or
  } else {
    reg_eifs <- estimate_eif_projection_regression(
      eif_1 = par_if_mu_1, eif_0 = par_if_mu_0, eif_rd = par_if_rd,
      eif_rr = par_if_rr, eif_or = par_if_or, fully_observed_data = fully_observed_data,
      fully_observed_cols = fully_observed_cols, or_data = or_data, use_hal = use_hal,
      use_basis = use_basis, use_projection_intercept = use_projection_intercept
    )
    if_projections_1 <- reg_eifs$projection_1
    if_projections_0 <- reg_eifs$projection_0
    if_projections_rd <- reg_eifs$projection_rd
    if_projections_rr <- reg_eifs$projection_rr
    if_projections_rr_nolog <- rep(NA, length(reg_eifs$projection_rr))
    if_projections_or <- reg_eifs$projection_or
  }
  # estimate the observed-data influence functions
  observed_if_mu_1 <- observed_data_eif(
    delta = delta, prob_obs = prob_obs,
    full_eif = par_if_mu_1, eif_projection = if_projections_1
  )
  observed_if_mu_0 <- observed_data_eif(
    delta = delta, prob_obs = prob_obs,
    full_eif = par_if_mu_0, eif_projection = if_projections_0
  )
  observed_if_rd <- observed_data_eif(
    delta = delta, prob_obs = prob_obs,
    full_eif = par_if_rd, eif_projection = if_projections_rd
  )
  observed_if_rr <- observed_data_eif(
    delta = delta, prob_obs = prob_obs,
    full_eif = par_if_rr, eif_projection = if_projections_rr
  )
  observed_if_or <- observed_data_eif(
    delta = delta, prob_obs = prob_obs,
    full_eif = par_if_or, eif_projection = if_projections_or
  )
  observed_if_rr_nolog <- observed_data_eif(
    delta = delta, prob_obs = prob_obs,
    full_eif = par_if_rr_nolog, eif_projection = if_projections_rr_nolog
  )
  # return
  return(list("obs_if_ate" = observed_if_rd, "obs_if_rr" = observed_if_rr, "obs_if_or" = observed_if_or,
              "obs_if_mu_1" = observed_if_mu_1, "obs_if_mu_0" = observed_if_mu_0,
              "np_if_mu_1" = full_data_eifs$np_if_1, "np_if_mu_0" = full_data_eifs$np_if_0,
              "par_if_mu_1" = par_if_mu_1, "par_if_mu_0" = par_if_mu_0,
              "par_if_rd" = par_if_rd, "par_if_rr" = par_if_rr, "par_if_or" = par_if_or,
              "projection_1" = if_projections_1, "projection_0" = if_projections_0,
              "projection_rd" = if_projections_rd, "projection_rr" = if_projections_rr,
              "projection_or" = if_projections_or,
              "obs_if_rr_nolog" = observed_if_rr_nolog, "par_if_rr_nolog" = par_if_rr_nolog,
              "projection_rr_nolog" = if_projections_rr_nolog
  ))
}

# calibrate weights ------------------------------------------------------------
# get all calibrated weights using survey
# @param raking_variables a list of the raking variables
# @param rake_on_outcome, rake_on_exposure, rake_on_covars calibrate on outcome and/or covariates
# @param rescale should we rescale the weights to have mean 1?
# @param calibrate_separate should we calibrate the weights for each parameter separately?
# @param tx_type how we are adjusting for the propensity (ipw, aipw, adjusting)
# @return calibrated weights for treatment-specific means, RD, RR, and OR
# @param stratified is this a stratified design or Poisson sampling?
# @param strata_form the formula for stratification
get_all_calibrated_weights <- function(data = NULL, missing_indicator = "Delta",
                                       ip_weights = NULL,
                                       raking_variables = NULL,
                                       rake_on_outcome = TRUE,
                                       rake_on_exposure = TRUE,
                                       rake_on_covars = FALSE,
                                       rescale_miss = FALSE, family = "binomial",
                                       calibrate_separate = TRUE,
                                       conditional = FALSE,
                                       tx_type = "ipw",
                                       outcome_name = "Y",
                                       errorprone_outcome_name = "Y",
                                       exposure_name = "X",
                                       stratified = FALSE,
                                       strata_form = "") {
  if (is.character(family)) {
    family <- match.fun(family)()
  }
  raking_outcome_name <- outcome_name
  if (errorprone_outcome_name != outcome_name) {
    raking_outcome_name <- errorprone_outcome_name
  }
  if (isTRUE(calibrate_separate)) {
    # get the raking formula
    if (conditional) {
      raking_eifs <- paste0("~ ", paste0(paste0("inf", 1:ncol(raking_variables$eif)), collapse = " + "))
    } else {
      raking_eifs <- "~ eif"
    }
    raking_formula <- paste0(raking_eifs,
                             switch(as.numeric(rake_on_outcome) + 1, "", 
                                    paste0(" + ", raking_outcome_name)),
                             switch(as.numeric(rake_on_exposure) + 1, "", 
                                    paste0(" + ", exposure_name)),
                             switch(as.numeric(rake_on_covars) + 1, "", 
                                    paste0(" +", unlist(strsplit(formula, "~")[[1]])[2])))
    # calibrate the weights for treatment-specific mean
    calibrated_design_1 <- get_calibrated_design(
      data = data, missing_indicator = missing_indicator, raking_formula = raking_formula,
      eif = raking_variables$eif_1, ip_weights = ip_weights, stratified = stratified,
      strata_form = strata_form
    )
    calibrated_weights_1 <- weights(calibrated_design_1)
    # calibrate the weights for control-specific mean
    calibrated_design_0 <- get_calibrated_design(
      data = data, missing_indicator = missing_indicator, raking_formula = raking_formula,
      eif = raking_variables$eif_0, ip_weights = ip_weights, stratified = stratified,
      strata_form = strata_form
    )
    calibrated_weights_0 <- weights(calibrated_design_0)
    # calibrate the weights for RD
    calibrated_design_rd <- get_calibrated_design(
      data = data, missing_indicator = missing_indicator, raking_formula = raking_formula,
      eif = raking_variables$eif_rd, ip_weights = ip_weights, stratified = stratified,
      strata_form = strata_form
    )
    calibrated_weights_rd <- weights(calibrated_design_rd)
    if (family$family != "gaussian") {
      # calibrate the weights for RR
      calibrated_design_rr <- get_calibrated_design(
        data = data, missing_indicator = missing_indicator, raking_formula = raking_formula,
        eif = raking_variables$eif_rr, ip_weights = ip_weights, stratified = stratified,
        strata_form = strata_form
      )
      calibrated_weights_rr <- weights(calibrated_design_rr)
      # calibrate the weights for OR
      calibrated_design_or <- get_calibrated_design(
        data = data, missing_indicator = missing_indicator, raking_formula = raking_formula,
        eif = raking_variables$eif_or, ip_weights = ip_weights, stratified = stratified,
        strata_form = strata_form
      )
      calibrated_weights_or <- weights(calibrated_design_or)
    } else {
      calibrated_weights_rr <- calibrated_weights_or <- calibrated_weights_rd
    }
  } else {
    # get the raking formula
    if (conditional) {
      raking_eifs <- paste0("~ ", paste0(paste0("inf", 1:ncol(raking_variables$eif)), collapse = " + "))
    } else {
      if (family$family == "gaussian") {
        raking_eifs <- c("0", "1", "rd")
      } else {
        # raking_eifs <- c("0", "1", "rd", "rr", "or")
        raking_eifs <- c("0", "1")
      }
      raking_eifs <- paste0("~ ", paste(paste0("eif_", raking_eifs), collapse = " + "))
    }
    raking_formula <- paste0(raking_eifs,
                             switch(as.numeric(rake_on_outcome) + 1, "", 
                                    paste0(" + ", raking_outcome_name)),
                             switch(as.numeric(rake_on_exposure) + 1, "", 
                                    paste0(" + ", exposure_name)),
                             switch(as.numeric(rake_on_covars) + 1, "", 
                                    paste0(" +", unlist(strsplit(formula, "~")[[1]])[2])))
    if (conditional) {
      all_eifs <- raking_variables$eif
      data2 <- cbind.data.frame(data, all_eifs)
      names(data2)[(ncol(data) + 1):ncol(data2)] <- paste0("inf", 1:ncol(all_eifs))
    } else {
      # all_eifs <- do.call(cbind.data.frame, raking_variables[-1])
      all_eifs <- do.call(cbind.data.frame, raking_variables)
      data2 <- cbind.data.frame(data, all_eifs)
    }
    calibrated_design <- get_calibrated_design(
      data = data2, missing_indicator = missing_indicator, raking_formula = raking_formula,
      ip_weights = ip_weights, stratified = stratified,
      strata_form = strata_form
    )
    calibrated_weights <- weights(calibrated_design)
    calibrated_weights_1 <- calibrated_weights_0 <- 
      calibrated_weights_rd <- calibrated_weights_rr <- 
      calibrated_weights_or <- calibrated_weights
  }
  
  if (rescale_miss) {
    output_list <- list("tx_mean_1" = calibrated_weights_1 / mean(calibrated_weights_1),
                        "tx_mean_0" = calibrated_weights_0 / mean(calibrated_weights_0),
                        "rd" = calibrated_weights_rd / mean(calibrated_weights_rd),
                        "rr" = calibrated_weights_rr / mean(calibrated_weights_rr),
                        "or" = calibrated_weights_or / mean(calibrated_weights_or))
  } else {
    output_list <- list("tx_mean_1" = calibrated_weights_1, "tx_mean_0" = calibrated_weights_0,
                        "rd" = calibrated_weights_rd, "rr" = calibrated_weights_rr,
                        "or" = calibrated_weights_or)
  }
  return(output_list)
}
# estimate propensity score and outcome regression -----------------------------
# estimate a propensity score
# @param data the dataset
# @param formula the missing-data formula
# @param variable the variable name of interest
# @param model "parametric" to use a glm, otherwise use SL
# @param sl_args arguments to pass to superlearner
get_propensity_score <- function(data = NULL, formula = NULL,
                                 variable = "Delta", model = "parametric",
                                 sl_args = list(), use_weights = TRUE,
                                 weights = rep(1, nrow(data))) {
  if (use_weights) {
    ipw_weights <- weights
  } else {
    ipw_weights <- rep(1, nrow(data))
  }
  if (model == "parametric" | (length(sl_args$lib) == 1 & all(sl_args$lib == "SL.glm"))) {
    data$ipw_weights <- ipw_weights
    fit <- glm(formula = as.formula(formula), family = "quasibinomial", data = data,
               weights = ipw_weights)
    propensity_score_1 <- predict(fit, type = "response")
    propensity_score_0 <- 1 - propensity_score_1
  } else {
    these_terms <- terms.formula(as.formula(formula))
    these_data <- data[, gsub(" ", "", rownames(attr(these_terms, "factors")))]
    if (length(sl_args$lib) == 1 & all(sl_args$lib == "SL.glm")) {
      family <- "quasibinomial"
    } else {
      family <- "binomial"
    }
    fit <- SuperLearner::SuperLearner(
      Y = these_data[[variable]], X = these_data[, !grepl(variable, names(these_data))],
      SL.library = sl_args$lib, cvControl = list(V = sl_args$K,
                                                 stratifyCV = sl_args$stratifyCV),
      family = family, method = "method.CC_nloglik", obsWeights = ipw_weights
    )
    pred <- predict(fit, onlySL = TRUE)$pred
    propensity_score_1 <- pred
    propensity_score_0 <- (1 - pred)
    num_coefs <- NA
  }
  ip_weights <- 1 / propensity_score_1
  return(list("ps_1" = propensity_score_1, "ps_0" = propensity_score_0,
              "ip_weights" = ip_weights, "fit" = fit))
}

get_outcome_regression <- function(data = NULL, formula = NULL,
                                   coefficient_of_interest = "A",
                                   model = "parametric", family = "gaussian",
                                   use_weights = TRUE,
                                   weights = rep(1, nrow(data))) {
  data$wts <- rep(1, nrow(data))
  if (use_weights) {
    data$wts <- weights
  }
  if (model == "parametric") {
    if (family$family == "binomial") {
      if (family$link == "logit") {
        fam2 <- quasibinomial()
      } else {
        fam2 <- quasibinomial(link = "probit")
      }
    } else {
      fam2 <- gaussian()
    }
    fit <- glm(formula = as.formula(formula), data = data, family = fam2,
               weights = wts)
    preds <- predict(fit, type = "response")
    data0 <- data1 <- data
    data0[[coefficient_of_interest]] <- 0
    data1[[coefficient_of_interest]] <- 1
    preds_0 <- predict(fit, newdata = data0, type = "response")
    preds_1 <- predict(fit, newdata = data1, type = "response")
  }
  return(list("preds" = preds, "preds_0" = preds_0, "preds_1" = preds_1, "fit" = fit))
}
# obtain an observed-data EIF --------------------------------------------------
# observed-data influence function
# @param delta indicator of being observed (1) or missing
# @param prob_obs probability of being observed
# @param full_eif the full-data EIF
# @param eif_projection the projection of the full-data EIF onto the observed data
observed_data_eif <- function(delta = NULL, prob_obs = NULL, full_eif = NULL,
                              eif_projection = NULL) {
  obs_eif <- vector("numeric", length = length(delta))
  obs_eif[delta == 1] <- 1 / prob_obs[delta == 1] * (full_eif - eif_projection[delta == 1]) + 
    eif_projection[delta == 1]
  obs_eif[delta == 0] <- eif_projection[delta == 0]
  # obs_eif <- as.numeric(delta == 1) / prob_obs * full_eif -
  #   (as.numeric(delta == 1) - prob_obs) / prob_obs * eif_projection
  return(obs_eif)
}
```

## References
