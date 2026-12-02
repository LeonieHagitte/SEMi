#supplementary_tables.R

library(dplyr)
library(tidyr)
library(knitr)
library(lavaan)

dir.create(
  "results/supplementary",
  recursive = TRUE,
  showWarnings = FALSE
)

# Active simulation conditions

active_keys <- active_cells %>%
  distinct(
    popmodel,
    N,
    moderator,
    delta_lambda,
    delta_nu
  )

# Condition-specific rejection rates

perf_cell_active <- perf_cell_all %>%
  semi_join(
    active_keys,
    by = c(
      "popmodel",
      "N",
      "moderator",
      "delta_lambda",
      "delta_nu"
    )
  )

# Condition-specific sequential classification

perf_sequential_active <- perf_sequential_all %>%
  semi_join(
    active_keys,
    by = c(
      "popmodel",
      "N",
      "moderator",
      "delta_lambda",
      "delta_nu"
    )
  )

nrow(active_keys)
nrow(perf_cell_active)
nrow(perf_sequential_active)

stopifnot(
  nrow(active_keys) == 508,
  nrow(perf_cell_active) == 3048,
  nrow(perf_sequential_active) == 1524
)

#########################################
# Supplementary Table S1
# Rejection under complete MI
#########################################

table_S1 <- perf_cell_active %>%
  filter(popmodel == "0") %>%
  mutate(
    method = recode(
      method,
      MNLFA = "Linear MNLFA",
      MNLFAQ = "Quadratic MNLFA",
      SEMTREE = "SEM tree"
    )
  ) %>%
  select(
    N,
    method,
    level,
    n_total,
    n_eval,
    n_reject,
    rate,
    mcse
  ) %>%
  arrange(N, method, level)

print(table_S1, n = Inf)

table_S1_display <- table_S1 %>%
  mutate(
    result = sprintf("%.3f (%.3f)", rate, mcse)
  ) %>%
  select(N, method, level, result) %>%
  pivot_wider(
    names_from = method,
    values_from = result
  ) %>%
  select(
    N,
    level,
    `Linear MNLFA`,
    `Quadratic MNLFA`,
    `SEM tree`
  ) %>%
  arrange(N, level)

table_S1_display

saveRDS(
  table_S1,
  "results/supplementary/Table_S1_numeric.rds"
)

saveRDS(
  table_S1_display,
  "results/supplementary/Table_S1_display.rds"
)

write.csv(
  table_S1,
  "results/supplementary/Table_S1.csv",
  row.names = FALSE
)
#-----------------------------------------------
# Supplementary Table S2
# Complete condition-specific results

table_S2 <- perf_cell_active %>%
  mutate(
    population_model = recode(
      popmodel,
      "0"    = "L0I0",
      "1.1"  = "LAI0",
      "1.11" = "L0IA",
      "1.12" = "LAIA",
      "1.2"  = "L2I0",
      "1.21" = "L0I2",
      "1.22" = "L2I2",
      "1.3"  = "LAI0_2MInt",
      "1.32" = "LAIA_2MSep"
    ),
    
    method = recode(
      method,
      MNLFA = "Linear MNLFA",
      MNLFAQ = "Quadratic MNLFA",
      SEMTREE = "SEM tree"
    ),
    
    condition_type = case_when(
      delta_lambda %in% c(0.20, 0.30) &
        delta_nu %in% c(0.50, 1.00) ~ "Confirmatory",
      TRUE ~ "Exploratory"
    ),
    
    delta_lambda_active = if_else(
      popmodel %in% c("0", "1.11", "1.21"),
      0,
      delta_lambda
    ),
    
    delta_nu_active = if_else(
      popmodel %in% c("0", "1.1", "1.2", "1.3"),
      0,
      delta_nu
    )
  ) %>%
  select(
    population_model,
    N,
    moderator,
    delta_lambda,
    delta_nu,
    delta_lambda_active,
    delta_nu_active,
    condition_type,
    method,
    level,
    true_noninvariance,
    estimand,
    n_total,
    n_eval,
    n_reject,
    rate,
    mcse,
    mc_lower,
    mc_upper,
    missing_rate
  ) %>%
  arrange(
    population_model,
    N,
    moderator,
    delta_lambda,
    delta_nu,
    method,
    level
  )

table_S2

table_S2_display <- table_S2 %>%
  mutate(
    result = if_else(
      n_eval > 0,
      sprintf("%.3f (%.3f)", rate, mcse),
      NA_character_
    )
  ) %>%
  select(
    population_model,
    N,
    moderator,
    delta_lambda_active,
    delta_nu_active,
    condition_type,
    method,
    level,
    result
  ) %>%
  pivot_wider(
    names_from = c(level, method),
    values_from = result,
    names_glue = "{level}: {method}"
  ) %>%
  select(
    population_model,
    N,
    moderator,
    delta_lambda_active,
    delta_nu_active,
    condition_type,
    `Metric: Linear MNLFA`,
    `Metric: Quadratic MNLFA`,
    `Metric: SEM tree`,
    `Scalar: Linear MNLFA`,
    `Scalar: Quadratic MNLFA`,
    `Scalar: SEM tree`
  ) %>%
  rename(
    delta_lambda = delta_lambda_active,
    delta_nu = delta_nu_active
  )

table_S2_display

write.csv(
  table_S2,
  "results/supplementary/Table_S2_numeric.csv",
  row.names = FALSE
)

write.csv(
  table_S2_display,
  "results/supplementary/Table_S2_display.csv",
  row.names = FALSE
)
#------------------------------------------------------------
# Supplementary Table S3
# Sequential classification probabilities

# Extract condition labels from Table S2

condition_labels <- table_S2 %>%
  distinct(
    population_model,
    N,
    moderator,
    delta_lambda,
    delta_nu,
    delta_lambda_active,
    delta_nu_active,
    condition_type
  )

stopifnot(nrow(condition_labels) == 508)

# Create numerical Table S3

table_S3 <- perf_sequential_active %>%
  mutate(
    population_model = recode(
      popmodel,
      "0"    = "L0I0",
      "1.1"  = "LAI0",
      "1.11" = "L0IA",
      "1.12" = "LAIA",
      "1.2"  = "L2I0",
      "1.21" = "L0I2",
      "1.22" = "L2I2",
      "1.3"  = "LAI0_2MInt",
      "1.32" = "LAIA_2MSep"
    ),
    
    method = recode(
      method,
      MNLFA = "Linear MNLFA",
      MNLFAQ = "Quadratic MNLFA",
      SEMTREE = "SEM tree"
    )
  ) %>%
  left_join(
    condition_labels,
    by = c(
      "population_model",
      "N",
      "moderator",
      "delta_lambda",
      "delta_nu"
    ),
    relationship = "many-to-one"
  ) %>%
  select(-popmodel) %>%
  relocate(
    population_model,
    N,
    moderator,
    delta_lambda,
    delta_nu,
    delta_lambda_active,
    delta_nu_active,
    condition_type,
    method,
    truth_class
  ) %>%
  arrange(
    population_model,
    N,
    moderator,
    delta_lambda,
    delta_nu,
    method
  )

dim(table_S3)

table_S3 <- table_S3 %>%
  mutate(
    across(
      c(
        p_metric_decision,
        p_scalar_decision,
        p_invariance_retained
      ),
      ~ if_else(
        n_seq_eval > 0,
        sqrt(.x * (1 - .x) / n_seq_eval),
        NA_real_
      ),
      .names = "{.col}_mcse"
    ),
    
    missing_rate = (n_total - n_seq_eval) / n_total
  )

dim(table_S3)

format_probability <- function(p, se) {
  ifelse(
    is.na(p) | is.na(se),
    NA_character_,
    sprintf("%.3f (%.3f)", p, se)
  )
}

table_S3_display <- table_S3 %>%
  transmute(
    population_model,
    N,
    moderator,
    delta_lambda = delta_lambda_active,
    delta_nu = delta_nu_active,
    condition_type,
    method,
    truth_class,
    n_seq_eval,
    
    `Metric noninvariance` = format_probability(
      p_metric_decision,
      p_metric_decision_mcse
    ),
    
    `Scalar noninvariance` = format_probability(
      p_scalar_decision,
      p_scalar_decision_mcse
    ),
    
    `Invariance retained` = format_probability(
      p_invariance_retained,
      p_invariance_retained_mcse
    ),
    
    `Correct classification` = format_probability(
      sequential_accuracy,
      mcse_sequential_accuracy
    )
  )

table_S3_display

write.csv(
  table_S3,
  "results/supplementary/Table_S3_numeric.csv",
  row.names = FALSE
)

write.csv(
  table_S3_display,
  "results/supplementary/Table_S3_display.csv",
  row.names = FALSE
)

#--------------------------------------------------------
# Supplementary Table S4
# Runtime and estimation failures
#--------------------------------------------------------

table_S4 <- runtime_summary %>%
  left_join(
    method_failure_summary,
    by = "method",
    relationship = "one-to-one"
  ) %>%
  mutate(
    method = recode(
      method,
      MNLFA = "Linear MNLFA",
      MNLFAQ = "Quadratic MNLFA",
      SEMTREE = "SEM tree"
    ),
    method = factor(
      method,
      levels = c(
        "Linear MNLFA",
        "Quadratic MNLFA",
        "SEM tree"
      )
    )
  ) %>%
  select(
    method,
    attempted_runs,
    failed_runs,
    failure_percent,
    n,
    mean_sec,
    sd_sec,
    median_sec,
    p95_sec
  ) %>%
  arrange(method) %>%
  rename(n_runtime = n)

table_S4

table_S4_display <- table_S4 %>%
  transmute(
    method,
    `Attempted replications` =
      format(attempted_runs, big.mark = ",", trim = TRUE),
    
    `Failed replications` =
      format(failed_runs, big.mark = ",", trim = TRUE),
    
    `Failure rate (%)` =
      sprintf("%.3f", failure_percent),
    
    `Available runtime observations` =
      format(n_runtime, big.mark = ",", trim = TRUE),
    
    `Mean runtime (s)` =
      sprintf("%.2f", mean_sec),
    
    `SD runtime (s)` =
      sprintf("%.2f", sd_sec),
    
    `Median runtime (s)` =
      sprintf("%.2f", median_sec),
    
    `95th percentile runtime (s)` =
      sprintf("%.2f", p95_sec)
  ) %>%
  pivot_longer(
    cols = -method,
    names_to = "Statistic",
    values_to = "Value"
  ) %>%
  pivot_wider(
    names_from = method,
    values_from = Value
  )

table_S4_display

saveRDS(
  table_S4,
  "results/supplementary/Table_S4_numeric.rds"
)

saveRDS(
  table_S4_display,
  "results/supplementary/Table_S4_display.rds"
)

write.csv(
  table_S4,
  "results/supplementary/Table_S4_numeric.csv",
  row.names = FALSE
)

#########################################
# Supplementary Table S5
# Candidate-variable robustness
#########################################

table_S5 <- bind_rows(
  
  tibble(
    panel = "A. Empirical SEM-tree results",
    
    statistic = c(
      "Number of replications",
      "Metric noninvariance detected",
      "True moderator identified",
      "At least one noise predictor selected",
      "True moderator only selected",
      "True moderator and noise predictors selected",
      "Noise predictors only selected",
      "Neither true moderator nor noise predictors selected",
      "Number of recorded errors"
    ),
    
    value = c(
      robustness_summary$n,
      robustness_summary$metric_rejection_rate,
      robustness_summary$successful_moderator_identification_rate,
      robustness_summary$any_noise_selected_rate,
      robustness_summary$true_only_selected_rate,
      robustness_summary$true_and_noise_selected_rate,
      robustness_summary$noise_without_true_rate,
      robustness_summary$neither_selected_rate,
      robustness_summary$n_errors
    ),
    
    type = c(
      "Count",
      rep("Proportion", 7),
      "Count"
    )
  ),
  
  tibble(
    panel = "B. Analytical multiple-testing benchmark",
    
    statistic = c(
      "Number of true null hypotheses",
      "Unadjusted significance level",
      "Family-wise error probability without correction",
      "Bonferroni-adjusted significance level",
      "Family-wise error probability with Bonferroni correction"
    ),
    
    value = c(
      mnlfa_multiplicity$k,
      mnlfa_multiplicity$alpha,
      mnlfa_multiplicity$fwer_independent,
      mnlfa_multiplicity$alpha_bonferroni,
      mnlfa_multiplicity$fwer_independent_bonferroni
    ),
    
    type = c(
      "Count",
      "Probability",
      "Probability",
      "Probability",
      "Probability"
    )
  )
)

print(table_S5, n = Inf)

table_S5_display <- table_S5 %>%
  mutate(
    value = if_else(
      type == "Count",
      format(
        as.integer(value),
        big.mark = ",",
        trim = TRUE
      ),
      sprintf("%.3f", value)
    )
  ) %>%
  select(
    Panel = panel,
    Statistic = statistic,
    Value = value
  )

print(table_S5_display, n = Inf)

saveRDS(
  table_S5,
  "results/supplementary/Table_S5_numeric.rds"
)

saveRDS(
  table_S5_display,
  "results/supplementary/Table_S5_display.rds"
)

write.csv(
  table_S5,
  "results/supplementary/Table_S5_numeric.csv",
  row.names = FALSE
)

#-------------------------------------------------------------
# Supplementary Table S6
# Full baseline CFA parameter estimates
#-------------------------------------------------------------

fit_casp_wlsmv <- readRDS(
  "C:/Users/Leonie.Hagitte/Desktop/gh/SEMi/future_build/fit_casp_wlsmv.rds"
)

cfa_parameters <- parameterEstimates(
  fit_casp_wlsmv,
  standardized = TRUE,
  ci = TRUE,
  level = 0.95
)

print(cfa_parameters)

latent_factors <- lavNames(
  fit_casp_wlsmv,
  type = "lv"
)

table_S6 <- cfa_parameters %>%
  as_tibble() %>%
  mutate(
    parameter_type = case_when(
      op == "=~" ~ "Factor loading",
      
      op == "~~" & lhs != rhs ~
        "Latent factor correlation",
      
      op == "|" ~ "Item threshold",
      
      op == "~~" & lhs == rhs &
        lhs %in% latent_factors ~
        "Latent variance",
      
      op == "~~" & lhs == rhs &
        !lhs %in% latent_factors ~
        "Residual variance",
      
      op == "~*~" ~ "Scaling parameter",
      
      op == "~1" & lhs %in% latent_factors ~
        "Latent mean",
      
      op == "~1" & !lhs %in% latent_factors ~
        "Item intercept",
      
      TRUE ~ "Other"
    ),
    
    parameter_status = case_when(
      parameter_type %in% c(
        "Factor loading",
        "Latent factor correlation",
        "Item threshold"
      ) ~ "Free",
      
      parameter_type == "Residual variance" ~
        "Derived",
      
      TRUE ~ "Fixed"
    )
  ) %>%
  select(
    parameter_type,
    parameter_status,
    lhs,
    op,
    rhs,
    est,
    se,
    z,
    pvalue,
    ci.lower,
    ci.upper,
    std.lv,
    std.all
  )

dim(table_S6)

table_S6 %>%
  count(parameter_type, parameter_status)

table_S6_display <- table_S6 %>%
  filter(
    parameter_type %in% c(
      "Factor loading",
      "Latent factor correlation",
      "Item threshold",
      "Residual variance"
    )
  ) %>%
  mutate(
    Panel = case_when(
      parameter_type == "Factor loading" ~
        "A. Factor loadings",
      
      parameter_type == "Latent factor correlation" ~
        "B. Latent factor correlations",
      
      parameter_type == "Item threshold" ~
        "C. Item thresholds",
      
      parameter_type == "Residual variance" ~
        "D. Residual variances"
    ),
    
    lhs = recode(
      lhs,
      SelfRealization = "Self-realization"
    ),
    
    rhs = recode(
      rhs,
      SelfRealization = "Self-realization"
    ),
    
    Parameter = case_when(
      parameter_type == "Residual variance" ~ lhs,
      TRUE ~ paste(lhs, rhs, sep = " - ")
    ),
    
    Estimate = sprintf("%.3f", est),
    
    SE = if_else(
      parameter_status == "Free",
      sprintf("%.3f", se),
      "--"
    ),
    
    `95% CI` = if_else(
      parameter_status == "Free",
      sprintf("[%.3f, %.3f]", ci.lower, ci.upper),
      "--"
    )
  ) %>%
  arrange(Panel) %>%
  select(
    Panel,
    Parameter,
    Estimate,
    SE,
    `95% CI`
  )

print(table_S6_display, n = Inf)

dim(table_S6_display)

stopifnot(
  nrow(table_S6) == 98,
  ncol(table_S6) == 13,
  nrow(table_S6_display) == 66,
  ncol(table_S6_display) == 5,
  sum(table_S6$parameter_status == "Free") == 54,
  lavInspect(fit_casp_wlsmv, "npar") == 54,
  lavInspect(fit_casp_wlsmv, "converged"),
  lavInspect(fit_casp_wlsmv, "post.check")
)

saveRDS(
  table_S6,
  "results/supplementary/Table_S6_numeric.rds"
)

saveRDS(
  table_S6_display,
  "results/supplementary/Table_S6_display.rds"
)

write.csv(
  table_S6,
  "results/supplementary/Table_S6_numeric.csv",
  row.names = FALSE
)
