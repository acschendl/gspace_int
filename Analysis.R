renv::init()
install.packages(c("glmmTMB", "dplyr", "readr", "sjPlot",
                   "ggplot2", "patchwork", "tidyr", "broom.mixed"))
renv::snapshot()
###############################################################################
## STEP 0: Libraries & Data
###############################################################################
library(glmmTMB)
library(dplyr)
library(readr)
library(sjPlot)
library(ggplot2)
library(patchwork)
library(tidyr)
library(broom.mixed)

data_path_orig <- file.path("data", "orig_prepared_tripleg_data.csv")
data_path_mapmatch <- file.path("data", "mapmatch_prepared_tripleg_data.csv")

#Load datasets
df_tripleg_orig <- read_csv(data_path_orig, show_col_types = FALSE)
df_tripleg_mapmatch <- read_csv(data_path_mapmatch, show_col_types = FALSE)

# Add a data source indicator
df_tripleg_orig <- df_tripleg_orig %>% mutate(data_source = "original")
df_tripleg_mapmatch <- df_tripleg_mapmatch %>% mutate(data_source = "map_matched")

###############################################################################
## STEP 1: Prepare Data
###############################################################################

# Function to prepare dataset
prepare_dataset <- function(df) {
  df <- df %>%
    mutate(
      is_zero = if_else(greenspace_proportion == 0, 1, 0),
      is_one = if_else(greenspace_proportion == 1, 1, 0),
      is_between = if_else(greenspace_proportion > 0 & greenspace_proportion < 1, 1, 0)
    )

  # Subset for slow vs. motor
  df_slow <- df %>% filter(mode == "slow_mobility")
  df_motor <- df %>% filter(mode == "motorized_mobility")

  # Create datasets for the continuous part (0 < x < 1)
  df_between <- df %>% filter(is_between == 1)
  df_slow_between <- df_slow %>% filter(is_between == 1)
  df_motor_between <- df_motor %>% filter(is_between == 1)

  return(list(
    full = df,
    slow = df_slow,
    motor = df_motor,
    full_between = df_between,
    slow_between = df_slow_between,
    motor_between = df_motor_between
  ))
}

# Prepare both datasets
data_orig <- prepare_dataset(df_tripleg_orig)
data_mapmatch <- prepare_dataset(df_tripleg_mapmatch)

# Distribution comparison
get_distribution <- function(df) {
  zeros <- sum(df$is_zero)
  ones <- sum(df$is_one)
  betweens <- sum(df$is_between)
  total <- nrow(df)

  data.frame(
    category = c("Zeros", "Between 0-1", "Exactly 1"),
    count = c(zeros, betweens, ones),
    percentage = c(zeros/total, betweens/total, ones/total) * 100
  )
}

dist_orig <- get_distribution(data_orig$full) %>% mutate(data_source = "Original")
dist_mapmatch <- get_distribution(data_mapmatch$full) %>% mutate(data_source = "Map-matched")

# Combine and print comparison
distribution_comparison <- bind_rows(dist_orig, dist_mapmatch)
print(distribution_comparison)



###############################################################################
## STEP 2: Define Predictors & Formulas
###############################################################################
# Common predictor terms
full_preds <- "Income_Level + mode +
                 radius_of_gyration_scaled +
                 real_entropy_scaled +
                 nearest_greenspace_distance_scaled +
                 trip_duration_min_scaled +
                 radius_of_gyration_greenspace_scaled + is_weekend + time_of_day"

vif_predictors <- "Income_Level + mode +
                   radius_of_gyration_scaled +
                   real_entropy_scaled +
                   nearest_greenspace_distance_scaled +
                   trip_duration_min_scaled +
                   radius_of_gyration_greenspace_scaled + is_weekend + time_of_day"



# Random effect structure
random_re <- "(1 | user_id)"

# Formula strings for the three-part model
# Part 1: Zero vs Non-zero
zero_formula <- paste("is_zero ~", full_preds, "+", random_re)

# Part 2: One vs Not-one (among non-zeros)
one_formula <- paste("is_one ~", full_preds, "+", random_re)

# Part 3: Beta for values between 0 and 1
beta_formula <- paste("greenspace_proportion ~", full_preds, "+", random_re)

#Multicolinearity check with linear model
vif_formula <- as.formula(paste("greenspace_proportion ~", vif_predictors))
model_test1 <- lm(vif_formula,
                 data = data_orig)

# Calculate VIF Original
vif_values1 <- vif(model_test1)
print("Original Data VIF values")
print(vif_values1)


model_test2 <- lm(vif_formula,
                 data = data_orig)

# Calculate VIF Map-Matched
vif_values2 <- vif(model_test2)
print("Map-matched Data VIF values")
print(vif_values2)
###############################################################################
## STEP 3: Functions to Fit Models
###############################################################################

fit_three_part_model <- function(data_list) {
  # Select appropriate formulas
  zero_form <- zero_formula
  one_form <- one_formula
  beta_form <- beta_formula

  # Check if data_list is a list with components or just a dataframe
  if("full" %in% names(data_list)) {
    # It's a properly structured list
    full_data <- data_list$full
    between_data <- data_list$full_between
  } else if(is.data.frame(data_list)) {
    # It's just a dataframe, handle it appropriately
    full_data <- data_list
    between_data <- full_data %>% filter(is_between == 1)
  } else {
    stop("Invalid data format provided")
  }

  # Get non-zero data
  nonzero_data <- full_data %>% filter(is_zero == 0)

  # Fit models
  m_zero <- glmmTMB(
    formula = as.formula(zero_form),
    data = full_data,
    family = binomial(link = "logit")
  )

  m_one <- glmmTMB(
    formula = as.formula(one_form),
    data = nonzero_data,
    family = binomial(link = "logit")
  )

  m_beta <- glmmTMB(
    formula = as.formula(beta_form),
    data = between_data,
    family = beta_family(link = "logit")
  )

  return(list(
    zero = m_zero,
    one = m_one,
    beta = m_beta
  ))
}

###############################################################################
## STEP 4: Fit Models for Both Datasets
###############################################################################

# Original data models
models_orig <- list(
  full = fit_three_part_model(data_orig)
)

# Map-matched data models
models_mapmatch <- list(
  full = fit_three_part_model(data_mapmatch)
)

###############################################################################
## STEP 5: Model Comparison Functions
###############################################################################

# Function to extract and format model coefficients
extract_coefficients <- function(model, part_name, data_source, model_type) {
  tidy_model <- broom.mixed::tidy(model, conf.int = TRUE) %>%
    filter(effect == "fixed") %>%
    select(term, estimate, std.error, p.value, conf.low, conf.high) %>%
    mutate(
      part = part_name,
      data_source = data_source,
      model_type = model_type
    )

  return(tidy_model)
}

# Function to compare coefficients between original and map-matched models
compare_coefficients <- function(orig_model, mapmatch_model, part_name, model_type) {
  orig_coef <- extract_coefficients(orig_model, part_name, "Original", model_type)
  mapmatch_coef <- extract_coefficients(mapmatch_model, part_name, "Map-matched", model_type)

  # Combine and compute differences
  coef_comparison <- full_join(
    orig_coef,
    mapmatch_coef,
    by = "term",
    suffix = c("_orig", "_mapmatch")
  ) %>%
    mutate(
      diff = estimate_mapmatch - estimate_orig,
      diff_pct = (diff / estimate_orig) * 100,
      is_significant_orig = p.value_orig < 0.05,
      is_significant_mapmatch = p.value_mapmatch < 0.05,
      sign_change = sign(estimate_orig) != sign(estimate_mapmatch) &
        is_significant_orig & is_significant_mapmatch
    ) %>%
    arrange(desc(abs(diff)))

  return(coef_comparison)
}

###############################################################################
## STEP 6: Compare Models and Generate Reports
###############################################################################

# Full model comparisons
full_zero_comparison <- compare_coefficients(
  models_orig$full$zero,
  models_mapmatch$full$zero,
  "Zero",
  "Full"
)

full_one_comparison <- compare_coefficients(
  models_orig$full$one,
  models_mapmatch$full$one,
  "One",
  "Full"
)

full_beta_comparison <- compare_coefficients(
  models_orig$full$beta,
  models_mapmatch$full$beta,
  "Beta",
  "Full"
)

# Combine all comparisons
all_comparisons <- bind_rows(
  full_zero_comparison,
  full_one_comparison,
  full_beta_comparison
)

# Save to CSV
write_csv(all_comparisons, "model_comparison_results.csv")

###############################################################################
## STEP 7: Model Fit Comparison
###############################################################################

# Function to compare model fit
# Improved function to compare model fit that properly handles negative AICs
compare_model_fit <- function(orig_models, mapmatch_models) {
  # Calculate AIC for each model
  fit_metrics <- data.frame(
    model = c("Zero (Full)", "One (Full)", "Beta (Full)",
              "Zero (Slow)", "One (Slow)", "Beta (Slow)",
              "Zero (Motor)", "One (Motor)", "Beta (Motor)"),
    AIC_orig = c(
      AIC(orig_models$full$zero), AIC(orig_models$full$one), AIC(orig_models$full$beta),
      AIC(orig_models$slow$zero), AIC(orig_models$slow$one), AIC(orig_models$slow$beta),
      AIC(orig_models$motor$zero), AIC(orig_models$motor$one), AIC(orig_models$motor$beta)
    ),
    AIC_mapmatch = c(
      AIC(mapmatch_models$full$zero), AIC(mapmatch_models$full$one), AIC(mapmatch_models$full$beta),
      AIC(mapmatch_models$slow$zero), AIC(mapmatch_models$slow$one), AIC(mapmatch_models$slow$beta),
      AIC(mapmatch_models$motor$zero), AIC(mapmatch_models$motor$one), AIC(mapmatch_models$motor$beta)
    )
  ) %>%
    mutate(
      AIC_diff = AIC_mapmatch - AIC_orig,
      better_fit = ifelse(AIC_mapmatch < AIC_orig, "Map-matched", "Original"),
      AIC_diff_magnitude = abs(AIC_diff),
      percent_improvement = ifelse(
        abs(AIC_orig) > 0,
        (AIC_diff/abs(AIC_orig))*100,
        NA
      )
    )

  return(fit_metrics)
}
fit_comparison <- compare_model_fit(models_orig, models_mapmatch)
print("Model fit comparison (AIC):")
print(fit_comparison)
write_csv(fit_comparison, "model_fit_comparison.csv")



###############################################################################
## STEP 10: Summary Report
###############################################################################

# Generate a summary report
summary_report <- data.frame(
  metric = c(
    "Total observations (original)",
    "Total observations (map-matched)",
    "Zeros percentage (original)",
    "Zeros percentage (map-matched)",
    "Ones percentage (original)",
    "Ones percentage (map-matched)",
    "Number of significant coefficients (original)",
    "Number of significant coefficients (map-matched)",
    "Number of sign changes in significant coefficients",
    "Models with better fit (original)",
    "Models with better fit (map-matched)"
  ),
  value = c(
    nrow(data_orig$full),
    nrow(data_mapmatch$full),
    dist_orig$percentage[dist_orig$category == "Zeros"],
    dist_mapmatch$percentage[dist_mapmatch$category == "Zeros"],
    dist_orig$percentage[dist_orig$category == "Exactly 1"],
    dist_mapmatch$percentage[dist_mapmatch$category == "Exactly 1"],
    sum(all_comparisons$is_significant_orig, na.rm = TRUE),
    sum(all_comparisons$is_significant_mapmatch, na.rm = TRUE),
    sum(all_comparisons$sign_change, na.rm = TRUE),
    sum(fit_comparison$better_fit == "Original"),
    sum(fit_comparison$better_fit == "Map-matched")
  )
)

print("Summary report:")
print(summary_report)
write_csv(summary_report, "model_comparison_summary.csv")


