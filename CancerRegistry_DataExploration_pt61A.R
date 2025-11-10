

###############################
#
# Purpose: Naive Exploration pt.5.1!
# Name: Lea Gschwenter
# Naive Model, Logistic with observed data
#
###############################

# Predictors
numeric_vars <- c(
  "pathsize", "time_dx_to_tx", "index_age", "birth_year", "pr_pct", "er_pct"
)

nominal_vars <- c(
  "cant","civ","lat","topo","mph",
  "tt1","tt2", "lymph","ven", "her2rec", 
  "sfu", "m_detec", "cm"
)

ordinal_vars <- c("pt","pn","stg_filled","grd")

all_predictors <- c(numeric_vars, nominal_vars, ordinal_vars)


## Checking Variables ##
table(df_patient$lat)
table(df_patient$her2rec)
hist(df_patient$follow_up_age)
hist(df_patient$time_dx_to_tx)
summary(df_patient$time_dx_to_tx)
table(df_patient$cant)
table(df_patient$cant[df_patient$outcome == 1])
View(rel_pairs) # Dataframe or Relapse Patients + when relapse occured
hist(rel_pairs$time_years)

# ----------------------------- NA RELAPSE_YEAR INVESTIGATION -------------------------------- #

# 1. Investigating Patients where relapse_year = NA
missing_relapse_patids <- rel_pairs %>% # 8 patients
  filter(is.na(relapse_year)) %>%
  pull(patid)

patients_to_investigate <- df_patient %>%
  filter(patid %in% missing_relapse_patids)

View(patients_to_investigate[,c(1,3,6,8,10,12,14,32)]) # Follow-up year ≠ Relapse year, so best to exclude patients


# 2. Choosing Time Window for Relapse

time_windows <- c(5, 7, 10, 12, 14)

rel_pairs_complete <- rel_pairs %>% # Only patients where relapse_year ≠ NA
  filter(!is.na(relapse_year))

capture_analysis <- data.frame(
  time_window = time_windows,
  n_relapses = sapply(time_windows, function(t) {
    sum(rel_pairs_complete$time_years <= t)
  }),
  proportion = sapply(time_windows, function(t) {
    sum(rel_pairs_complete$time_years <= t) / nrow(rel_pairs_complete)
  })
)

capture_analysis$excluded <- nrow(rel_pairs_complete) - capture_analysis$n_relapses

# Visualize Distribtuion
ggplot(rel_pairs_complete, aes(x = time_years)) +
  geom_histogram(binwidth = 1, fill = "steelblue", color = "black", alpha = 0.7) +
  geom_vline(xintercept = 14, color = "red", linetype = "dashed", linewidth = 1) +
  annotate("text", x = 14, y = Inf, label = "14 years", 
           vjust = 2, hjust = -0.1, color = "red") +
  labs(title = "Distribution of Time to Relapse",
       subtitle = paste0("Red line shows proposed 14-year cutoff (n = ", 
                         nrow(rel_pairs_complete), " patients)"),
       x = "Time to Relapse (years)",
       y = "Number of Patients") +
  theme_minimal()

# Choose 12 years as a time window for relapse to occur.
# Creating new outcome variable (relapse within 12 years)
  # Helper Dataset
rel_pairs_12y <- rel_pairs %>%
  filter(!is.na(relapse_year)) %>%  # Keep only those with known relapse year
  mutate(relapse_within_12y = ifelse(time_years <= 12, 1, 0)) %>%
  select(patid, relapse_within_12y)

df_patient <- df_patient %>%
  left_join(rel_pairs_12y, by = "patid") %>%
  mutate(
    outcome12 = case_when(
      outcome == 1 & relapse_within_12y == 1 ~ 1,  # Relapsed within 12 years
      TRUE ~ 0  # Everyone else (no relapse, or relapsed after 12 years, or missing relapse_year)
    )
  ) %>%
  select(-relapse_within_12y)

# ----------------------------- SPLITTING TRAIN-VAL-TEST DATA, NAIVE ANALYSIS -------------------------------- #
# Stratify the split on outcome12
# Stratify the split on categories; For each categorical variable, ensure at least 1 observation of each level goes to training

# Keep only complete cases (patients with no NAs)
df_complete <- df_patient[, c("outcome12", all_predictors)]
df_complete <- df_complete[complete.cases(df_complete), ] # dim = 4582   25, where 105 have relapsed

# Drop Empty Levels
for (var in c(nominal_vars, ordinal_vars)) {
  df_complete[[var]] <- droplevels(df_complete[[var]])
}

# Reserving observations for training
# Critical Variables to stratify on: mph, tt1, tt2, pt, pn. Need at least 1 observation per level in training

set.seed(42)
train_prop <- 0.70
val_prop   <- 0.15
test_prop  <- 0.15

df <- df_complete %>% mutate(.row_id = dplyr::row_number())
vars_to_reserve <- c("mph", "tt1", "tt2", "pt", "pn")
n_levels_to_reserve <- sum(sapply(vars_to_reserve, function(var) nlevels(df_complete[[var]]))) # 126

# helper: sample one row per non-NA level of a variable
sample_one_per_level <- function(dat, var) {
  v <- rlang::sym(var)
  dat %>%
    filter(!is.na(!!v)) %>%
    group_by(level = !!v) %>%
    slice_sample(n = 1) %>%
    ungroup() %>%
    select(.row_id)
}

# 1) Reserve ≤ one observation per level across mph/tt1/tt2 (dedup if same patient covers multiple)
reserved_ids <- vars_to_reserve %>%
  lapply(function(v) sample_one_per_level(df, v)) %>%
  bind_rows() %>%
  distinct(.row_id) %>%
  pull(.row_id)

reserved_df <- df %>% filter(.row_id %in% reserved_ids)
pool_df     <- df %>% filter(!.row_id %in% reserved_ids)

# 2) Stratified split on remaining pool (by outcome12)
trainval_prop <- train_prop + val_prop
split_1 <- initial_split(pool_df, prop = trainval_prop, strata = "outcome12")
pool_trainval <- training(split_1)
pool_test     <- testing(split_1)

p_train_within_trainval <- train_prop / (train_prop + val_prop)
split_2 <- initial_split(pool_trainval, prop = p_train_within_trainval, strata = "outcome12")
pool_train <- training(split_2)
pool_val   <- testing(split_2)

# 3) Add reserved rows into train (keep unique)
train_df <- bind_rows(pool_train, reserved_df) %>% distinct(.row_id, .keep_all = TRUE)
val_df   <- pool_val
test_df  <- pool_test



# Function to summarize split
summarize_split <- function(split_df, split_name, total_n) {
  n_total <- nrow(split_df)
  n_relapse <- sum(split_df$outcome12 == 1)
  n_no_relapse <- sum(split_df$outcome12 == 0)
  pct_total <- n_total / total_n * 100
  pct_relapse <- n_relapse / n_total * 100
  
  cat(sprintf("\n%s Set:\n", split_name))
  cat(sprintf("  Total: %d (%.1f%% of full dataset)\n", n_total, pct_total))
  cat(sprintf("  Outcome12 = 1: %d (%.1f%% of this set)\n", n_relapse, pct_relapse))
  cat(sprintf("  Outcome12 = 0: %d (%.1f%% of this set)\n", n_no_relapse, 100 - pct_relapse))
  cat(sprintf("  Imbalance ratio: 1:%.1f\n", n_no_relapse / n_relapse))
}

total_n <- nrow(df_complete)
summarize_split(train_df, "Train", total_n) # Imbalance ratio: 1:44.2
summarize_split(val_df, "Validation", total_n) # Imbalance ratio: 1:34.0
summarize_split(test_df, "Test", total_n) # Imbalance ratio: 1:46.6


sum(val_df$outcome12)

# ----------------------------- FIT NAIVE MODEL ON TRAINING DATA -------------------------------- #


formula_str <- paste("outcome12 ~", paste(all_predictors, collapse = " + "))
model_formula <- as.formula(formula_str)

# Training Model
naive_model <- glm(model_formula, 
                   data = train_df, 
                   family = binomial(link = "logit"))

coef_summary <- summary(naive_model)$coefficients

# Predictions
val_pred_probs <- predict(naive_model, 
                          newdata = val_df, 
                          type = "response")


# ----------------------------- MODEL METRICS -------------------------------- #

# Converting predicted probabilities to class predictions
threshold <- 0.5
val_pred_class <- ifelse(val_pred_probs > threshold, 1, 0)

# Confusion Matrix
val_conf_matrix <- table(Predicted = val_pred_class, 
                         Actual = val_df$outcome12)

TN <- val_conf_matrix[1, 1]  # True Negatives
FP <- val_conf_matrix[2, 1]  # False Positives
FN <- val_conf_matrix[1, 2]  # False Negatives
TP <- val_conf_matrix[2, 2]  # True Positives

# Calculate metrics
val_accuracy <- (TP + TN) / (TP + TN + FP + FN) # Accuracy = 0.9684211
val_sensitivity <- TP / (TP + FN)  # Recall, True Positive Rate = 0
val_specificity <- TN / (TN + FP)  # True Negative Rate = 0.996904
val_precision <- TP / (TP + FP)    # Positive Predictive Value = 0
val_f1 <- 2 * (val_precision * val_sensitivity) / (val_precision + val_sensitivity)

# ROC/AUC
plot(val_roc, 
     main = "Naive Logistic Regression: Validation ROC Curve",
     col = "steelblue", 
     lwd = 2,
     print.auc = TRUE,
     print.auc.x = 0.4,
     print.auc.y = 0.1)
abline(a = 0, b = 1, lty = 2, col = "gray50", lwd = 2)

