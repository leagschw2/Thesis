
###############################
#
# Purpose: Splitting the Data into Train, Val, Test + Random Forest Imputation
# Name: Lea Gschwenter
#
###############################

df <- df_patient %>% mutate(.row_id = dplyr::row_number())


##### -------------------------- SPLITTING DATA ------------------------------------ #####
## 1) Drop unused levels
nominal_vars <- c("cant","nat","civ","lat","topo","mph","tt1","tt2","lymph","ven",
                  "outcome12","her2rec","sfu","m_detec","cm",
                  "pathsize_was_missing","ven_was_missing","lymph_was_missing",
                  "pt_was_missing","pn_was_missing")
ordinal_vars <- c("pt","pn","stg_filled","grd")

for (var in intersect(c(nominal_vars, ordinal_vars), names(df))) {
  if (is.factor(df[[var]])) df[[var]] <- droplevels(df[[var]])
}

## 2) Reserve ≥1 observation per *non-NA* level for key variables into TRAIN
vars_to_reserve <- c("mph", "tt1", "tt2", "pt", "pn")

sample_one_per_level <- function(dat, var) {
  v <- sym(var)
  dat %>%
    filter(!is.na(!!v)) %>%
    group_by(level = !!v) %>%
    slice_sample(n = 1) %>%
    ungroup() %>%
    select(.row_id)
}

reserved_ids <- vars_to_reserve %>%
  lapply(\(v) sample_one_per_level(df, v)) %>%
  bind_rows() %>%
  distinct(.row_id) %>%
  pull(.row_id)

reserved_df <- df %>% filter(.row_id %in% reserved_ids)
pool_df     <- df %>% filter(!.row_id %in% reserved_ids)

## 3) Stratified split by outcome12 on the remaining pool
set.seed(42)
train_prop <- 0.70
val_prop   <- 0.15
test_prop  <- 0.15

trainval_prop <- train_prop + val_prop

# First: (train + val) vs test
split_1 <- initial_split(pool_df, prop = trainval_prop, strata = "outcome12")
pool_trainval <- training(split_1)
pool_test     <- testing(split_1)

# Then: train vs val within (train + val)
p_train_within_trainval <- train_prop / (train_prop + val_prop)
split_2 <- initial_split(pool_trainval, prop = p_train_within_trainval, strata = "outcome12")
pool_train <- training(split_2)
pool_val   <- testing(split_2)

## 4) Put the reserved rows into TRAIN (dedup by .row_id)
train_df <- bind_rows(pool_train, reserved_df) %>% distinct(.row_id, .keep_all = TRUE)
val_df   <- pool_val
test_df  <- pool_test

## 6) Summaries
summarize_split <- function(split_df, split_name, total_n) {
  n_total <- nrow(split_df)
  n_relapse <- sum(split_df$outcome12 == 1, na.rm = TRUE)
  n_no_relapse <- sum(split_df$outcome12 == 0, na.rm = TRUE)
  pct_total <- n_total / total_n * 100
  pct_relapse <- ifelse(n_total > 0, n_relapse / n_total * 100, NA_real_)
  
  cat(sprintf("\n%s Set:\n", split_name))
  cat(sprintf("  Total: %d (%.1f%% of full dataset)\n", n_total, pct_total))
  cat(sprintf("  Outcome12 = 1: %d (%.1f%% of this set)\n", n_relapse, pct_relapse))
  cat(sprintf("  Outcome12 = 0: %d (%.1f%% of this set)\n", n_no_relapse, 100 - pct_relapse))
  if (n_relapse > 0) cat(sprintf("  Imbalance ratio: 1:%.1f\n", n_no_relapse / n_relapse))
}

total_n <- nrow(df)
summarize_split(train_df, "Train", total_n) # Imbalance ratio: 1:42.4
summarize_split(val_df,   "Validation", total_n) # Imbalance ratio: 1:37.6
summarize_split(test_df,  "Test", total_n) # Imbalance ratio: 1:49.2

View(train_df)


###### ------------------------- MISSFOREST IMPUTATION -----------------------------######

library(magrittr)
library(missForest)

df_imputeRF <- train_df

# Replace NAs with "Unknown" Category for m_detec, civ, sfu, cm, tt2
df_imputeRF <- df_imputeRF %>%
  mutate(
    m_detec = if_else(is.na(m_detec), "Unknown", as.character(m_detec)),
    civ     = if_else(is.na(civ),     "Unknown", as.character(civ)),
    sfu     = if_else(is.na(sfu),     "Unknown", as.character(sfu)),
    cm      = if_else(is.na(cm),      "Unknown", as.character(cm)),
    tt2     = if_else(is.na(tt2),     "Unknown", as.character(tt2))
  )

# Missingness indicators 
df_imputeRF <- df_imputeRF %>%
  mutate(
    pathsize_was_missing = is.na(pathsize),
    ven_was_missing      = is.na(ven),
    lymph_was_missing    = is.na(lymph),
    pt_was_missing       = is.na(pt),
    pn_was_missing       = is.na(pn)
  )

# Variable Types
nominal_vars <- c(
  "cant","nat","civ","lat","topo","mph","tt1","tt2","lymph","ven","outcome12",
  "her2rec","sfu","m_detec","pathsize_was_missing","ven_was_missing",
  "lymph_was_missing","pt_was_missing","pn_was_missing","cm"
)
ordinal_vars <- c("pt","pn","stg_filled","grd")

numeric_vars <- c(
  "pathsize","time_dx_to_tx","time_days","time_years","follow_up_year",
  "follow_up_age","exit_year","exit_age","index_age","index_year",
  "birth_year","pr_pct","er_pct"
)

# 1. Converting Numeric Variables
for (v in intersect(numeric_vars, names(df_imputeRF))) {
  df_imputeRF[[v]] <- as.numeric(df_imputeRF[[v]])
}

# 2. Converting Nominal Variables
for (v in intersect(nominal_vars, names(df_imputeRF))) {
  df_imputeRF[[v]] <- factor(df_imputeRF[[v]])
}

# 3. Encode ordinals to integers for missForest
pt_levels  <- c("0","1","1a","1b","1c","1mi","1mic","2","3","4","4a","4b","4c","4d",
                "is","is_DCIS","is_LCIS","is_Paget")

pn_levels  <- c(
  "0", "0(i+)(sn)", "0i-", "0i+",   
  "1", "1a", "1b", "1bii", "1biii", "1biv", "1c", "1mi",
  "2", "2a", "2b",
  "3", "3a", "3b", "3c"
)

stg_levels <- c("I","IA","IB","II","IIA","IIB","III","IIIA","IIIB","IIIC","IV")

grd_levels <- c("1","2","3","4")

# List of the orders
ord_spec <- list(
  pt = pt_levels,
  pn = pn_levels, 
  stg_filled = stg_levels, 
  grd = grd_levels
)

# Apply ordering and encode numerically
for (v in intersect(ordinal_vars, names(df_imputeRF))) {
  df_imputeRF[[v]] <- factor(df_imputeRF[[v]], 
                           levels = ord_spec[[v]], 
                           ordered = TRUE)
  
  n_levels <- length(levels(df_imputeRF[[v]]))
  cat(sprintf("  %s: %d ordered levels\n", v, n_levels))
}

# Keep mappings for later to convert back
ordinal_mappings <- lapply(ordinal_vars, function(v) {
  if (v %in% names(df_imputeRF)) {
    list(
      levels = ord_spec[[v]],
      original_class = class(df_imputeRF[[v]])
    )
  }
})
names(ordinal_mappings) <- ordinal_vars

ord_map <- function(f) if (is.factor(f) && is.ordered(f)) as.integer(f) else f

for (v in intersect(ordinal_vars, names(df_imputeRF))) {
  df_imputeRF[[v]] <- ord_map(df_imputeRF[[v]])
}

View(df_imputeRF)
# Fitting missForest
exclude_vars <- c("outcome", "patid", "tumid", "index_year",
                  "relapse_age", "relapse_year", "exit_age",
                  "exit_year", "follow_up_year", "follow_up_age",
                  "time_days", "time_years","treatm_age", "icd",
                  "er_original", "pr_original", "er_status", 
                  "pr_status", ".row_id")

mf_data <- df_imputeRF[, setdiff(names(df_imputeRF), exclude_vars), drop = FALSE]

mf_fit <- missForest(
  xmis   = mf_data,
  maxiter = 10,
  ntree   = 300,
  variablewise = TRUE,   
  verbose = TRUE
)

ximp <- mf_fit$ximp # Imputed Dataset

mf_fit$OOBerror # per-variable normalized RMSE (numeric) and PFC (categorical)
# Lower = better; interpret roughly:
#   NRMSE < 0.1 excellent, 0.1–0.3 good, >0.5 poor
#   PFC  < 0.1 excellent, 0.1–0.3 moderate, >0.5 poor

# Decode Ordinal Variables
decode_ordinal_safe <- function(x, level_vec) {
  K  <- length(level_vec)
  xi <- suppressWarnings(as.numeric(x))
  xi <- round(xi)                  # make integer
  xi <- pmax(1, pmin(K, xi))       # clamp to [1, K]
  factor(xi, levels = 1:K, labels = level_vec, ordered = TRUE)
}

if ("pt" %in% names(ximp))         ximp$pt         <- decode_ordinal_safe(ximp$pt,         pt_levels)
if ("pn" %in% names(ximp))         ximp$pn         <- decode_ordinal_safe(ximp$pn,         pn_levels)
if ("stg_filled" %in% names(ximp)) ximp$stg_filled <- decode_ordinal_safe(ximp$stg_filled, stg_levels)
if ("grd" %in% names(ximp))        ximp$grd        <- decode_ordinal_safe(ximp$grd,        grd_levels)



########## ---------------------- CHECKING IMPUTATION --------------------------------- #############

# --- Visualize observed vs imputed vs all using ximp (MissForest output)
check_imputation <- function(var) {
  if (!var %in% names(ximp)) {
    cat("Variable not found in ximp:", var, "\n")
    return(NULL)
  }
  
  # Observed and imputed masks come from the original (pre-impute) train_df
  obs_mask <- !is.na(train_df[[var]])
  imp_mask <-  is.na(train_df[[var]])
  
  observed <- ximp[[var]][obs_mask]   # observed values (same as before imputation)
  imputed  <- ximp[[var]][imp_mask]   # values MissForest filled in
  all_vals <- ximp[[var]]             # full completed vector
  
  # ----- Numeric / Continuous -----
  if (is.numeric(all_vals)) {
    df_plot <- data.frame(
      value = c(observed, imputed, all_vals),
      group = rep(c("Observed", "Imputed", "All"),
                  times = c(length(observed), length(imputed), length(all_vals)))
    )
    
    ggplot(df_plot, aes(x = value, fill = group, color = group)) +
      geom_density(alpha = 0.3, na.rm = TRUE) +
      geom_vline(aes(xintercept = median(observed, na.rm = TRUE), color = "Observed"),
                 linetype = "dashed", linewidth = 0.7) +
      geom_vline(aes(xintercept = median(imputed, na.rm = TRUE), color = "Imputed"),
                 linetype = "dotted", linewidth = 0.7) +
      labs(
        title = paste("Distribution of", var),
        subtitle = "Observed (dashed) vs Imputed (dotted) vs All (filled)",
        x = var, y = "Density"
      ) +
      theme_minimal() +
      theme(legend.position = "bottom")
    
    # ----- Categorical / Ordinal -----
  } else {
    obs_tab <- prop.table(table(observed))
    imp_tab <- prop.table(table(imputed))
    all_tab <- prop.table(table(all_vals))
    
    df_plot <- bind_rows(
      data.frame(level = names(obs_tab), prop = as.numeric(obs_tab), group = "Observed"),
      data.frame(level = names(imp_tab), prop = as.numeric(imp_tab), group = "Imputed"),
      data.frame(level = names(all_tab), prop = as.numeric(all_tab), group = "All")
    )
    
    ggplot(df_plot, aes(x = level, y = prop, fill = group)) +
      geom_col(position = "dodge", na.rm = TRUE) +
      labs(
        title = paste("Distribution of", var),
        subtitle = "Observed vs Imputed vs All",
        x = var, y = "Proportion"
      ) +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "bottom")
  }
}

# Continuous variables
check_imputation("pathsize")
check_imputation("er_pct")
check_imputation("pr_pct")
check_imputation("time_dx_to_tx")

# Ordinal / categorical variables
check_imputation("pt")
check_imputation("pn")
check_imputation("grd")
check_imputation("lymph")
check_imputation("ven")
