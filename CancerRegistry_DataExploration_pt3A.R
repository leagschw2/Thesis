
###############################
#
# Purpose: Data Exploration pt.3!
# Name: Lea Gschwenter
#
###############################

# Split by patient
by_pat <- split(df_post2010, df_post2010$patid)

# For each patient: keep earliest tumor + collapse relapse
patient_level <- lapply(by_pat, function(d) {
  # earliest tumor (min age_i)
  first_tumor <- d[which.min(d$age_i), ]
  
  # collapse relapse: 1 if any tumor relapsed
  first_tumor$relapse <- as.integer(any(d$relapse == 1, na.rm = TRUE))
  
  return(first_tumor)
})

# Combine back
df_patient <- do.call(rbind, patient_level)
rownames(df_patient) <- NULL

table(df_patient$relapse) # 326

# 1) Rename
names(df_patient)[names(df_patient) == "age_i"]         <- "index_age"
names(df_patient)[names(df_patient) == "yyi"]           <- "index_year"
names(df_patient)[names(df_patient) == "age_relapse"]   <- "relapse_age"
names(df_patient)[names(df_patient) == "relapse"]       <- "outcome"
names(df_patient)[names(df_patient) == "age_f"]         <- "follow_up_age"   # absolute age at last FU
names(df_patient)[names(df_patient) == "yyf"]           <- "follow_up_year"
names(df_patient)[names(df_patient) == "yyb"]           <- "birth_year"
names(df_patient)[names(df_patient) == "age_t"]           <- "treatm_age"


## 2) Exit age
df_patient$exit_age <- ifelse(df_patient$outcome == 1 & !is.na(df_patient$relapse_age),
                              df_patient$relapse_age,
                              df_patient$follow_up_age)

## Exit year
df_patient$exit_year <- ifelse(df_patient$outcome == 1 & !is.na(df_patient$relapse_year),
                               df_patient$relapse_year,
                               df_patient$follow_up_year)

## 3) Time-to-event
df_patient$time_days  <- df_patient$exit_age - df_patient$index_age
df_patient$time_years  <- df_patient$exit_year - df_patient$index_year


# Create Dataframe
desired_order <- c(
  "patid","tumid","outcome", "birth_year","index_age","index_year",
  "relapse_age","relapse_year","exit_age","exit_year",
  "follow_up_age","follow_up_year","time_days", "time_years",
  "treatm_age", "time_dx_to_tx"
)

df_patient <- df_patient[, c(desired_order, setdiff(names(df_patient), desired_order))]


# NAs per variable
na_summary <- data.frame(
  variable = names(df_patient),
  pct_missing = round(sapply(df_patient, function(x) mean(is.na(x)) * 100), 2)
)

na_summary <- na_summary[order(-na_summary$pct_missing), ]

head(na_summary, 25)


# _______________________ Filling in Stage Manually ____________________ #


df_patient <- df_patient %>%
  mutate(
    # --- normalize pt (pathological T) ---
    pt_l = tolower(pt) %>% str_replace("^pt", "") %>% str_replace("^t", ""),
    t_grp = case_when(
      pt_l %in% c("1a","1b","1c") ~ pt_l,
      pt_l %in% c("2a","2b")      ~ pt_l,
      pt_l == "3"                 ~ "3",
      pt_l %in% c("4","4a","4b","4c","4d") ~ "4",
      TRUE ~ NA_character_
    ),
    
    # --- normalize pn (pathological N) ---
    pn_l = tolower(pn) %>% str_replace("^pn", "") %>% str_replace("^n", ""),
    n_grp = case_when(
      pn_l %in% c("0","0i-","0i+","0(i+)(sn)")      ~ "0",
      pn_l %in% c("1","1a","1b","1c","1mi")         ~ "1",
      pn_l == "2a"                                   ~ "2a",
      pn_l == "2b"                                   ~ "2b",
      pn_l %in% c("3","3a","3b","3c")                ~ "3",
      TRUE ~ NA_character_
    ),
    
    
    # --- derive stage per your rules (AJCC labels) ---
    stg_derived = case_when(
      !is.na(t_grp) & !is.na(n_grp) & is.na(stg) ~ case_when(
        # T1a/b/c
        t_grp %in% c("1a","1b","1c") & n_grp == "0"  ~ "IA",
        t_grp %in% c("1a","1b","1c") & n_grp == "1"  ~ "IIA",
        t_grp %in% c("1a","1b","1c") & n_grp == "2a" ~ "IIB",
        t_grp %in% c("1a","1b","1c") & n_grp == "2b" ~ "IIIA",
        t_grp %in% c("1a","1b","1c") & n_grp == "3"  ~ "IIIB",
        
        # T2a/b
        t_grp == "2a" & n_grp == "0"                 ~ "IB",
        t_grp == "2b" & n_grp == "0"                 ~ "IIA",
        t_grp %in% c("2a","2b") & n_grp == "1"       ~ "IIIB",
        t_grp %in% c("2a","2b") & n_grp == "2a"      ~ "IIIA",
        t_grp %in% c("2a","2b") & n_grp == "2b"      ~ "IIIB",
        t_grp %in% c("2a","2b") & n_grp == "3"       ~ "IIIB",
        
        # T3
        t_grp == "3"  & n_grp == "0"                 ~ "IIB",
        t_grp == "3"  & n_grp == "1"                 ~ "IIIA",
        t_grp == "3"  & n_grp == "2a"                ~ "IIIA",
        t_grp == "3"  & n_grp == "2b"                ~ "IIIB",
        t_grp == "3"  & n_grp == "3"                 ~ "IIIC",
        
        # T4
        t_grp == "4"  & n_grp %in% c("0","1")        ~ "IIIA",
        t_grp == "4"  & n_grp == "2a"                ~ "IIIB",
        t_grp == "4"  & n_grp == "2b"                ~ "IIIB",
        t_grp == "4"  & n_grp == "3"                 ~ "IIIC",
        
        TRUE ~ NA_character_
      ),
      TRUE ~ NA_character_
    ),
    
    # prefer existing stage; otherwise use derived
    stg_filled = coalesce(stg, stg_derived)
  )

# How many did we fill?
sum(is.na(df_patient$stg) & !is.na(df_patient$stg_filled))
table(Original = is.na(df_patient$stg), Filled = is.na(df_patient$stg_filled))


sum(is.na(df_patient$stg)) # Originally 5877 NAs
sum(!is.na(df_patient$stg_derived)) # 2950 were NAs were filled
sum(is.na(df_patient$stg_filled)) # after filling from T/N, 2,927 rows are still missing


## Dropping Redundant Variables ##

drop_vars <- c("stg_derived", "n_grp", "pt_l","t_grp","pn_l","icd10_2","mp_ind","stg", 
               "beh", "bd", "dcn", "sex", "followup_age","followup_years", "cancer_grp2",
               "na_count", "na_pct", "period", "ICD_group", "ICD10_group", "cancer_group")
keep <- setdiff(names(df_patient), drop_vars)
df_patient <- df_patient[ , keep, drop = FALSE]
