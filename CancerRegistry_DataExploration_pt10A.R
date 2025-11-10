
###############################
#
# Purpose: Running MICE Imputation
# Name: Lea Gschwenter
#
###############################


# ----------------------- MICE IMPUTATION  ----------------------- #

# Number of Imputed Datasets: 5
# Maximum iterations: 20

# Reproducibility + Time to run MICE
set.seed(123)
start_time <- Sys.time()


methods["pt"] <- "cart"
methods["pn"] <- "cart"
methods["pathsize"] <- "cart"

# Run MICE
imp <- mice(
  data = df_for_mice,
  m = 5,                          # 5 imputed datasets
  method = methods,               # Specified Methods
  predictorMatrix = pred_matrix,  # Predictor matrix
  maxit = 20,                     # 20 iterations
  seed = 123,                     # Reproducibility
  printFlag = TRUE                # Progress Printed
)

# Record end time
end_time <- Sys.time()
time_taken <- difftime(end_time, start_time, units = "mins")


## Checking Convergence ##
plot(imp, main = "MICE Convergence Diagnostic")



# ----------------------- QUALITY OF IMPUTATION  ----------------------- #

stripplot(imp)
bwplot(imp)
densityplot(imp)


vars_to_check <- c("pathsize", "pt", "pn", "lymph", "ven")

for (var in vars_to_check) {
  
  if (!(var %in% names(df_for_mice))) next
  
  # Prepare data
  observed <- df_for_mice[[var]][!is.na(df_for_mice[[var]])]
  
  # Get imputed from all 5 datasets
  imputed_list <- list()
  for (i in 1:5) {
    imp_data <- complete(imp, i)
    imputed_list[[i]] <- imp_data[[var]][is.na(df_for_mice[[var]])]
  }
  
  # For continuous/ordinal
  if (is.numeric(df_for_mice[[var]]) || is.ordered(df_for_mice[[var]])) {
    
    # Convert to numeric if ordered
    if (is.ordered(df_for_mice[[var]])) {
      observed_num <- as.numeric(observed)
      imputed_dfs <- lapply(1:5, function(i) {
        data.frame(
          value = as.numeric(imputed_list[[i]]),
          dataset = paste0("Imputed ", i),
          type = "Imputed"
        )
      })
    } else {
      observed_num <- observed
      imputed_dfs <- lapply(1:5, function(i) {
        data.frame(
          value = imputed_list[[i]],
          dataset = paste0("Imputed ", i),
          type = "Imputed"
        )
      })
    }
    
    # Combine data
    plot_data <- rbind(
      data.frame(value = observed_num, dataset = "Observed", type = "Observed"),
      do.call(rbind, imputed_dfs)
    )
    
    # Density plot
    p1 <- ggplot(plot_data, aes(x = value, color = dataset, linetype = type)) +
      geom_density(linewidth = 1) +
      scale_color_manual(values = c("Observed" = "black", 
                                    "Imputed 1" = "#E41A1C",
                                    "Imputed 2" = "#377EB8",
                                    "Imputed 3" = "#4DAF4A",
                                    "Imputed 4" = "#984EA3",
                                    "Imputed 5" = "#FF7F00")) +
      scale_linetype_manual(values = c("Observed" = "solid", "Imputed" = "dashed")) +
      labs(title = paste(var, "- Density Comparison"),
           subtitle = "Observed (black solid) vs Imputed (colored dashed)",
           x = var, y = "Density") +
      theme_minimal() +
      theme(legend.position = "bottom")
    
    # Box plot
    p2 <- ggplot(plot_data, aes(x = dataset, y = value, fill = type)) +
      geom_boxplot() +
      scale_fill_manual(values = c("Observed" = "gray70", "Imputed" = "steelblue")) +
      labs(title = paste(var, "- Box Plot Comparison"),
           x = "", y = var) +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "bottom")
    
    # Combine plots
    grid.arrange(p1, p2, ncol = 2,
                 top = textGrob(paste("\n", var, "Distribution Check\n"),
                                gp = gpar(fontsize = 16, fontface = "bold")))
  }
  
  # For categorical
  if (is.factor(df_for_mice[[var]]) && !is.ordered(df_for_mice[[var]])) {
    
    # Prepare data
    obs_df <- data.frame(
      level = names(table(observed)),
      proportion = as.vector(prop.table(table(observed))),
      dataset = "Observed",
      type = "Observed"
    )
    
    imp_dfs <- lapply(1:5, function(i) {
      tab <- table(imputed_list[[i]])
      data.frame(
        level = names(tab),
        proportion = as.vector(prop.table(tab)),
        dataset = paste0("Imputed ", i),
        type = "Imputed"
      )
    })
    
    plot_data <- rbind(obs_df, do.call(rbind, imp_dfs))
    
    # Bar plot
    p <- ggplot(plot_data, aes(x = level, y = proportion, fill = dataset)) +
      geom_bar(stat = "identity", position = "dodge") +
      scale_fill_manual(values = c("Observed" = "black",
                                   "Imputed 1" = "yellow",
                                   "Imputed 2" = "blue",
                                   "Imputed 3" = "green",
                                   "Imputed 4" = "red",
                                   "Imputed 5" = "purple")) +
      labs(title = paste(var, "- Distribution Comparison"),
           subtitle = "Observed vs Imputed Proportions",
           x = var, y = "Proportion") +
      theme_minimal() +
      theme(legend.position = "bottom",
            axis.text.x = element_text(angle = 45, hjust = 1))
    
    print(p)
  }
}




for (var in vars_to_check) {
  
  if (!(var %in% names(df_for_mice))) next
  
  # Check if ordinal
  if (is.ordered(df_for_mice[[var]])) {
    
    cat(sprintf("\n--- Creating bar plot for ordinal variable: %s ---\n", var))
    
    # Prepare data
    observed <- df_for_mice[[var]][!is.na(df_for_mice[[var]])]
    
    imputed_list <- list()
    for (i in 1:5) {
      imp_data <- complete(imp, i)
      imputed_list[[i]] <- imp_data[[var]][is.na(df_for_mice[[var]])]
    }
    
    # Create data frame
    obs_df <- data.frame(
      level = observed,
      dataset = "Observed",
      type = "Observed"
    )
    
    imp_dfs <- lapply(1:5, function(i) {
      data.frame(
        level = imputed_list[[i]],
        dataset = paste0("Imputed ", i),
        type = "Imputed"
      )
    })
    
    plot_data <- rbind(obs_df, do.call(rbind, imp_dfs))
    
    # Bar plot (counts)
    p1 <- ggplot(plot_data, aes(x = level, fill = dataset)) +
      geom_bar(position = "dodge", alpha = 0.7) +
      scale_fill_manual(values = c("Observed" = "black",
                                   "Imputed 1" = "#E41A1C",
                                   "Imputed 2" = "#377EB8",
                                   "Imputed 3" = "#4DAF4A",
                                   "Imputed 4" = "#984EA3",
                                   "Imputed 5" = "#FF7F00")) +
      labs(title = paste(var, "- Count Comparison"),
           x = var, y = "Count") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "bottom")
    
    # Proportion plot (better for comparison)
    plot_data_prop <- plot_data %>%
      group_by(dataset, level) %>%
      summarise(n = n(), .groups = "drop") %>%
      group_by(dataset) %>%
      mutate(proportion = n / sum(n))
    
    p2 <- ggplot(plot_data_prop, aes(x = level, y = proportion, 
                                     color = dataset, group = dataset)) +
      geom_line(linewidth = 1) +
      geom_point(size = 2) +
      scale_color_manual(values = c("Observed" = "black",
                                    "Imputed 1" = "#E41A1C",
                                    "Imputed 2" = "#377EB8",
                                    "Imputed 3" = "#4DAF4A",
                                    "Imputed 4" = "#984EA3",
                                    "Imputed 5" = "#FF7F00")) +
      labs(title = paste(var, "- Proportion Comparison"),
           x = var, y = "Proportion") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "bottom")
    
    # Combine
    grid.arrange(p1, p2, ncol = 2,
                 top = textGrob(paste("\n", var, "Distribution (Ordinal)\n"),
                                gp = gpar(fontsize = 16, fontface = "bold")))
  }
  
  # For truly continuous variables, keep density plots
  if (is.numeric(df_for_mice[[var]]) && !is.ordered(df_for_mice[[var]])) {
    # ... existing density plot code ...
  }
}



# Are missing pathsize cases associated with long treatment times?
df_check <- df_for_mice %>%
  mutate(pathsize_missing = is.na(pathsize))

# Compare time_dx_to_tx
df_check %>%
  group_by(pathsize_missing) %>%
  summarise(
    mean_time = mean(time_dx_to_tx, na.rm = TRUE),
    median_time = median(time_dx_to_tx, na.rm = TRUE)
  )




densityplot(imp, ~ pathsize + er_pct + pr_pct + time_dx_to_tx)
stripplot(imp, pathsize + er_pct + pr_pct ~ .imp, pch = 20, cex = 1.2)



check_categorical <- function(imp_obj, var_name) {
  
  if (!(var_name %in% names(imp_obj$imp)) || length(imp_obj$imp[[var_name]]) == 0) {
    cat("No imputations for", var_name, "\n")
    return(NULL)
  }
  
  # Get observed data
  obs_data <- imp_obj$data[[var_name]][!is.na(imp_obj$data[[var_name]])]
  obs_table <- table(obs_data) / length(obs_data)
  
  # Get imputed data from all m datasets
  imp_data <- do.call(c, lapply(1:imp_obj$m, function(i) {
    imp_obj$imp[[var_name]][, i]
  }))
  imp_table <- table(imp_data) / length(imp_data)
  
  # Combine for comparison
  comparison <- data.frame(
    Category = names(obs_table),
    Observed = as.numeric(obs_table),
    Imputed = as.numeric(imp_table[names(obs_table)])
  )
  
  print(comparison)
  
  # Visual comparison
  comparison_long <- tidyr::pivot_longer(comparison, 
                                         cols = c(Observed, Imputed),
                                         names_to = "Type",
                                         values_to = "Proportion")
  
  p <- ggplot(comparison_long, aes(x = Category, y = Proportion, fill = Type)) +
    geom_bar(stat = "identity", position = "dodge") +
    theme_minimal() +
    labs(title = paste("Distribution Comparison:", var_name),
         x = var_name, y = "Proportion") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  print(p)
  return(comparison)
}

# Check categorical variables
check_categorical(imp, "pt")
check_categorical(imp, "pn")
check_categorical(imp, "grd")
check_categorical(imp, "tt1")
check_categorical(imp, "her2rec")
check_categorical(imp, "lymph")
check_categorical(imp, "ven")





completed_data_list <- lapply(1:5, function(i) complete(imp, i))

# Check ranges for continuous variables
check_ranges <- function(completed_list, var_name) {
  cat("\n=== Range Check for", var_name, "===\n")
  
  for (i in seq_along(completed_list)) {
    data_i <- completed_list[[i]]
    cat("Dataset", i, ":\n")
    cat("  Min:", min(data_i[[var_name]], na.rm = TRUE), "\n")
    cat("  Max:", max(data_i[[var_name]], na.rm = TRUE), "\n")
    cat("  Mean:", mean(data_i[[var_name]], na.rm = TRUE), "\n")
    cat("  Median:", median(data_i[[var_name]], na.rm = TRUE), "\n")
  }
}

check_ranges(completed_data_list, "pathsize")
check_ranges(completed_data_list, "er_pct")
check_ranges(completed_data_list, "pr_pct")
check_ranges(completed_data_list, "time_dx_to_tx")

# Check for impossible values
check_impossible <- function(completed_list) {
  issues <- list()
  
  for (i in seq_along(completed_list)) {
    data_i <- completed_list[[i]]
    
    # Check er_pct and pr_pct are between 0-100
    if (any(data_i$er_pct < 0 | data_i$er_pct > 100, na.rm = TRUE)) {
      issues[[paste0("Dataset_", i, "_er_pct")]] <- "Values outside 0-100 range"
    }
    if (any(data_i$pr_pct < 0 | data_i$pr_pct > 100, na.rm = TRUE)) {
      issues[[paste0("Dataset_", i, "_pr_pct")]] <- "Values outside 0-100 range"
    }
    
    # Check pathsize is positive
    if (any(data_i$pathsize < 0, na.rm = TRUE)) {
      issues[[paste0("Dataset_", i, "_pathsize")]] <- "Negative values found"
    }
    
    # Check time_dx_to_tx is non-negative
    if (any(data_i$time_dx_to_tx < 0, na.rm = TRUE)) {
      issues[[paste0("Dataset_", i, "_time_dx_to_tx")]] <- "Negative values found"
    }
  }
  
  if (length(issues) == 0) {
    cat("\n No impossible values detected!\n")
  } else {
    cat("\n✗ Issues found:\n")
    print(issues)
  }
  
  return(issues)
}

impossible_values <- check_impossible(completed_data_list)




