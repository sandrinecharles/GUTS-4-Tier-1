library(morse)
library(tidyverse)

# 1. ANAX `.rds` calling ------------------------------------------------

# Standard way to load the file
readRDS("Rubach_RAWDATASETS/Exp_profiles/mean_surv_Rubach_ANAX.rds") -> mean_surv_ANAX
readRDS("Rubach_RAWDATASETS/Exp_profiles/twa_surv_Rubach_ANAX.rds") -> twa_surv_ANAX
readRDS("Rubach_RAWDATASETS/Exp_profiles/exp_twa_surv_Rubach_ANAX.rds") -> exp_twa_surv_ANAX
readRDS("Rubach_RAWDATASETS/Exp_profiles/time_var_res_surv_Rubach_ANAX.rds") -> time_var_res_surv_ANAX
readRDS("Rubach_RAWDATASETS/Exp_profiles/time_var_last_surv_Rubach_ANAX.rds") -> time_var_last_surv_ANAX
readRDS("Rubach_RAWDATASETS/Exp_profiles/time_var_next_surv_Rubach_ANAX.rds") -> time_var_next_surv_ANAX

list_surv_df_DR <- list(
  mean          = mean_surv_ANAX,
  twa           = twa_surv_ANAX,
  exp_twa       = exp_twa_surv_ANAX)

list_surv_df_GUTS <- list(
  mean          = mean_surv_ANAX,
  twa           = twa_surv_ANAX,
  exp_twa       = exp_twa_surv_ANAX,
  time_var_res  = time_var_res_surv_ANAX,
  time_var_last = time_var_last_surv_ANAX,
  time_var_next = time_var_next_surv_ANAX)


# 2. Fitting DR - model ---------------------------------------------------

# Directory generation
if(!dir.exists("Rubach_anax_fit")) dir.create("Rubach_anax_fit")

results_DR_list <- lapply(names(list_surv_df_DR), function(nm) {
  
  # Use tryCatch to debug specific failures
  tryCatch({
    cat("Processing:", nm, "...\n")
    
    df_actual <- list_surv_df_DR[[nm]]
    
    # Run the model
    model_fit <- survFitTT(df_actual, lcx = c(10, 20, 50))
    
    # Extract parameters
    param <- as.data.frame(model_fit$estim.par)
    param$parameter <- rownames(param) 
    
    # Extract LCx
    lcx <- as.data.frame(model_fit$estim.LCx)
    lcx$parameter <- rownames(lcx)
    
    # Bind both (Fixed: Using 'param' instead of 'pars')
    estimates <- dplyr::bind_rows(param, lcx) %>%
      dplyr::mutate(exposure_summary = nm) %>%
      dplyr::select(exposure_summary, parameter, everything())
    
    # Define file path using full path to avoid confusion
    full_path <- file.path(getwd(), "Rubach_anax_fit", paste0("fitDR_", nm, ".rds"))
    
    # Save the file
    saveRDS(estimates, file = full_path)
    cat("Verified Save Path:", full_path, "\n")
    
    return(estimates)
    
  }, error = function(e) {
    cat("ERROR in dataset", nm, ":", e$message, "\n")
    return(NULL)
  })
})

# Final merge
results_dr_anax <- dplyr::bind_rows(results_DR_list)
rownames(results_dr_anax) <- NULL

results_dr_anax <- results_dr_anax %>% 
  arrange(parameter)

# Save the compiled DR parameters
saveRDS(results_dr_anax, "Rubach_anax_fit/all_DR_parameters_ANAX.rds")


# 3. GUTS IT AND SD -------------------------------------------------------

# Unleash Mac cores for parallel processing
options(mc.cores = parallel::detectCores() - 1)

# Loop through the 6 exposure profiles
results_GUTS_list <- lapply(names(list_surv_df_GUTS), function(nm) {
  cat("\n==========================================\n")
  cat("Processing GUTS models for profile:", nm, "\n")
  cat("==========================================\n")
  
  df_actual <- list_surv_df_GUTS[[nm]]
  
  # GUTS-SD MODEL
  cat(" Fitting GUTS-SD...\n")
  fit.SD <- survFit(df_actual, model_type = "SD", limit.sampling = FALSE)
  
  # Format LCx SD
  lcxSD <- rbind(
    LCx(fit.SD, X = 10)$df_LCx, 
    LCx(fit.SD, X = 20)$df_LCx,
    LCx(fit.SD, X = 50)$df_LCx) %>% 
    mutate(LCx_type = rep(c("LC10", "LC20", "LC50"), each = 3)) %>% 
    pivot_wider(names_from = quantile, values_from = LCx) %>% 
    # to paste them to the parameters format
    mutate(
      parameters = LCx_type,
      Q2.5 = `quantile 2.5%`,
      Q97.5 = `quantile 97.5%`) %>% 
    select(parameters, median, Q2.5, Q97.5)
  
  # Format Parameters SD (Converting rownames to a column)
  paramSD <- as.data.frame(fit.SD$estim.par) %>%
    # to avoid internal conflict to the "parameters" colum from `morse`
    mutate(param_name = rownames(.)) %>% 
    select(parameters = param_name, median, Q2.5, Q97.5)
  # Combine SD and check warnings
  warn_SD <- if(length(fit.SD$warnings$id) == 0) NA_character_ else paste(fit.SD$warnings$id, collapse = ", ")
  
  SD_param <- bind_rows(lcxSD, paramSD) %>% 
    mutate(exposure_profile = nm, model = "GUTS-SD", warnings = warn_SD)
  
  # GUTS-IT MODEL
  cat(" Fitting GUTS-IT...\n")
  fit.IT <- survFit(df_actual, model_type = "IT", limit.sampling = FALSE)
  
  # Format LCx IT
  lcxIT <- rbind(
    LCx(fit.IT, X = 10)$df_LCx, 
    LCx(fit.IT, X = 20)$df_LCx,
    LCx(fit.IT, X = 50)$df_LCx) %>% 
    mutate(LCx_type = rep(c("LC10", "LC20", "LC50"), each = 3)) %>% 
    pivot_wider(names_from = quantile, values_from = LCx) %>% 
    mutate(
      parameters = LCx_type,
      Q2.5 = `quantile 2.5%`,
      Q97.5 = `quantile 97.5%`) %>% 
    select(parameters, median, Q2.5, Q97.5)
  
  # Format Parameters IT (Converting rownames to a column)
  paramIT <- as.data.frame(fit.IT$estim.par) %>% 
    # to avoid internal conflict to the "parameters" colum from `morse`
    mutate(param_name = rownames(.)) %>%
    select(parameters = param_name, median, Q2.5, Q97.5)
  
  # Combine IT and check warnings
  warn_IT <- if(length(fit.IT$warnings$id) == 0) NA_character_ else paste(fit.IT$warnings$id, collapse = ", ")
  
  IT_param <- bind_rows(lcxIT, paramIT) %>% 
    mutate(exposure_profile = nm, model = "GUTS-IT", warnings = warn_IT)
  
  # EXPORTING & SAVING
  # Save the fit objects so we can easily plot them later without re-running!
  saveRDS(fit.SD, file = paste0("Rubach_anax_fit/fitSD_", nm, ".rds"))
  saveRDS(fit.IT, file = paste0("Rubach_anax_fit/fitIT_", nm, ".rds"))
  
  # Return combined parameters for this specific profile
  return(bind_rows(SD_param, IT_param))
})

# 4. Bind all the list results into one beautiful master table
all_GUTS_anax_results <- bind_rows(results_GUTS_list) %>% 
  select(exposure_profile, model, parameters, median, Q2.5, Q97.5, warnings)

# Save the final consolidated parameter table
saveRDS(all_GUTS_anax_results, "Rubach_anax_fit/all_GUTS_parameters_ANAX.rds")

cat("All ANAX models successfully fitted and saved!\n")
