# FITTING ALL THE EXPOSURE PROFILES 

## Script in progress to fit the 12 `Rubach_3.3.3` datasets

library(tidyverse)
library(morse)

# 1. Setup Global Variables
# Update this path to your actual profiles folder
profile_folder <- "/Users/anthnoy/Documents/GUTS-4-Tier-1/Rubach_RAWDATASETS/Exp_profiles/"
# Everything is gonna be in `Rubach_ALL_fits`, so this is the only script linked to that new folder
out_dir <- "Rubach_ALL_fits"

# Ensure the output directory exists before starting
if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# 2. Identify all profiles
all_profile_files <- list.files(profile_folder, pattern = "\\.rds$", full.names = TRUE)

# as trial
all_profile_files <- "/Users/anthnoy/Documents/GUTS-4-Tier-1/Rubach_RAWDATASETS/Exp_profiles/exp_twa_surv_Rubach_Asellus.rds"

# 3. Unleash Mac Cores for Stan
options(mc.cores = parallel::detectCores() - 1)

# 4. The Master Fitting Loop
results_list <- lapply(all_profile_files, function(file_path) {
  
  base_name <- tools::file_path_sans_ext(basename(file_path))
  is_dr_eligible <- grepl("mean|twa|exp_twa", base_name, ignore.case = TRUE)
  
  cat("\n======================================================\n")
  cat("Fitting Models for:", base_name, "\n")
  cat("DR Eligible:", is_dr_eligible, "\n")
  cat("======================================================\n")
  
  tryCatch({
    df_actual <- readRDS(file_path)
    DR_summary <- NULL 
    
    # --- A. DOSE-RESPONSE (DR) FIT ---
    if(is_dr_eligible) {
      cat("  -> Fitting Dose-Response (DR)...\n")
      fit.DR <- survFitTT(df_actual, lcx = c(10, 20, 50))
      
      # Extract parameters and LCx with clean labeling
      param_DR <- as.data.frame(fit.DR$estim.par) %>% mutate(parameter = rownames(.))
      lcx_DR <- as.data.frame(fit.DR$estim.LCx) %>% mutate(parameter = rownames(.))
      
      DR_summary <- bind_rows(param_DR, lcx_DR) %>%
        mutate(model = "DR", warnings = NA_character_)
      
      saveRDS(fit.DR, file = file.path(out_dir, paste0("fitDR_", base_name, ".rds")))
    }
    
    # --- B. GUTS-SD MODEL FIT ---
    cat("  -> Fitting GUTS-SD...\n")
    fit.SD <- survFit(df_actual, model_type = "SD", limit.sampling = FALSE)
    
    # Extract LCx
    lcxSD <- rbind(
      LCx(fit.SD, X = 10)$df_LCx, 
      LCx(fit.SD, X = 20)$df_LCx, 
      LCx(fit.SD, X = 50)$df_LCx) %>% 
      mutate(LCx_type = rep(c("LC10", "LC20", "LC50"), each = 3)) %>% 
      pivot_wider(names_from = quantile, values_from = LCx) %>% 
      select(parameter = LCx_type, median, Q2.5 = `quantile 2.5%`, Q97.5 = `quantile 97.5%`)
    
    # Extract Parameters (kd, z, kk, hb) - FIX: Explicitly name the column
    paramSD <- as.data.frame(fit.SD$estim.par) %>% 
      mutate(parameter = rownames(.)) %>%
      select(parameter, median, Q2.5, Q97.5)
    
    warn_SD <- if(length(fit.SD$warnings$id) == 0) NA_character_ else paste(fit.SD$warnings$id, collapse = ", ")
    SD_summary <- bind_rows(lcxSD, paramSD) %>% mutate(model = "GUTS-SD", warnings = warn_SD)
    
    saveRDS(fit.SD, file = file.path(out_dir, paste0("fitSD_", base_name, ".rds")))
    
    # --- C. GUTS-IT MODEL FIT ---
    cat("  -> Fitting GUTS-IT...\n")
    fit.IT <- survFit(df_actual, model_type = "IT", limit.sampling = FALSE)
    
    # Extract LCx
    lcxIT <- rbind(
      LCx(fit.IT, X = 10)$df_LCx, 
      LCx(fit.IT, X = 20)$df_LCx, 
      LCx(fit.IT, X = 50)$df_LCx) %>% 
      mutate(LCx_type = rep(c("LC10", "LC20", "LC50"), each = 3)) %>% 
      pivot_wider(names_from = quantile, values_from = LCx) %>% 
      select(parameter = LCx_type, median, Q2.5 = `quantile 2.5%`, Q97.5 = `quantile 97.5%`)
    
    # Extract Parameters (kd, alpha, beta, hb) - FIX: Explicitly name the column
    paramIT <- as.data.frame(fit.IT$estim.par) %>% 
      mutate(parameter = rownames(.)) %>%
      select(parameter, median, Q2.5, Q97.5)
    
    warn_IT <- if(length(fit.IT$warnings$id) == 0) NA_character_ else paste(fit.IT$warnings$id, collapse = ", ")
    IT_summary <- bind_rows(lcxIT, paramIT) %>% mutate(model = "GUTS-IT", warnings = warn_IT)
    
    saveRDS(fit.IT, file = file.path(out_dir, paste0("fitIT_", base_name, ".rds")))
    
    # --- D. SAVE SUMMARY FOR THIS PROFILE ---
    combined_summary <- bind_rows(DR_summary, SD_summary, IT_summary) %>%
      mutate(profile_name = base_name)
    
    saveRDS(combined_summary, file = file.path(out_dir, paste0("summary_", base_name, ".rds")))
    
    # Return it to the list for the final master table
    return(combined_summary)
    
  }, error = function(e) {
    cat("\n[!] FIT FAILED FOR", base_name, ":", e$message, "\n")
    return(NULL)
  })
})

# 5. Final Master Consolidation
final_master_table <- bind_rows(results_list)
saveRDS(final_master_table, file.path(out_dir, "MASTER_PARAMETERS_CONSOLIDATED.rds"))

cat("\n MASTER FITTING COMPLETED! All results saved in:", out_dir, "\n")

# Up to here everything is saved in `Rubach_ALL_fits`, so this is the only script linked to that new folder
# however so far it has been tried only with Asellus.

# HERE I HAVE THE PROBLEM, THE SUMMARY DATASET IS NOT RECOGNISING THE NAME OF EACH PARAMETER
View(readRDS( "/Users/anthnoy/Documents/GUTS-4-Tier-1/Rubach_ALL_fits/summary_exp_twa_surv_Rubach_Asellus.rds"))
View(readRDS( "/Users/anthnoy/Documents/GUTS-4-Tier-1/Rubach_ALL_fits/fitSD_exp_twa_surv_Rubach_Asellus.rds"))
View(readRDS( "/Users/anthnoy/Documents/GUTS-4-Tier-1/Rubach_ALL_fits/MASTER_PARAMETERS_CONSOLIDATED.rds"))

file.choose()
