# Libraries -----
library(tidyverse)
library(readxl)
library(morse)
library(gridExtra)
library(scales)
library(patchwork)
library(paletteer)

RUN_FITS <- TRUE

# Updated DR Fitting Logic
all_profiles_GUTS <- c(#"mean",
                       "exp_twa"
                       #, "time_var"
                       ) # --- AJFE
species_list <- c("SPE49", "SPE50", "SPE51", "SPE52",
                  "SPE53", "SPE54", "SPE55", "SPE56",
                  "SPE57", "SPE58") # --- AJFE

# CORE DETECTION -- WINDOWS
library(parallel)
## Detecting based on
## logical = TRUE count threads (hyperthreading), logical = FALSE count physical cores
total_cores <- detectCores(logical = TRUE)
## In case NAs in core detection
if (is.na(total_cores)) {
  total_cores <- 1
}

# Define the amount to use, leaving 2 for the other tasks
cores_to_use <- max(1, total_cores - 2)

message(paste("System detected", total_cores, "cores. Allocating", cores_to_use, "for modeling."))

## Fitting process
if(RUN_FITS){
  # Create directories 
  dir.create("Dalhoff_ALL_fits/fitSD", 
             recursive = TRUE, showWarnings = FALSE)
  dir.create("Dalhoff_ALL_fits/fitIT", 
             recursive = TRUE, showWarnings = FALSE)
  
  for(spec in species_list){
    for(prof in all_profiles_GUTS){
      
      file_path <- paste0("Dalhoff_RAWDATASETS/3_Exp_profiles/", 
                          prof, "_surv_Dalhoff_", spec, ".rds")
      if(!file.exists(file_path)) next
      
      # Load data
      ## Here there is no need to cut data bcs GUTS uses the 7 days of information
      ## to get the parameters
      tmp_data <- readRDS(file_path)
      df_surv <- survData(tmp_data)
      
      # Fitting GUTS-RED-SD 
      fit.SD <- survFit(df_surv, 
                        model_type = "SD", 
                        limit.sampling = FALSE)
      fit.SD$SPE <- spec
      fit.SD$profile <- prof
      save(fit.SD, 
           file = paste0("Dalhoff_ALL_fits/fitSD/fitSD-", 
                         spec, "-", prof, ".RDATA"))
      
      # Fitting GUTS-RED-IT 
      fit.IT <- survFit(df_surv, 
                        model_type = "IT", limit.sampling = FALSE)
      fit.IT$SPE <- spec
      fit.IT$profile <- prof
      save(fit.IT, 
           file = paste0("Dalhoff_ALL_fits/fitIT/fitIT-", 
                         spec, "-", prof, ".RDATA"))
      
      # Clean up memory
      rm(tmp_data, df_surv, fit.SD, fit.IT)
    }
  }
}


## Inclusion of warnings and lcxs compilation
if(RUN_FITS){
  # Initialize lists for harvesting
  results_SD <- list(); warnings_SD <- list()
  results_IT <- list(); warnings_IT <- list()
  
  for(spec in species_list){
    for(prof in all_profiles_GUTS){
      
      # Paths to the saved fits
      path_SD <- paste0("Dalhoff_ALL_fits/fitSD/fitSD-", spec, "-", prof, ".RDATA")
      path_IT <- paste0("Dalhoff_ALL_fits/fitIT/fitIT-", spec, "-", prof, ".RDATA")
      
      # PROCESS SD
      if(file.exists(path_SD)){
        load(path_SD) # Loads 'fit.SD'
        # Extract LC10, 20, 50 up to DAY 1 to be comparable to DR
        results_SD[[paste0(spec, prof)]] <- rbind(
          LCx(fit.SD, X = 10, time_LCx = 1)$df_LCx, 
          LCx(fit.SD, X = 20, time_LCx = 1)$df_LCx, 
          LCx(fit.SD, X = 50, time_LCx = 1)$df_LCx) %>%
          mutate(species = spec, 
                 profile = prof, 
                 percent = rep(c(10, 20, 50), each = 3))
        
        # Extract Warnings
        warns <- if(is_empty(fit.SD$warnings$id)) NA else paste(fit.SD$warnings$id, collapse = "; ")
        warnings_SD[[paste0(spec, prof)]] <- data.frame(species = spec, 
                                                        profile = prof, warning_id = warns)
        rm(fit.SD)
      }
      
      # PROCESS IT
      if(file.exists(path_IT)){
        load(path_IT) # Loads 'fit.IT'
        # Extract LC10, 20, 50 up to DAY 1 to be comparable to DR
        results_IT[[paste0(spec, prof)]] <- rbind(
          LCx(fit.IT, X = 10, time_LCx = 1)$df_LCx, 
          LCx(fit.IT, X = 20, time_LCx = 1)$df_LCx, 
          LCx(fit.IT, X = 50, time_LCx = 1)$df_LCx
        ) %>% mutate(species = spec, 
                     profile = prof, 
                     percent = rep(c(10, 20, 50), each = 3))
        
        warns <- if(is_empty(fit.IT$warnings$id)) NA else paste(fit.IT$warnings$id, collapse = "; ")
        warnings_IT[[paste0(spec, prof)]] <- data.frame(species = spec, 
                                                        profile = prof, warning_id = warns)
        rm(fit.IT)
      }
    }
  }
  
  # FORMAT AND SAVE SD TABLES 
  lcxSD.final <- do.call(rbind, results_SD) %>%
    mutate(quantile = fct_recode(quantile, 
                                 Q2.5 = "quantile 2.5%", 
                                 Q97.5 = "quantile 97.5%")) %>%
    pivot_wider(names_from = quantile, values_from = LCx) %>%
    pivot_wider(names_from = percent, values_from = c(median, Q2.5, Q97.5), names_sep = "_") %>%
    mutate(type = "SD", TOX = "CYP")
  
  write.table(lcxSD.final, 
              file = "Dalhoff_ALL_fits/lcxSD_Dalhoff_results.txt", 
              quote = FALSE, row.names = FALSE, sep = "\t")
  write.table(do.call(rbind, warnings_SD), 
              file = "Dalhoff_ALL_fits/warningsSD_Dalhoff_log.txt", 
              quote = FALSE, row.names = FALSE, sep = "\t")
  
  # FORMAT AND SAVE IT TABLES
  lcxIT.final <- do.call(rbind, results_IT) %>%
    mutate(quantile = fct_recode(quantile, 
                                 Q2.5 = "quantile 2.5%", 
                                 Q97.5 = "quantile 97.5%")) %>%
    pivot_wider(names_from = quantile, values_from = LCx) %>%
    pivot_wider(names_from = percent, values_from = c(median, Q2.5, Q97.5), names_sep = "_") %>%
    mutate(type = "IT", TOX = "CYP")
  
  write.table(lcxIT.final, 
              file = "Dalhoff_ALL_fits/lcxIT_Dalhoff_results.txt", 
              quote = FALSE, row.names = FALSE, sep = "\t")
  write.table(do.call(rbind, warnings_IT), 
              file = "Dalhoff_ALL_fits/warningsIT_Dalhoff_log.txt", 
              quote = FALSE, row.names = FALSE, sep = "\t")
}