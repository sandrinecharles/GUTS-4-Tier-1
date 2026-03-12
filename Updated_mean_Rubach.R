
# Function to pass over the rds with the correct mean
rsd_to_txt <- function(rds, codification){

  rds_data <- readRDS(rds)
  
  write.table(rds_data, 
              paste0("Rubach_RAWDATASETS/mean_to_update/Rubach-TOX01-",
                     codification,".txt"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  
  return(rds_data)
  
}


# Aplication of the function into the 12 datasets to update in `DATASETS` of the main branch based on the
# mean calculation I when exploring the exposure profiles.

# The codification of each specie/organism is based on the `SPE XX`numeration in `datasets-table.xlsx`

## 1. SPE01 - ANAX
rsd_to_txt("/Users/anthnoy/Documents/GUTS-4-Tier-1/Rubach_RAWDATASETS/Exp_profiles/mean_surv_Rubach_ANAX.rds",
           "SPE01")

## 2. SPE03_a - Chaoborus
rsd_to_txt("/Users/anthnoy/Documents/GUTS-4-Tier-1/Rubach_RAWDATASETS/Exp_profiles/mean_surv_Rubach_Chaoborus.rds",
           "SPE03_a")

## 3. SPE04_a - Cloeon
rsd_to_txt("/Users/anthnoy/Documents/GUTS-4-Tier-1/Rubach_RAWDATASETS/Exp_profiles/mean_surv_Rubach_Cloeon.rds",
           "SPE04_a")

## 4. SPE05 - Gammarus
rsd_to_txt("/Users/anthnoy/Documents/GUTS-4-Tier-1/Rubach_RAWDATASETS/Exp_profiles/mean_surv_Rubach_Gammarus.rds",
           "SPE05")

## 5. SPE06 - Neocaridinia
rsd_to_txt("/Users/anthnoy/Documents/GUTS-4-Tier-1/Rubach_RAWDATASETS/Exp_profiles/mean_surv_Rubach_Neocaridinia.rds",
           "SPE06")

## 6. SPE07 - Notonecta
rsd_to_txt("/Users/anthnoy/Documents/GUTS-4-Tier-1/Rubach_RAWDATASETS/Exp_profiles/mean_surv_Rubach_Notonecta.rds",
           "SPE07")

## 7. SPE08 - Parapoynx
rsd_to_txt("/Users/anthnoy/Documents/GUTS-4-Tier-1/Rubach_RAWDATASETS/Exp_profiles/mean_surv_Rubach_Paraponyx.rds",
           "SPE08")

## 8. SPE09 - Plea
rsd_to_txt("/Users/anthnoy/Documents/GUTS-4-Tier-1/Rubach_RAWDATASETS/Exp_profiles/mean_surv_Rubach_Plea.rds",
           "SPE09")

## 9. SPE10 - Procambarus_adults
rsd_to_txt("/Users/anthnoy/Documents/GUTS-4-Tier-1/Rubach_RAWDATASETS/Exp_profiles/mean_surv_Rubach_Procambarus_adults.rds",
           "SPE10")

## 10. SPE11 - Procambarus_neonates
rsd_to_txt("/Users/anthnoy/Documents/GUTS-4-Tier-1/Rubach_RAWDATASETS/Exp_profiles/mean_surv_Rubach_Procambarus_neonates.rds",
           "SPE11")

## 11. SPE12 - Ranatra
rsd_to_txt("/Users/anthnoy/Documents/GUTS-4-Tier-1/Rubach_RAWDATASETS/Exp_profiles/mean_surv_Rubach_Ranatra.rds",
           "SPE12")

## 12. SPE19 - Daphnia
rsd_to_txt("/Users/anthnoy/Documents/GUTS-4-Tier-1/Rubach_RAWDATASETS/Exp_profiles/mean_surv_Rubach_Daphnia.rds",
           "SPE19")

