# Adds information about the species (SPE) and toxicant (TOX) to a data frame of LCx values. 
#
# Input:
#   - lcx: Data frame containing LCx values, CIs etc. Should include a column `file`.
#   - files: Data frame listing files and associated metadata (SPE, TOX). Should include a column `filename` whose values match the entries in `lcx$file`.
#
# Output:
#   - lcx: The inputted data frame with addtional `SPE` and `TOX` values.
add_case_info <- function(lcx, files) {

  for (i in 1:nrow(lcx)) {

    # get the row in the files table which matches the ith row in the lcx table
    frow <- filter(files, filename == lcx$file[i])
    lcx$SPE[i] <- frow$SPE[1]
    lcx$TOX[i] <- frow$TOX[1]

  }

  return(lcx)
}

# extract an example where the LC10 estimate for the SD model is close to the DR estimate
# returns the associated file name
extract_ex1 <- function(lcx_norm) {

    sorted_df <- lcx_norm %>% 
    mutate(
        diff_median_SD = abs(SD.median_10.norm - 1),
        diff_median_IT = abs(IT.median_10.norm - 1)
    ) %>%
    arrange(diff_median_SD) 

    return (sorted_df$file[1])
}

# extract an exmaple where the SD-LC10 estimate is quite different from DR-LC10
extract_ex2 <- function(lcx_norm) {

    sorted_df <- lcx_norm %>% 
    mutate(
        diff_median_SD = abs(SD.median_10.norm - 1),
        diff_median_IT = abs(IT.median_10.norm - 1)
    ) %>%
    arrange(desc(diff_median_SD)) 

    return (sorted_df$file[1])
}

# extract an exmaple where the IT-LC10 estimate is quite different from DR-LC10
extract_ex3 <- function(lcx_norm) {

    sorted_df <- lcx_norm %>% 
    mutate(
        diff_median_SD = abs(SD.median_10.norm - 1),
        diff_median_IT = abs(IT.median_10.norm - 1)
    ) %>%
    arrange(desc(diff_median_IT)) 

    return (sorted_df$file[1])
}

# modified version of the plot.LCx function in morse
# update to include raw data
plot.LCx.new <- function(x, raw.data = FALSE) 
{
  df_dose <- x$df_dose
  df_LCx <- x$df_LCx
  X_prop <- x$X_prop
  X_prop_provided <- x$X_prop_provided
  time_LCx <- x$time_LCx
  if(raw.data == TRUE){
    tmp <- morse:::survLlbinomConfInt(fitDR, log.scale = FALSE)
    binom_CI <- as.data.frame(t(tmp))
    raw_data <- aggregate(Nsurv ~ time + conc, fitDR$dataTT, sum) %>%
      mutate(Ninit = Nsurv[1]) %>%
      mutate(binom_CI)
  LCx_plt <- ggplot() + theme_minimal() +
    theme(legend.position = "top",
          legend.title = element_blank()) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = "Concentration", y = "") +
    geom_ribbon(data = df_dose, aes(x = concentration,
                                    ymin = qinf95, ymax = qsup95), fill = "grey90") + 
    geom_line(data = df_dose, aes(x = concentration, y = q50), color = "orange") + 
    geom_line(data = df_dose, aes(x = concentration, y = qinf95),
              color = "orange", linetype = 2) + 
    geom_line(data = df_dose, aes(x = concentration, y = qsup95),
              color = "orange", linetype = 2) +
    geom_hline(yintercept = X_prop, col = "grey70", linetype = 2) +
      geom_point(data = raw_data, aes(x = conc, y = Nsurv/Ninit)) +
      geom_segment(data = raw_data, aes(x = conc, xend = conc, 
                                        y = qinf95, yend = qsup95))
  }
  return(LCx_plt)
  rm(tmp, raw_data, binom_CI)
}

# Compute LCx-values from fit object across all observed time-points.
compute.LCx.all_timepoints <- Function(fit, X){

}

# Compute LCx-values from fit object over a given list of time-points.
compute.LCx.timepoints <- Function(fit, X, timepoints){

}