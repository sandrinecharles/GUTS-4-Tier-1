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
#FIXME: raw data is not plotted the same way as in morse
plot.LCx.new <- function(x, raw.data = FALSE) 
{
  df_dose <- x$df_dose
  df_LCx <- x$df_LCx
  X_prop <- x$X_prop
  time_LCx <- x$time_LCx
  
  if(raw.data == TRUE){
    tmp <- morse:::survLlbinomConfInt(fitDR, log.scale = FALSE)
    binom_CI <- as.data.frame(t(tmp))
    raw_data <- fitDR$dataTT %>%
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

## Compute LC10, LC20 and LC50-values from fit object across all observed time-points.
compute.LCx.all_timepoints <- function(fit){
    timepoints <- unique(fit$original.data$time)
    LCx_t <- compute.LCx.timepoints(fit, timepoints)

    return(LCx_t)
}

# Compute LC10, LC20 and LC50-values from fit object over a given list of time-points.
compute.LCx.timepoints <- function(fit, timepoints){

    LCx_t <- data.frame() # results of LCx-derivation over time

    for (t in timepoints){

        LC10 <- LCx(fit, X = 10, time_LCx = t)$df_LCx
        LC20 <- LCx(fit, X = 20, time_LCx = t)$df_LCx
        LC50 <- LCx(fit, X = 50, time_LCx = t)$df_LCx
        
        # collect estimates and uncertainties
        LCx_t <- rbind(
            LCx_t, 
            data.frame(
                t = c(t),
                
                LC10_median = c(LC10$LCx[1]),
                LC10_q05 = c(LC10$LCx[2]),
                LC10_q95 = c(LC10$LCx[3]),

                LC20_median = c(LC20$LCx[1]),
                LC20_q05 = c(LC20$LCx[2]),
                LC20_q95 = c(LC20$LCx[3]),

                LC50_median = c(LC50$LCx[1]),
                LC50_q05 = c(LC50$LCx[2]),
                LC50_q95 = c(LC50$LCx[3])
                )
        )
    }

    return(LCx_t)

}

# Plot LCx values over time. Returns ggplot object
plot.LCx_t <- function(LCx_t){
    plot_LCx_t <- ggplot(LCx_t) + 
    geom_line(aes(x = t, y = LC10_median, linetype = "10%")) +
    geom_line(aes(x = t, y = LC20_median, linetype = "20%")) +
    geom_line(aes(x = t, y = LC50_median, linetype = "50%")) +
    geom_ribbon(aes(x = t, ymin = LC10_q05, ymax = LC10_q95), alpha = .2, color = "lightgray") +
    geom_ribbon(aes(x = t, ymin = LC20_q05, ymax = LC20_q95), alpha = .2, color = "lightgray") +
    geom_ribbon(aes(x = t, ymin = LC50_q05, ymax = LC50_q95), alpha = .2, color = "lightgray") +
    #geom_point(aes(x = t, y = LC10_median)) +
    #geom_point(aes(x = t, y = LC20_median)) +
    #geom_point(aes(x = t, y = LC50_median)) +
    scale_y_continuous(trans="log10") +
    labs(x = "Time (d)", y = expression(LC[x])) +
    guides(linetype=guide_legend(title="Effect level"))+
    theme

    return(plot_LCx_t)
}

# An updated version of the survFitTT.survDataCstExp in morse
# to remove the automatic fixing of parameter d at 1
# That means d will always be estimated

llbinom3.model.text <- "\nmodel # Loglogistic binomial model with 3 parameters\n\t\t{\t\nfor (i in 1:n)\n{\np[i] <- d/ (1 + (xconc[i]/e)^b)\nNsurv[i]~ dbin(p[i], Ninit[i])\n}\n\n# specification of priors (may be changed if needed)\nd ~ dunif(dmin, dmax)\nlog10b ~ dunif(log10bmin, log10bmax)\nlog10e ~ dnorm(meanlog10e, taulog10e)\n\nb <- pow(10, log10b)\ne <- pow(10, log10e)\n}\n"

survFitTT.new <- function(data, target.time = NULL,
                          lcx = c(5, 10, 20, 50), n.chains = 3,
                          quiet = FALSE, ...) 
{
  dataTT <- morse:::selectDataTT(data, target.time)
  dataTT <- cbind(aggregate(cbind(Nsurv, Ninit) ~ time + conc, 
                            dataTT, sum), replicate = 1)
  det.part <- "loglogisticbinom_3"
  model.text <- llbinom3.model.text
  parameters <- c("d", "log10b", "log10e")
  jags.data <- morse:::survCreateJagsData(det.part, dataTT)
  model <- morse:::survLoadModel(model.program = model.text, data = jags.data, 
                         n.chains, Nadapt = 3000, quiet)
  sampling.parameters <- morse:::modelSamplingParameters(model, parameters, 
                                                 n.chains, quiet)
  if (sampling.parameters$niter > 1e+05) 
    stop("The model needs too many iterations to provide reliable parameter estimates !")
  prog.b <- ifelse(quiet == TRUE, "none", "text")
  mcmc <- rjags:::coda.samples(model, parameters, n.iter = sampling.parameters$niter, 
                       thin = sampling.parameters$thin, progress.bar = prog.b)
  estim.par <- morse:::survPARAMS(mcmc, det.part)
  estim.LCx <- morse:::estimXCX(mcmc, lcx, "LC")
  warnings <- morse:::msgTableCreate()
  LC50 <- log10(estim.par["e", "median"])
  if (!(min(log10(data$conc)) < LC50 & LC50 < max(log10(data$conc)))) {
    msg <- "The LC50 estimation (model parameter e) lies outside the range of tested concentrations and may be unreliable as the prior distribution on this parameter is defined from this range !"
    warnings <- morse:::msgTableAdd(warnings, "LC50outRange", msg)
    warning(msg, call. = FALSE)
  }
  OUT <- list(estim.LCx = estim.LCx, estim.par = estim.par, 
              det.part = det.part, mcmc = mcmc, warnings = warnings, 
              model = model, parameters = parameters, n.chains = summary(mcmc)$nchain, 
              n.iter = list(start = summary(mcmc)$start, end = summary(mcmc)$end), 
              n.thin = summary(mcmc)$thin, jags.data = jags.data, transformed.data = data, 
              dataTT = dataTT)
  class(OUT) <- "survFitTT"
  return(OUT)
}