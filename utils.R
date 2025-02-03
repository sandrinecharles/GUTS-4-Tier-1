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
extract_ex1 <- function(norm_lcx) {

    sorted_df <- norm_lcx %>% 
    mutate(
        diff_median_SD = abs(median_10.SD_norm - 1),
        diff_median_IT = abs(median_10.IT_norm - 1)
    ) %>%
    arrange(diff_median_SD) 

    return (sorted_df$file[1])
}

# extract an exmaple where the SD-LC10 estimate is quite different from DR-LC10
extract_ex2 <- function(norm_lcx) {

    sorted_df <- norm_lcx %>% 
    mutate(
        diff_median_SD = abs(median_10.SD_norm - 1),
        diff_median_IT = abs(median_10.IT_norm - 1)
    ) %>%
    arrange(desc(diff_median_SD)) 

    return (sorted_df$file[1])
}

# extract an exmaple where the IT-LC10 estimate is quite different from DR-LC10
extract_ex2 <- function(norm_lcx) {

    sorted_df <- norm_lcx %>% 
    mutate(
        diff_median_SD = abs(median_10.SD_norm - 1),
        diff_median_IT = abs(median_10.IT_norm - 1)
    ) %>%
    arrange(desc(diff_median_IT)) 

    return (sorted_df$file[1])
}