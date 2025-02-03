add_case_info <- function(lcx, files) {

  for (i in 1:nrow(lcx)) {

    # get the row in the files table which matches the ith row in the lcx table
    frow <- filter(files, filename == lcx$file[i])
    lcx$SPE[i] <- frow$SPE[1]
    lcx$TOX[i] <- frow$TOX[1]

  }

  return(lcx)
}