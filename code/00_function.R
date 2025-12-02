library(readr)
library(haven)
library(stats)
library(tidyverse)
library(tidylog)
library(lubridate)
library(stringr)
library(labelled)
library(gtools)
library(GGally)
library(patchwork)
library(scales)
library(DT)
library(readxl)
library(gtsummary)
library(gt)
library(kableExtra)
library(arrow)
library(epitools)
library(parallel)
library(foreach)
library(Matrix)
library(matrixcalc)
library(ggh4x)
library(svglite)
library(tictoc)
library(mgcv)
library(furrr)
library(ggsvg)
library(nflplotR)
library(gridExtra)
library(dtms)
library(tictoc)
library(foreach)
library(doParallel)

dtms_proper <- function (dtms) 
{
  message <- "Not a proper dtms object."
  if (!class(dtms)[2] == "dtms") 
    stop(message)
  listnames <- c("transient", "absorbing", "timescale", "timestep", 
                 "sep")
  if (!all(names(dtms) == listnames)) 
    stop(message)
  if (!is.character(dtms$transient) & !is.numeric(dtms$transient)) 
    stop(message)
  if (!is.character(dtms$absorbing) & !is.numeric(dtms$absorbing)) 
    stop(message)
  if (!is.character(dtms$sep)) 
    stop(message)
  if (!is.numeric(dtms$timescale) | length(dtms$timescale) < 
      2) 
    stop(message)
  if (!is.numeric(dtms$timestep)) 
    stop(message)
}

dtms_combine <- function (values1, values2, sep) 
{
  output <- character(0)
  for (value in values1) {
    output <- c(output, paste(value, values2, sep = sep))
  }
  return(output)
}

dtms_absorbing <- function (matrix) 
{
  to_remove <- which(diag(matrix) == 1)
  removed <- matrix[-to_remove, -to_remove]
  return(removed)
}

dtms_in <- function (vector, name, sep) 
{
  res <- lapply(strsplit(vector, split = sep), function(y) any(name %in% 
                                                                 y[[1]]))
  res <- unlist(res)
  return(res)
}

dtms_gettime <- function (vector, sep) 
{
  res <- lapply(strsplit(vector, split = sep), function(y) y[2])
  res <- as.numeric(unlist(res))
  return(res)
}


dtms_expectancy <- function (matrix, dtms, risk = NULL, start_distr = NULL, start_time = NULL, 
                             start_state = NULL, end_time = NULL, correction = 0.5, total = TRUE, 
                             fundamental = FALSE, verbose = FALSE) 
{
  dtms_proper(dtms)
  if (is.null(start_state)) 
    start_state <- dtms$transient
  if (is.null(start_time)) 
    start_time <- min(dtms$timescale)
  starting <- dtms_combine(start_state, start_time, sep = dtms$sep)
  nstart <- length(starting)
  ntransient <- length(dtms$transient)
  matrix <- dtms_absorbing(matrix)
  allstates <- rownames(matrix)
  nstates <- dim(matrix)[1]
  Nmat <- solve(diag(1, nstates) - matrix, tol = 1e-80) # add tol
  if (is.numeric(correction)) {
    diag(Nmat) <- diag(Nmat) - correction
    if (verbose) 
      cat("(Applying correction)", "\n\n")
  }
  if (fundamental) {
    return(Nmat)
  }
  if (is.null(risk)) {
    result <- matrix(data = NA, ncol = ntransient, nrow = nstart)
    rownames(result) <- paste0("start:", starting)
    colnames(result) <- dtms$transient
    for (i in 1:ntransient) {
      selector <- dtms_in(allstates, dtms$transient[i], 
                          dtms$sep)
      if (!is.null(end_time)) {
        times <- dtms_gettime(allstates, dtms$sep)
        times <- times <= end_time
        times[!is.logical(times)] <- F
        selector <- selector & times
      }
      if (nstart > 1) 
        tmp <- rowSums(Nmat[starting, selector])
      else tmp <- sum(Nmat[starting, selector])
      result[, dtms$transient[i]] <- tmp
    }
  }
  if (!is.null(risk)) {
    if (length(risk) != 1) 
      stop("Only one state allowed for 'risk'")
    first <- which(dtms$timescale == start_time)
    if (is.null(end_time)) 
      last <- length(dtms$timescale)
    else last <- which(dtms$timescale == end_time)
    times <- dtms$timescale[first:last]
    ntimes <- length(times)
    selector1 <- dtms_in(allstates, risk, dtms$ep)
    selector2 <- dtms_gettime(allstates, dtms$sep) %in% 
      times
    selector <- selector1 & selector2
    tmp <- rowSums(Nmat[, selector])
    result <- matrix(data = tmp, ncol = ntimes, nrow = nstart, 
                     byrow = T)
    rownames(result) <- paste0("start:", starting)
    colnames(result) <- paste(times)
  }
  if (!is.null(start_distr) & is.null(risk)) {
    if (length(start_distr) != dim(result)[1]) 
      stop("Starting distribution too long or short")
    start_distr <- start_distr[match(names(start_distr), 
                                     starting)]
    AVERAGE <- colSums(result * start_distr)
    result <- rbind(result, AVERAGE)
  }
  if (total & is.null(risk)) {
    TOTAL <- rowSums(result)
    result <- cbind(result, TOTAL)
  }
  if (dtms$timestep != 1) {
    result <- result * dtms$timestep
    if (verbose) 
      cat("Adjusting for step length", "\n\n")
  }
  return(result)
}

dtms_risk <- function (matrix, risk, dtms, start_distr = NULL, start_state = NULL, 
                       start_time = NULL, end_time = NULL) 
{
  dtms_proper(dtms)
  if (is.null(start_state)) 
    start_state <- dtms$transient
  if (is.null(start_time)) 
    start_time <- min(dtms$timescale)
  starting <- dtms_combine(start_state, start_time, sep = dtms$sep)
  allstates <- rownames(matrix)
  selectorU <- dtms_in(allstates, risk, dtms$sep)
  if (!is.null(end_time)) {
    times <- dtms_gettime(allstates, dtms$sep)
    times <- times <= end_time
    times[is.na(times)] <- FALSE
    selectorU <- selectorU & times
  }
  selectorD <- !selectorU
  newmatrix <- matrix[selectorD, selectorD]
  newstates <- rownames(newmatrix)
  nnewstates <- length(newstates)
  probrisk <- 1 - rowSums(newmatrix)
  newmatrix <- cbind(newmatrix, probrisk)
  newmatrix <- rbind(newmatrix, c(rep(0, nnewstates), 1))
  colnames(newmatrix)[nnewstates + 1] <- "Risk"
  rownames(newmatrix)[nnewstates + 1] <- "Risk"
  Umat <- dtms_absorbing(newmatrix)
  nstates <- dim(Umat)[1]
  Nmat <- solve(diag(1, nstates) - Umat, tol = 1e-80)
  whichabsorbing <- which(diag(newmatrix) == 1)
  R <- newmatrix[-whichabsorbing, whichabsorbing]
  results <- Nmat %*% R
  result <- rep(1, length(starting))
  whererisk <- !start_state %in% risk
  result[whererisk] <- results[starting[whererisk], "Risk"]
  names(result) <- starting
  if (!is.null(start_distr)) {
    tmp <- sum(start_distr * result)
    result <- c(result, tmp)
    names(result)[length(result)] <- "AVERAGE"
    tmp_distr <- start_distr[whererisk]/sum(start_distr[whererisk])
    tmp <- sum(tmp_distr * result[names(tmp_distr)])
    result <- c(result, tmp)
    names(result)[length(result)] <- "AVERAGE(COND.)"
  }
  return(result)
}

stylable <- function(df){
  df %>%
    datatable(extensions = "Buttons",
              editable = FALSE,
              rownames = FALSE, 
              style = "auto",
              class = "cell-border stripe",
              options = list(dom = 'BSlftipr',
                             # autoWidth = TRUE,
                             buttons = 'csv',
                             paging=FALSE,
                             ordering=FALSE,
                             scroller=FALSE,
                             info = FALSE,
                             scrollCollapse = T,
                             searching = FALSE))
}

round2 = function(x, d=0) {
  p = 10^d
  return((x * p * 2 + 1) %/% 2 / p)
}

theme_set(theme_bw() +
            theme(title =element_text(size=12),
                  axis.title.x = element_text(colour = "black", size = 12),
                  axis.title.y = element_text(colour = "black", size = 12),
                  axis.text.x = element_text(colour = "black", size = 10, vjust = 0.5, hjust = 0.5, angle = 0),
                  axis.text.y = element_text(colour = "black", size = 10, hjust = 1),
                  axis.line = element_line(colour = "black", linewidth = rel(1)),
                  strip.text = element_text(size = 12, colour = "black"),
                  strip.background=element_blank(),
                  legend.position = "bottom",
                  legend.text = element_text(colour = "black", size = 12),
                  legend.background = element_blank(),
                  legend.box.background = element_blank(),
                  legend.axis.line = element_blank(),
                  panel.border = element_blank(),
                  panel.background = element_rect(fill='transparent'),
                  plot.background = element_rect(fill='transparent', color=NA),
                  plot.margin = unit(c(0.2,0.2,0.2,0.45), "cm")))
