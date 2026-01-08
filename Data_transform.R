# Set address
rm(list=ls())
mydir <- dirname(rstudioapi::getSourceEditorContext()$path)
setwd(mydir)

# Package
library(jsonlite)

# Gaussian Case
method <- "Gaussian"
for(n in c(100, 200, 300)){
  for(obs_num in c(5, 9)){
    load(paste0("Result/Result_", n ,"_", obs_num, "_FFM_", method, ".rda"))
    
    dat <- lapply(1:length(Result), function(h){
      t(sapply(1:length(Result[[h]]$dat_col$obs_dat), function(k){
        spline(x = Result[[h]]$dat_col$obs_dat[[k]]$time,
               y = Result[[h]]$dat_col$obs_dat[[k]]$obs,
               xmin = 0, xmax = 1, xout = seq(0, 1, length.out = 50))$y
      }))
    })
    
    dat <- toJSON(dat, dataframe = "values", pretty = TRUE)
    write(dat, file = paste0("Simulated Data/Data_", n, "_", obs_num, "_", method, ".json"))
  }
}

# Non-Gaussian Case
method <- "non-Gaussian"
for(n in c(100, 200, 300)){
  for(obs_num in c(5, 9)){
    load(paste0("Result/Result_", n ,"_", obs_num, "_FFM_", method, ".rda"))
    
    dat <- lapply(1:length(Result), function(h){
      t(sapply(1:length(Result[[h]]$dat_col$obs_dat), function(k){
        spline(x = Result[[h]]$dat_col$obs_dat[[k]]$time,
               y = Result[[h]]$dat_col$obs_dat[[k]]$obs,
               xmin = 0, xmax = 1, xout = seq(0, 1, length.out = 50))$y
      }))
    })
    
    dat <- toJSON(dat, dataframe = "values", pretty = TRUE)
    write(dat, file = paste0("Simulated Data/Data_", n, "_", obs_num, "_", method, ".json"))
  }
}
