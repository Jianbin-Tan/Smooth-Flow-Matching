###############################################################################
# 0) Setup: working directory + libraries
###############################################################################

# Set address
rm(list=ls())
mydir <- dirname(rstudioapi::getSourceEditorContext()$path)
setwd(mydir)

# Package
library(ggplot2)
library(mgcv)
library(jsonlite)
library(rhdf5)
library(softImpute)

###############################################################################
# 1) Load raw data
###############################################################################

# Load data
dat <- read.csv(file = "lab_drg_870_872_Nov_iv.csv")
dat_dea <- read.csv(file = "death_drg_870_872_Nov_iv.csv")

###############################################################################
# 2) Basic exploration: subjects, features, and cohort size
###############################################################################

## Data exploration
subject_id <- unique(dat$SUBJECT_ID)
feature_id <- unique(dat$FEATURE_NAME)
n <- length(subject_id)

###############################################################################
# 3) Build cohort indicator: non-death subjects (mark_nodea)
###############################################################################

## Non-nodeath label
mark_nodea <- sapply(1:n, function(i){
  mark <- which(subject_id[i] == dat_dea$SUBJECT_ID)
  is.finite(dat_dea$DEATH_HOUR[mark]) == F
})

n_nodea <- length(which(mark_nodea))

###############################################################################
# 4) Pre-specify time grid and selected features
###############################################################################

time_grid <- seq(0, 1, length.out = 30)
dat_com <- list()
feature_id_sel <- c("Arterial Blood Pressure systolic", "Respiratory Rate", "Heart Rate")

###############################################################################
# 5) Main loop over selected features:
#    (a) extract per-subject irregular trajectories
#    (b) remove outliers + restrict time window
#    (c) bin/aggregate onto time_grid
#    (d) remove subjects with too few points
#    (e) smooth trajectories
#    (f) scale by global SD, save .rda, and store completed matrix in dat_com
###############################################################################

for(Feature_name in feature_id_sel){
  
  #############################################################################
  # 5.1) Extract irregular trajectories for non-death subjects
  #############################################################################
  
  dat_feature_nodea <- lapply(which(mark_nodea), function(k){
    dat_sub <- dat[(dat$SUBJECT_ID == subject_id[k]) & (dat$FEATURE_NAME == Feature_name),]
    Lt <- dat_sub$RECORD_MIN
    Ly <- dat_sub$VALUE
    mark <- is.finite(Ly)
    
    return(list(time = Lt[mark], obs = Ly[mark]))
  })
  n_nodea_com <- length(dat_feature_nodea)
  
  #############################################################################
  # 5.2) Remove outlier values (winsor-like trimming by empirical quantiles)
  #############################################################################
  
  # Remove outlier values
  obs_list <- unlist(lapply(1:length(dat_feature_nodea), function(i){
    dat_feature_nodea[[i]]$obs
  }))
  max_obs <- sort(obs_list, decreasing = T)[floor(length(obs_list) / 100)]
  min_obs <- sort(obs_list, decreasing = F)[1]
  
  dat_feature_nodea <- lapply(1:n_nodea_com, function(k){
    mark <- which((dat_feature_nodea[[k]]$obs <= max_obs) * (dat_feature_nodea[[k]]$obs >= min_obs) == 1)
    return(list(time = dat_feature_nodea[[k]]$time[mark], obs = dat_feature_nodea[[k]]$obs[mark]))
  })
  
  #############################################################################
  # 5.3) Restrict observation times to a common window (trim long tails)
  #############################################################################
  
  # Remove observation with long observe times
  time_list <- unlist(lapply(1:length(dat_feature_nodea), function(i){
    dat_feature_nodea[[i]]$time
  }))
  max_time <- sort(time_list, decreasing = T)[floor(length(time_list) / 5)]
  min_time <- sort(time_list, decreasing = F)[1]
  
  dat_feature_nodea <- lapply(1:n_nodea_com, function(k){
    mark <- which((dat_feature_nodea[[k]]$time <= max_time) * (dat_feature_nodea[[k]]$time >= min_time) == 1)
    return(list(time = dat_feature_nodea[[k]]$time[mark], obs = dat_feature_nodea[[k]]$obs[mark]))
  })
  
  #############################################################################
  # 5.4) Bin/aggregate into (time_grid) intervals and normalize time to [0,1]
  #############################################################################
  
  # Combine values
  mark <- sapply(1:length(dat_feature_nodea), function(i) length(dat_feature_nodea[[i]]$time) <= 0)
  dat_feature_nodea <- lapply(which(mark != T), function(k){
    time <- dat_feature_nodea[[k]]$time
    time <- (time - min_time) / (max_time - min_time)
    obs <- sapply(1:(length(time_grid) - 1), function(l){
      mark <- (time <= time_grid[l+1]) * (time > time_grid[l])
      if(length(mark) == 0){
        c(mean(c(time_grid[l+1], time_grid[l])) ,NA)
      }else{
        c(mean(c(time_grid[l+1], time_grid[l])), mean(dat_feature_nodea[[k]]$obs[mark == 1]))
      }
    })
    mark <- which(is.finite(obs[2,]))
    return(list(time = obs[1,mark], obs = obs[2,mark]))
  })
  n_nodea_com <- length(dat_feature_nodea)
  
  #############################################################################
  # 5.5) Remove subjects with too few observations
  #############################################################################
  
  # Remove the subjects with less observations
  mark <- sapply(1:length(dat_feature_nodea), function(i) length(dat_feature_nodea[[i]]$time) <= 3)
  dat_feature_nodea <- lapply(which(mark != T), function(i){
    dat_feature_nodea[[i]]
  })
  n_nodea_com <- length(dat_feature_nodea)
  
  #############################################################################
  # 5.6) Smoothing step and define common observed grid time_grid_obs
  #############################################################################
  
  # Remove noise
  time_grid_obs <- sort(unique(c(unlist(lapply(1:n_nodea_com, function(i) dat_feature_nodea[[i]]$time)))))
  time_grid_obs <- sort(unique(c(0, time_grid_obs, 1)))
  dat_feature_nodea <- lapply(seq_along(dat_feature_nodea), function(i) {
    df <- dat_feature_nodea[[i]]
    
    # fit a P‐spline on time, penalized by REML; gamma>1 => smoother
    fit_gam <- gam(
      obs ~ s(time, bs = "cr", k = min(length(df$time), 10)),
      data    = df,
      method  = "REML"
    )
    
    # predict on the original time points
    fitted_vals <- predict(fit_gam, newdata = list(time = df$time))
    smooted_vals <- predict(fit_gam, newdata = list(time = time_grid_obs))
    
    list(
      time = df$time,
      obs  = fitted_vals,
      smooted_vals = smooted_vals
    )
  })
  
  #############################################################################
  # 5.7) Scale trajectories by overall RMS (ly_sd)
  #############################################################################
  
  # Remove sd
  Ly_null <- lapply(1:n_nodea_com, function(i){
    dat_feature_nodea[[i]]$obs
  })
  ly_sd <- sqrt(mean(unlist(Ly_null) ^ 2))
  
  #############################################################################
  # 5.8) Store completed matrix (smoothed on time_grid_obs) in dat_com
  #############################################################################
  
  # Complete data
  dat_com[[which(Feature_name == feature_id_sel)]] <- t(sapply(1:n_nodea_com, function(i){
    dat_feature_nodea[[i]]$smooted_vals / ly_sd
  }))
  
  #############################################################################
  # 5.9) Build irregular scaled data object (time + fitted values), print summary
  #############################################################################
  
  # Irregular data
  dat_feature_nodea <- lapply(1:n_nodea_com, function(i){
    return(list(time = dat_feature_nodea[[i]]$time, obs = dat_feature_nodea[[i]]$obs / ly_sd))
  })
  
  print(c(length(unlist(Ly_null)) / n_nodea_com, Feature_name, n_nodea_com))
  
  #############################################################################
  # 5.10) Save per-feature object dat_col
  #############################################################################
  
  dat_col <- list(dat = dat_feature_nodea, n = n_nodea_com, time_grid = time_grid_obs,
                  min_time = min_time, max_time = max_time,
                  sd = ly_sd)
  
  save(dat_col, file = paste0("dat_", Feature_name, ".rda"), version = 2)
}

###############################################################################
# 6) Export all completed (smoothed) matrices to JSON
###############################################################################

dat_com <- toJSON(dat_com, dataframe = "values", pretty = TRUE)
write(dat_com, file = paste0("Smoothed_data.json"))