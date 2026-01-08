###############################################################################
# 0) Setup: working directory
###############################################################################

# Set address
rm(list=ls())
mydir <- dirname(rstudioapi::getSourceEditorContext()$path)
setwd(mydir)

###############################################################################
# 1) Load functions + libraries
###############################################################################

# Packages and functions
source("Function.R")

# Package
library(ggplot2)
library(mgcv)
library(jsonlite)
library(rhdf5)
library(snowfall)

###############################################################################
# 2) Data Illustration: observed trajectories (Figure: p_1)
###############################################################################

# Data Illustration
feature_id <- c("Arterial Blood Pressure systolic", "Respiratory Rate", "Heart Rate")
feature_id_label <- factor(feature_id, levels = c("Arterial Blood Pressure systolic", "Respiratory Rate", "Heart Rate"), labels = label <- c("Arterial Blood Pressure", "Respiratory Rate", "Heart Rate"))

dat_plot <- NULL
for(Feature_name in feature_id){
  load(paste0("Dataset/dat_", Feature_name, ".rda"))
  
  # Plot
  Lt <- lapply(1:dat_col$n, function(i){
    dat_col$dat[[i]]$time
  })
  
  Ly <- lapply(1:dat_col$n, function(i){
    dat_col$dat[[i]]$obs
  })
  
  sub_label <- lapply(1:dat_col$n, function(i){
    rep(i, length(dat_col$dat[[i]]$obs))
  })
  
  dat_plot <- rbind(dat_plot,
                    data.frame(Time = unlist(Lt) * (dat_col$max_time - dat_col$min_time) + dat_col$min_time,
                               Value = unlist(Ly) * dat_col$sd, sub = as.factor(unlist(sub_label)), 
                               feature = rep(Feature_name, length(unlist(Ly)))))
}

dat_plot$feature <- factor(dat_plot$feature, levels = feature_id, labels = feature_id_label)

p_1 <- ggplot(dat_plot) +
  geom_line(
    aes(x = Time, y = Value, group = sub),
    color = "steelblue",
    alpha = 0.3,          # transparency to reduce clutter
    linewidth = 0.4
  ) +
  facet_wrap(~ feature, ncol = 3, scales = "free") +
  labs(
    x = "Time (sec)",
    y = "Value",
    title = "(A) Observed Data"
  ) +
  theme_bw(base_family = "Times") +
  theme(
    strip.background = element_rect(fill = "grey90", colour = NA),
    strip.text = element_text(size = 12),
    
    plot.title = element_text(size = 14, hjust = 0.5),
    
    axis.title = element_text(size = 14),
    axis.text  = element_text(),
    
    panel.grid = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
    
    legend.position = "none",
    plot.margin = margin(10, 10, 10, 10)
  )
p_1

###############################################################################
# 3) Data Generation: Smooth Flow Matching (SFM) + curve plots (p_2, p_3)
###############################################################################

# Data Generation
## Smooth Flow Matching
generated_dat <- NULL
generated_dat_T <- NULL
execution_time <- matrix(NA, 3, 4)
for(Feature_name in feature_id){
  load(paste0("Dataset/dat_", Feature_name, ".rda"))
  
  execution_time[which(Feature_name == feature_id),1] <- system.time({
    FM_fit <- SFM(dat = dat_col$dat, time_grid = dat_col$time_grid, H = 1000, basis_num = 5, acceleration =  T)
  })[3]
  
  execution_time[which(Feature_name == feature_id),4] <- system.time({
    FM_fit_T_copula <- SFM_T_base(dat = dat_col$dat, time_grid = dat_col$time_grid, model = FM_fit$Vector_field, acceleration = T)
  })[3] + execution_time[which(Feature_name == feature_id),1]
  
  obs <- unlist(lapply(1:dat_col$n, function(i){
    dat_col$dat[[i]]$obs
  }))
  
  generated_dat[[Feature_name]] <- sample_sfm(dat_col$time_grid, n = dat_col$n, H_g = dat_col$n, FM_fit, upper = max(abs(obs)) * 1.2)
  
  generated_dat_T[[Feature_name]] <- sample_sfm(dat_col$time_grid, n = dat_col$n, H_g = dat_col$n, FM_fit_T_copula, upper = max(abs(obs)) * 1.2)
}

dat_plot <- NULL
dat_plot_T <- NULL
for(Feature_name in feature_id){
  load(paste0("Dataset/dat_", Feature_name, ".rda"))
  generated_dat_new <- generated_dat[[Feature_name]][sample(1:dat_col$n, 100),]
  generated_dat_new_T <- generated_dat_T[[Feature_name]][sample(1:dat_col$n, 100),]
  
  dat_plot <- rbind(dat_plot,
                    data.frame(Time = c(sapply(1:nrow(generated_dat_new), function(i) dat_col$time_grid)) * (dat_col$max_time - dat_col$min_time) + dat_col$min_time,
                               Value = c(t(generated_dat_new)) * dat_col$sd, 
                               sub = as.factor(c(sapply(1:nrow(generated_dat_new), function(i) rep(i, ncol(generated_dat_new))))), 
                               feature = c(rep(Feature_name, length(c(generated_dat_new))))))
  
  dat_plot_T <- rbind(dat_plot_T,
                      data.frame(Time = c(sapply(1:nrow(generated_dat_new_T), function(i) dat_col$time_grid)) * (dat_col$max_time - dat_col$min_time) + dat_col$min_time,
                                 Value = c(t(generated_dat_new_T)) * dat_col$sd, 
                                 sub = as.factor(c(sapply(1:nrow(generated_dat_new_T), function(i) rep(i, ncol(generated_dat_new_T))))), 
                                 feature = c(rep(Feature_name, length(c(generated_dat_new_T))))))
}

dat_plot$feature <- factor(dat_plot$feature, levels = feature_id, labels = feature_id_label)
dat_plot_T$feature <- factor(dat_plot_T$feature, levels = feature_id, labels = feature_id_label)

p_2 <- ggplot(dat_plot) +
  geom_line(
    aes(x = Time, y = Value, group = sub),
    color = "#f03b20",
    alpha = 0.3,          # transparency to reduce clutter
    linewidth = 0.4
  ) +
  facet_wrap(~ feature, ncol = 3, scales = "free") +
  labs(
    x = "Time (sec)",
    y = "Value",
    title = "(B) Simulated Data - SFM with Gaussian Bases"
  ) +
  theme_bw(base_family = "Times") +
  theme(
    strip.background = element_rect(fill = "grey90", colour = NA),
    strip.text = element_text(size = 12),
    
    plot.title = element_text(size = 14, hjust = 0.5),
    
    axis.title = element_text(size = 14),
    axis.text  = element_text(),
    
    panel.grid = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
    
    legend.position = "none",
    plot.margin = margin(10, 10, 10, 10)
  )
p_2

p_3 <- ggplot(dat_plot_T) +
  geom_line(
    aes(x = Time, y = Value, group = sub),
    color = "#f03b20",
    alpha = 0.3,          # transparency to reduce clutter
    linewidth = 0.4
  ) +
  facet_wrap(~ feature, ncol = 3, scales = "free") +
  labs(
    x = "Time (sec)",
    y = "Value",
    title = "(C) Simulated Data - SFM with student-t Bases"
  ) +
  theme_bw(base_family = "Times") +
  theme(
    strip.background = element_rect(fill = "grey90", colour = NA),
    strip.text = element_text(size = 12),
    
    plot.title = element_text(size = 14, hjust = 0.5),
    
    axis.title = element_text(size = 14),
    axis.text  = element_text(),
    
    panel.grid = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
    
    legend.position = "none",
    plot.margin = margin(10, 10, 10, 10)
  )
p_3

###############################################################################
# 4) External baselines from ipynb (FM, DSM) + combine curves into curve_dat.pdf
###############################################################################

# Implement FM&DSM_real_data.ipynb to obtain the results for score-based diffusion models and flow matching.

## Flow Matching
dat_plot_FM <- NULL
Result_FM <- h5read(paste0("Result/FM_data_fit.h5"), "all_matrices")
execution_time[,2] <- h5read(paste0("Result/FM_data_fit.h5"), "simulation_times")
for(Feature_name in feature_id){
  
  load(paste0("Dataset/dat_", Feature_name, ".rda"))
  
  generated_dat_new <- t(Result_FM[[which(Feature_name == feature_id)]][,sample(1:dat_col$n, 100)])
  dat_plot_FM <- rbind(dat_plot_FM,
                       data.frame(Time = c(sapply(1:nrow(generated_dat_new), function(i) dat_col$time_grid)) * (dat_col$max_time - dat_col$min_time) + dat_col$min_time,
                                  Value = c(t(generated_dat_new)) * dat_col$sd, 
                                  sub = as.factor(c(sapply(1:nrow(generated_dat_new), function(i) rep(i, ncol(generated_dat_new))))), 
                                  feature = c(rep(Feature_name, length(c(generated_dat_new))))))
}

dat_plot_FM$feature <- factor(dat_plot_FM$feature, levels = feature_id, labels = feature_id_label)

p_4 <- ggplot(dat_plot_FM) +
  geom_line(
    aes(x = Time, y = Value, group = sub),
    color = "#f03b20",
    alpha = 0.3,          # transparency to reduce clutter
    linewidth = 0.4
  ) +
  facet_wrap(~ feature, ncol = 3, scales = "free") +
  labs(
    x = "Time (sec)",
    y = "Value",
    title = "(E) Simulated Data - SFM with FM"
  ) +
  theme_bw(base_family = "Times") +
  theme(
    strip.background = element_rect(fill = "grey90", colour = NA),
    strip.text = element_text(size = 12),
    
    plot.title = element_text(size = 14, hjust = 0.5),
    
    axis.title = element_text(size = 14),
    axis.text  = element_text(),
    
    panel.grid = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
    
    legend.position = "none",
    plot.margin = margin(10, 10, 10, 10)
  )
p_4

## Denoising score matching
dat_plot_DSM <- NULL
Result_DSM <- h5read(paste0("Result/DSM_data_fit.h5"), "all_matrices")
execution_time[,3] <- h5read(paste0("Result/DSM_data_fit.h5"), "simulation_times")
for(Feature_name in feature_id){
  
  load(paste0("Dataset/dat_", Feature_name, ".rda"))
  
  generated_dat_new <- t(Result_DSM[[which(Feature_name == feature_id)]][,sample(1:dat_col$n, 100)])
  dat_plot_DSM <- rbind(dat_plot_DSM,
                        data.frame(Time = c(sapply(1:nrow(generated_dat_new), function(i) dat_col$time_grid)) * (dat_col$max_time - dat_col$min_time) + dat_col$min_time,
                                   Value = c(t(generated_dat_new)) * dat_col$sd, 
                                   sub = as.factor(c(sapply(1:nrow(generated_dat_new), function(i) rep(i, ncol(generated_dat_new))))), 
                                   feature = c(rep(Feature_name, length(c(generated_dat_new))))))
}

dat_plot_DSM$feature <- factor(dat_plot_DSM$feature, levels = feature_id, labels = feature_id_label)

p_5 <- ggplot(dat_plot_DSM) +
  geom_line(
    aes(x = Time, y = Value, group = sub),
    color = "#f03b20",
    alpha = 0.3,          # transparency to reduce clutter
    linewidth = 0.4
  ) +
  facet_wrap(~ feature, ncol = 3, scales = "free") +
  labs(
    x = "Time (sec)",
    y = "Value",
    title = "(D) Simulated Data - DSM"
  ) +
  theme_bw(base_family = "Times") +
  theme(
    strip.background = element_rect(fill = "grey90", colour = NA),
    strip.text = element_text(size = 12),
    
    plot.title = element_text(size = 14, hjust = 0.5),
    
    axis.title = element_text(size = 14),
    axis.text  = element_text(),
    
    panel.grid = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
    
    legend.position = "none",
    plot.margin = margin(10, 10, 10, 10)
  )

p_curve <- gridExtra::grid.arrange(p_1, p_2, p_3, p_5, p_4, nrow = 3, layout_matrix = matrix(c(1, 1, 1, 2, 2,  4, 4, 1, 1, 1, 3, 3, 5, 5), 7, 2))
ggsave(paste0("Figure/", "curve_dat", ".pdf"), p_curve, width = 15, height = 8, dpi = 300)

###############################################################################
# 5) Pattern Illustration: FPCA mean/eigenfunctions (Observed + Generated)
###############################################################################

# Pattern Illustration
## Observed pattern
dat_plot_null <- NULL
eigen_list <- NULL
time_grid <- dat_col$time_grid
for(Feature_name in feature_id){
  load(paste0("Dataset/dat_", Feature_name, ".rda"))
  
  n <- dat_col$n
  mark <- 1:n
  dat <- dat_col$dat
  
  fit <- FPCA(Lt = lapply(mark, function(i) dat[[i]]$time),
              Ly = lapply(mark, function(i) dat[[i]]$obs),
              optns = list(methodSelectK = 2, nRegGrid = length(time_grid), error = F)
  )
  
  mu <- fit$mu
  mu <- mu * dat_col$sd
  
  phi <- fit$phi[,1:2]
  phi <- t(t(phi) * c(sign(t(phi) %*% rep(1, length(time_grid)))))
  eigen_list[[Feature_name]] <- phi
  
  dat_plot_null <- rbind(dat_plot_null,
                         data.frame(Time = rep(time_grid * (dat_col$max_time - dat_col$min_time) + dat_col$min_time, 3),
                                    Value = c(mu, c(phi)), 
                                    label = c(rep(" MF", length(time_grid)), rep("EF1", length(time_grid)),
                                              rep("EF2", length(time_grid))),
                                    feature = rep(Feature_name, length(time_grid) * 3),
                                    case = rep("Observed Data", length(time_grid) * 3)))
}

p_4 <- ggplot(dat_plot_null) + 
  geom_line(aes(x = Time, y = Value, group = label, color = label), size = 0.7) +
  facet_wrap(~ feature, ncol = 3, scales = 'free_x') +
  theme_bw(base_family = "Times") +
  theme(panel.grid.minor = element_blank(),
        legend.position = "none",
        panel.border = element_blank(),
        # text = element_text(family = "STHeiti"),
        plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 0)) +
  labs(x = "Time (sec)", y = "Value of Functions",
       title = "(A) Observed Data",
       colour = "", fill = "", linetype = "") +
  theme_bw(base_family = "Times") +
  scale_y_continuous(breaks = c(-2, 0, 2), limits = c(-2.5, 2.5)) +
  theme(panel.grid.major = element_blank(),   # Remove major grid lines
        panel.grid.minor = element_blank(),   # Remove minor grid lines
        legend.position = "top",
        panel.border = element_blank(),
        # text = element_text(family = "STHeiti"),
        element_text(size = 30),
        plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 0))

## Generated pattern
dat_plot <- NULL
dat_plot_T <- NULL
dat_plot_FM <- NULL
dat_plot_DSM <- NULL
for(Feature_name in feature_id){
  load(paste0("Dataset/dat_", Feature_name, ".rda"))
  
  gdat <- t(generated_dat[[Feature_name]])
  time_grid <- dat_col$time_grid
  
  fit <- FPCA(Lt = lapply(1:ncol(gdat), function(i) time_grid),
              Ly = lapply(1:ncol(gdat), function(i)  gdat[,i]),
              optns = list(methodSelectK = 2, nRegGrid = length(time_grid), error = F)
  )
  
  mu <- fit$mu
  mu <- mu * dat_col$sd
  
  phi <- sapply(1:2, function(k){
    sign(sum(fit$phi[,k] * eigen_list[[Feature_name]][,k])) * fit$phi[,k]
  })
  
  dat_plot <- rbind(dat_plot,
                    data.frame(Time = rep(time_grid * (dat_col$max_time - dat_col$min_time) + dat_col$min_time, 3),
                               Value = c(mu, c(phi)), 
                               label = c(rep(" MF", length(time_grid)), rep("EF1", length(time_grid)),
                                         rep("EF2", length(time_grid))),
                               feature = rep(Feature_name, length(time_grid) * 3),
                               case = rep("SFM with Gaussian Bases", length(time_grid) * 3)))
  
  gdat <- t(generated_dat_T[[Feature_name]])
  
  fit <- FPCA(Lt = lapply(1:ncol(gdat), function(i) time_grid),
              Ly = lapply(1:ncol(gdat), function(i)  gdat[,i]),
              optns = list(methodSelectK = 2, nRegGrid = length(time_grid), error = F)
  )
  
  mu <- fit$mu
  mu <- mu * dat_col$sd
  
  phi <- sapply(1:2, function(k){
    sign(sum(fit$phi[,k] * eigen_list[[Feature_name]][,k])) * fit$phi[,k]
  })
  
  dat_plot_T <- rbind(dat_plot_T,
                      data.frame(Time = rep(time_grid * (dat_col$max_time - dat_col$min_time) + dat_col$min_time, 3),
                                 Value = c(mu, c(phi)), 
                                 label = c(rep(" MF", length(time_grid)), rep("EF1", length(time_grid)),
                                           rep("EF2", length(time_grid))),
                                 feature = rep(Feature_name, length(time_grid) * 3),
                                 case = rep("SFM with Student-t Bases", length(time_grid) * 3)
                      ))
  
  gdat <- Result_FM[[which(Feature_name == feature_id)]]
  
  fit <- FPCA(Lt = lapply(1:ncol(gdat), function(i) time_grid),
              Ly = lapply(1:ncol(gdat), function(i)  gdat[,i]),
              optns = list(methodSelectK = 2, nRegGrid = length(time_grid), error = F)
  )
  
  mu <- fit$mu
  mu <- mu * dat_col$sd
  
  phi <- sapply(1:2, function(k){
    sign(sum(fit$phi[,k] * eigen_list[[Feature_name]][,k])) * fit$phi[,k]
  })
  
  dat_plot_FM <- rbind(dat_plot_FM,
                       data.frame(Time = rep(time_grid * (dat_col$max_time - dat_col$min_time) + dat_col$min_time, 3),
                                  Value = c(mu, c(phi)), 
                                  label = c(rep(" MF", length(time_grid)), rep("EF1", length(time_grid)),
                                            rep("EF2", length(time_grid))),
                                  feature = rep(Feature_name, length(time_grid) * 3),
                                  case = rep("FM", length(time_grid) * 3)
                       ))
  
  gdat <- Result_DSM[[which(Feature_name == feature_id)]]
  
  fit <- FPCA(Lt = lapply(1:ncol(gdat), function(i) time_grid),
              Ly = lapply(1:ncol(gdat), function(i)  gdat[,i]),
              optns = list(methodSelectK = 2, nRegGrid = length(time_grid), error = F)
  )
  
  mu <- fit$mu
  mu <- mu * dat_col$sd
  
  phi <- sapply(1:2, function(k){
    sign(sum(fit$phi[,k] * eigen_list[[Feature_name]][,k])) * fit$phi[,k]
  })
  
  dat_plot_DSM <- rbind(dat_plot_DSM,
                        data.frame(Time = rep(time_grid * (dat_col$max_time - dat_col$min_time) + dat_col$min_time, 3),
                                   Value = c(mu, c(phi)), 
                                   label = c(rep(" MF", length(time_grid)), rep("EF1", length(time_grid)),
                                             rep("EF2", length(time_grid))),
                                   feature = rep(Feature_name, length(time_grid) * 3),
                                   case = rep("DSM", length(time_grid) * 3)
                        ))
}

dat_plot_all <- rbind(dat_plot_null, dat_plot, dat_plot_T, dat_plot_FM, dat_plot_DSM)
dat_plot_all$case <- factor(dat_plot_all$case, levels = c("Observed Data", "DSM", "FM", "SFM with Gaussian Bases", "SFM with Student-t Bases"))
dat_plot_all$feature <- factor(dat_plot_all$feature, levels = c("Arterial Blood Pressure systolic", "Respiratory Rate", "Heart Rate"), labels = label <- c("Arterial Blood Pressure", "Respiratory Rate", "Heart Rate"))

p_1 <- ggplot(dat_plot_all) + 
  geom_line(aes(x = Time, y = Value, group = case, color = case, size = case)) +
  facet_wrap(label ~ feature, ncol = 3, scale = "free") +
  labs(x = "Time (sec)", y = "Value of Functions",
       title = "",
       colour = "", fill = "", linetype = "") +
  scale_color_manual(values = c("green", "#2c7fb8", "#fdae61", "#e34a33", "#993404")) + 
  scale_size_manual(values = c(1.2, rep(0.7, 4))) +
  guides(size = "none") +
  # scale_linetype_manual(values = c(1, rep(2, 4))) +
  theme_bw(base_family = "Times") +
  theme(panel.grid.major = element_blank(),   # Remove major grid lines
        panel.grid.minor = element_blank(),   # Remove minor grid lines
        legend.position = "top",
        panel.border = element_blank(),
        strip.text = element_text(size = 12),
        axis.text    = element_text(size = 10, angle = 0),
        plot.title   = element_text(size = 10, hjust = 0.5),
        axis.text.x = element_text(angle = 0, size = 10),
        legend.text = element_text(size = 14),
        axis.title.x = element_text(size = 12),
        axis.title.y = element_text(size = 12)
  ) 
p_1
ggsave(paste0("Figure/", "pattern_dataanalysis", ".pdf"), width = 10, height = 6, dpi = 300)

###############################################################################
# 6) Projection of Scores + Wasserstein distances (Figure: curve_dat_dr.pdf)
###############################################################################

## Projection of Scores
### Computation of Nearest Neighbor Adversarial Accuracy
dat_plot_score <- NULL
for(Feature_name in feature_id){
  load(paste0("Dataset/dat_", Feature_name, ".rda"))
  
  time_grid <- dat_col$time_grid
  dat <- dat_col$dat
  fit <- FPCA(Lt = lapply(1:dat_col$n, function(i) dat[[i]]$time),
              Ly = lapply(1:dat_col$n, function(i) dat[[i]]$obs),
              optns = list(methodSelectK = 2, nRegGrid = length(time_grid), methodXi = "IN", shrink = T)
  )
  mu <- fit$mu
  phi <- fit$phi[,1:2]
  
  # Sample mark
  mark <- which(sapply(1:dat_col$n, function(i) length(dat[[i]]$time) >= 0))
  
  # Observed score
  score_obs <- fit$xiEst[mark,]
  
  # Gaussian score
  score_gaussian <- t(sapply(1:dat_col$n, function(i){
    rnorm(2, 0, sqrt(fit$lambda))
  }))[mark,]
  dist_gaussian <- wasserstein(pp(score_gaussian), pp(score_obs), p = 2)
  
  # Gaussian copula
  gdat <- t(generated_dat[[Feature_name]])
  score_g_copula <- sapply(1:2, function(h){
    sapply(1:dat_col$n, function(i){
      mean((gdat[,i] - mu) * phi[,h])
    })
  })[mark,]
  dist_g_copula <- wasserstein(pp(score_g_copula), pp(score_obs), p = 2)
  
  # FM
  gdat <- Result_FM[[which(Feature_name == feature_id)]]
  score_FM <- sapply(1:2, function(h){
    sapply(1:dat_col$n, function(i){
      mean((gdat[,i] - mu) * phi[,h])
    })
  })[mark,]
  dist_FM <- wasserstein(pp(score_FM), pp(score_obs), p = 2)
  
  # DSM
  gdat <- Result_DSM[[which(Feature_name == feature_id)]]
  score_DSM <- sapply(1:2, function(h){
    sapply(1:dat_col$n, function(i){
      mean((gdat[,i] - mu) * phi[,h])
    })
  })[mark,]
  dist_DSM <- wasserstein(pp(score_DSM), pp(score_obs), p = 2)
  
  dat_plot_score <- rbind(dat_plot_score,
                          data.frame(x = c(score_obs[,1], score_gaussian[,1], score_g_copula[,1], score_FM[,1], score_DSM[,1]),
                                     y = c(score_obs[,2], score_gaussian[,2], score_g_copula[,2], score_FM[,2], score_DSM[,2]),
                                     label = c(rep("Observed Data", length(score_obs[,1])),
                                               rep("Gaussian", length(score_g_copula[,1])),
                                               rep("SFM", length(score_g_copula[,1])),
                                               rep("FM", length(score_FM[,1])),
                                               rep("DSM", length(score_g_copula[,1]))),
                                     dist = c(rep(NA, length(score_obs[,1])),
                                              paste0("Wasserstein distance: ", round(c(rep(dist_gaussian, length(score_g_copula[,1])),
                                                                                       rep(dist_g_copula, length(score_g_copula[,1])),
                                                                                       rep(dist_FM, length(score_FM[,1])),
                                                                                       rep(dist_DSM, length(score_g_copula[,1]))), 3))),
                                     feature = rep(Feature_name, length(c(score_obs[,1], score_gaussian[,1], score_g_copula[,1], score_FM[,1], score_DSM[,1]))))
  )
}

dat_plot_score$label <- factor(dat_plot_score$label, levels = c("Observed Data", "DSM", "FM", "Gaussian", "SFM"))
dat_plot_score$feature <- factor(dat_plot_score$feature, levels = c("Arterial Blood Pressure systolic", "Respiratory Rate", "Heart Rate"), labels = label <- c("Arterial Blood Pressure", "Respiratory Rate", "Heart Rate"))

p_2 <- ggplot(dat_plot_score) + 
  geom_point(aes(x = x, y = y, color = label), size = 0.5, alpha = 0.5) +
  facet_wrap(feature ~ label, ncol = 5, scales = "free") +
  geom_text(
    aes(x = Inf, y = Inf, label = dist),  
    family  = "Helvetica",
    hjust = 1.1, vjust = 1.1,                    
    size = 3,
    check_overlap  = TRUE
  ) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "none",
        panel.border = element_blank(),
        # text = element_text(family = "STHeiti"),
        plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 0)) +
  scale_x_continuous(limits = c(-0.5, 0.5)) +
  scale_y_continuous(limits = c(-0.5, 0.5)) +
  labs(x = "The first component", y = "The second component",
       title = "",
       colour = "", fill = "", linetype = "") +
  # scale_color_manual(values = c("green", "#2c7fb8", "#fdae61", "#e34a33", "#993404")) + 
  scale_color_manual(values = c(c("green", "#2c7fb8", "#fdae61", "#31a354", "#e34a33"))) +
  # scale_y_continuous(breaks = c(-2, 0, 2), limits = c(-2.5, 2.5)) +
  theme_bw(base_family = "Times") +
  theme(panel.grid.major = element_blank(),   # Remove major grid lines
        panel.grid.minor = element_blank(),   # Remove minor grid lines
        legend.position = "none",
        panel.border = element_blank(),
        strip.text = element_text(size = 12),
        axis.text    = element_text(size = 10, angle = 0),
        plot.title   = element_text(size = 15, hjust = 0.5),
        axis.text.x = element_text(angle = 0, size = 10),
        legend.text = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        axis.title.y = element_text(size = 15)
  ) 
p_2

ggsave(paste0("Figure/", "curve_dat_dr", ".pdf"), width = 11.5, height = 6, dpi = 300)

###############################################################################
# 7) Privacy: NNAA + snowfall parallel (Figure panel: p_pri)
###############################################################################

## Privacy
NNAA <- function(T, S) {
  T <- as.matrix(T)
  S <- as.matrix(S)
  
  # helper: nearest-neighbor distance from each row of X to rows of Y
  nn_dist_cross <- function(X, Y) {
    nx <- nrow(X)
    out <- numeric(nx)
    for (i in seq_len(nx)) {
      diff <- sweep(Y, 2, X[i, ], "-")
      d2   <- rowSums(diff * diff)
      out[i] <- sqrt(min(d2))
    }
    out
  }
  
  # helper: NN distance within X, excluding self
  nn_dist_within_excl_self <- function(X) {
    n <- nrow(X)
    out <- numeric(n)
    for (i in seq_len(n)) {
      diff <- sweep(X, 2, X[i, ], "-")
      d2   <- rowSums(diff * diff)
      d2[i] <- Inf           # exclude self
      out[i] <- sqrt(min(d2))
    }
    out
  }
  
  # distances for T side
  d_TS <- nn_dist_cross(T, S)          # T -> S
  d_TT <- nn_dist_within_excl_self(T)  # T -> T \ {self}
  
  # distances for S side
  d_ST <- nn_dist_cross(S, T)          # S -> T
  d_SS <- nn_dist_within_excl_self(S)  # S -> S \ {self}
  
  term1 <- mean(d_TS > d_TT)
  term2 <- mean(d_ST > d_SS)
  
  0.5 * (term1 + term2)
  
}

sfInit(parallel = T, cpus = 20)
sfSource("Function.R")

dat_plot_privacy <- NULL
for(Feature_name in feature_id){
  
  load(paste0("Dataset/dat_", Feature_name, ".rda"))
  time_grid <- dat_col$time_grid
  dat <- dat_col$dat
  n <- dat_col$n
  
  fit <- FPCA(Lt = lapply(1:dat_col$n, function(i) dat[[i]]$time),
              Ly = lapply(1:dat_col$n, function(i) dat[[i]]$obs),
              optns = list(FVEthreshold = 0.95, nRegGrid = length(time_grid), methodXi = "IN", shrink = T)
  )
  mu <- fit$mu
  phi <- fit$phi
  
  sfExport(
    "n", "fit", "dat", "time_grid", "mu", "phi", "NNAA"
  )
  
  Privacy <- sfSapply(1:200, function(h) {
    
    set.seed(h * 3910)
    
    ## training
    sam_mark <- sample(1:n, floor(n / 2))
    
    # Score
    score_obs_training <- fit$xiEst[sam_mark,]
    score_obs_testing <- fit$xiEst[-sam_mark,]
    
    # Smooth Flow Matching
    obs <- unlist(lapply(sam_mark, function(i){
      dat[[i]]$obs
    }))
    
    set.seed(h * 10000)
    FM_fit <- SFM(dat = lapply(sam_mark, function(i) dat[[i]]), time_grid = time_grid, H = 1000, basis_num = c(5)) 
    generated_dat <- sample_sfm(time_grid, n = length(sam_mark), H_g = length(sam_mark), FM_fit, upper = max(abs(obs)) * 1.2)
    gdat <- t(generated_dat)
    score_SFM <- sapply(1:ncol(phi), function(h){
      sapply(1:length(sam_mark), function(i){
        mean((gdat[,i] - mu) * phi[,h])
      })
    })
    
    risk <- sapply(seq(0, 1, length.out = 5), function(a){
      NNAA((score_SFM * a + score_obs_training * (1 - a)), (score_obs_training)) -
        NNAA((score_SFM * a + score_obs_training * (1 - a)), (score_obs_testing))
    })
    
    return(risk)
  })
  
  dat_plot_privacy <- rbind(dat_plot_privacy,
                            data.frame(val = c(Privacy),
                                       feature = rep(Feature_name, 200 * 5),
                                       a = rep(seq(0, 1, length.out = 5), 200))
  )
}
sfStop()

dat_plot_privacy$feature <- factor(dat_plot_privacy$feature, levels = c("Arterial Blood Pressure systolic", "Respiratory Rate", "Heart Rate"), labels = c("Arterial Blood Pressure", "Respiratory Rate", "Heart Rate"))

p_pri <- ggplot(dat_plot_privacy, aes(x = factor(feature), y = val, fill = factor(a))) +
  geom_boxplot(outliers = F, position = position_dodge(0.8)) +
  scale_fill_manual(values = c("#E0F4FF", "#BADFEC", "#84C0DC", "#4C92BB", "#1E4E79")) +
  labs(
    x = "",
    y = "Privacy loss",
    title = "(A) Privacy-preservation Assessment",
    fill = ""
  ) +
  theme_minimal() +
  theme(
    # panel.grid.major = element_blank(),   # Remove major grid lines
    panel.grid.minor = element_blank(),   # Remove minor grid lines
    panel.border = element_blank(),
    legend.position = "top",
    axis.text.x = element_text(size = 12, angle = 0),
    strip.text = element_text(size = 12),
    axis.text    = element_text(size = 10, angle = 0),
    plot.title   = element_text(size = 14, hjust = 0.5)
  )
p_pri

# ggsave(paste0("Figure/", "Privacy", ".pdf"), width = 9, height = 4, dpi = 300)

###############################################################################
# 8) Prediction task: GAM forecasting evaluation (panel p_pred) + final combine
###############################################################################

## Prediction task
train_timeseries <- function(Y, time_grid, lag) {
  Y <- as.matrix(Y)
  H  <- nrow(Y); R <- ncol(Y)
  
  X <- NULL
  y <- NULL
  for (i in 1:R) {
    for (j in 1:(H-lag)) {
      X <- rbind(X, c(Y[j, i], time_grid[j]))
      y <- c(y, Y[j+lag,i] - Y[j, i])
    }
  }
  colnames(X) <- c("laggedY", "time")
  
  df <- data.frame(
    laggedY = X[, "laggedY"],
    time    = X[, "time"],
    y       = y
  )
  
  df <- df[complete.cases(df),]
  
  model <- gam(y ~ te(laggedY, time, bs = "cr"),
               data = df,
               family = "gaussian",
               method = "REML")
  
  list(
    model = model
  )
}

tran_dat <- function(dat, time_grid, lag){
  
  n <- ncol(dat)
  X <- NULL
  y <- NULL
  for (i in 1:n) {
    dat_i <- dat[,i]
    dat_i[c(1, 31)] <- NA
    for (j in 1:(length(time_grid) - lag)) {
      X <- rbind(X, c(dat_i[j], time_grid[j]))
      y <- c(y, dat_i[j + lag])
    }
  }
  colnames(X) <- c("laggedY", "time")
  
  obs_dat <- data.frame(
    laggedY = X[, "laggedY"],
    time    = X[, "time"],
    y       = y
  )
  
  obs_dat <- obs_dat[complete.cases(obs_dat),]
  
  return(obs_dat)
}

sfInit(parallel = T, cpus = 40)
sfLibrary(mgcv)

dat_plot_pred <- NULL
for(Feature_name in feature_id){
  
  load(paste0("Dataset/dat_", Feature_name, ".rda"))
  time_grid <- dat_col$time_grid
  dat <- dat_col$dat
  
  # Observed data
  dat_train <- sapply(1:dat_col$n, function(i){
    dat_i <- rep(NA, length(time_grid))
    mark <- sapply(1:length(dat[[i]]$obs), function(k) which.min(abs(time_grid - dat[[i]]$time[k])))
    dat_i[mark] <-  dat[[i]]$obs
    return(dat_i)
  })
  
  # Gaussian
  fit <- FPCA(Lt = lapply(1:dat_col$n, function(i) dat[[i]]$time),
              Ly = lapply(1:dat_col$n, function(i) dat[[i]]$obs),
              optns = list(methodSelectK = "AIC", nRegGrid = length(time_grid), methodXi = "CE")
  )
  mu <- fit$mu
  dat_gaussian <- sapply(1:dat_col$n, function(i){
    c(rmvnorm(1, mean = mu, sigma = fit$fittedCov))
  })
  
  # KL
  mu <- fit$mu
  phi <- fit$phi
  dat_KL <- sapply(1:dat_col$n, function(i){
    fit$phi %*% rnorm(length(fit$lambda), 0, sqrt(fit$lambda)) + mu
  })
  
  # SFM
  dat_SFM <- t(generated_dat[[Feature_name]])
  
  # FM
  dat_FM <- Result_FM[[which(Feature_name == feature_id)]]
  
  # DSM
  dat_DSM <- Result_DSM[[which(Feature_name == feature_id)]]
  
  n <- dat_col$n
  sfExport(
    "dat_train", "time_grid", "train_timeseries", "n", "tran_dat",
    "dat_gaussian", "dat_KL", "dat_SFM", "dat_FM", "dat_DSM", "Feature_name"
  )
  
  predict_result <- sfLapply(1:200, function(h) {
    
    set.seed(h)
    
    ## training
    sam_mark <- sample(1:n, floor(n / 2))
    
    model_train <- train_timeseries(dat_train[,sam_mark], time_grid, lag = 1)
    model_GP <- train_timeseries(dat_gaussian[,sam_mark], time_grid, lag = 1)
    model_KL <- train_timeseries(dat_KL[,sam_mark], time_grid, lag = 1)
    model_SFM <- train_timeseries(dat_SFM[,sam_mark], time_grid, lag = 1)
    model_FM <- train_timeseries(dat_FM[,sam_mark], time_grid, lag = 1)
    model_DSM <- train_timeseries(dat_DSM[,sam_mark], time_grid, lag = 1)
    
    time_diff <- min(unique(diff(time_grid[-c(1, 31)])))
    
    dat_plot_pred <- NULL
    for (lag in 1:15) {
      
      # Real
      test_dat <- tran_dat(dat_train[, -sam_mark], time_grid, lag = lag)
      pred_y <- test_dat$laggedY
      for (l in 1:lag) {
        pred_y <- predict(
          model_train$model,
          newdata = list(
            laggedY = pred_y,
            time = test_dat$time + time_diff * (l - 1)
          )
        ) + pred_y
      }
      pred_real <- sqrt(mean(((
        pred_y - test_dat$y
      )) ^ 2))
      
      # Gaussian
      pred_y <- test_dat$laggedY
      for (l in 1:lag) {
        pred_y <- predict(model_GP$model,
                          newdata = list(
                            laggedY = pred_y,
                            time = test_dat$time + time_diff * (l - 1)
                          )) + pred_y
      }
      pred_gaussian <- sqrt(mean(((
        pred_y - test_dat$y
      )) ^ 2))
      
      # KL
      pred_y <- test_dat$laggedY
      for (l in 1:lag) {
        pred_y <- predict(model_KL$model,
                          newdata = list(
                            laggedY = pred_y,
                            time = test_dat$time + time_diff * (l - 1)
                          )) + pred_y
      }
      pred_KL <- sqrt(mean(((
        pred_y - test_dat$y
      )) ^ 2))
      
      # SFM
      pred_y <- test_dat$laggedY
      for (l in 1:lag) {
        pred_y <- predict(model_SFM$model,
                          newdata = list(
                            laggedY = pred_y,
                            time = test_dat$time + time_diff * (l - 1)
                          )) + pred_y
      }
      pred_SFM <- sqrt(mean(((
        pred_y - test_dat$y
      )) ^ 2))
      
      # FM
      pred_y <- test_dat$laggedY
      for (l in 1:lag) {
        pred_y <- predict(model_FM$model,
                          newdata = list(
                            laggedY = pred_y,
                            time = test_dat$time + time_diff * (l - 1)
                          )) + pred_y
      }
      pred_FM <- sqrt(mean(((
        pred_y - test_dat$y
      )) ^ 2))
      
      # DSM
      pred_y <- test_dat$laggedY
      for (l in 1:lag) {
        pred_y <- predict(model_DSM$model,
                          newdata = list(
                            laggedY = pred_y,
                            time = test_dat$time + time_diff * (l - 1)
                          )) + pred_y
      }
      pred_DSM <- sqrt(mean(((
        pred_y - test_dat$y
      )) ^ 2))
      
      dat_plot_pred <- rbind(dat_plot_pred,
                             data.frame(val = c(pred_gaussian, pred_KL, pred_SFM, pred_FM, pred_DSM, pred_real),
                                        label = c(rep("GP", 1),
                                                  rep("KL", 1),
                                                  rep("SFM", 1),
                                                  rep("FM", 1),
                                                  rep("DSM", 1),
                                                  rep("Real", 1)),
                                        feature = rep(Feature_name, 6),
                                        lag = rep(lag, 6),
                                        seed = rep(h, 6))
      )
    }
    
    return(dat_plot_pred)
  })
  
  val <- rowMeans(sapply(1:length(predict_result), function(k){
    predict_result[[k]]$val
  })) * dat_col$sd
  
  dat_plot_pred <- rbind(dat_plot_pred,
                         data.frame(val = val,
                                    label = predict_result[[1]]$label,
                                    feature = predict_result[[1]]$feature,
                                    lag = predict_result[[1]]$lag)
  )
}
sfStop()

dat_plot_pred$label <- factor(dat_plot_pred$label, levels = c("DSM", "FM", "GP", "KL", "SFM", "Real"), labels = c("DSM", "FM", "GP", "KL", "SFM", "Observed Data"))
dat_plot_pred$feature <- factor(dat_plot_pred$feature, levels = c("Arterial Blood Pressure systolic", "Respiratory Rate", "Heart Rate"), labels = c("Arterial Blood Pressure", "Respiratory Rate", "Heart Rate"))

p_pred <- ggplot(dat_plot_pred) + 
  geom_line(aes(x = lag, y = val, color = label, linetype = label), size = 0.9) +
  facet_wrap(~feature, scale = "free") +
  labs(x = "Prediction time", y = "Prediction error",
       title = "(B) Data-prediction evaluation",
       colour = "", fill = "", linetype = "") +
  scale_y_log10() +
  scale_x_continuous(limits = c(1, 15), breaks = seq(1, 15, 2)) +
  scale_linetype_manual(
    values = c(2, 2, 2, 2, 2, 1),
    guide = guide_legend(nrow = 1)
  ) +
  scale_color_manual(
    values = c("#2c7fb8", "#fdae61", "#31a354", "#756bb1", "#e34a33", "black"),
    guide = guide_legend(ncol = 1)
  ) +
  theme_bw(base_family = "Times") +
  theme(
    panel.grid.major = element_blank(),   # Remove major grid lines
    panel.grid.minor = element_blank(),   # Remove minor grid lines
    legend.position = "top",
    panel.border = element_blank(),
    # legend.box = "vertical",
    axis.text.x = element_text(size = 12, angle = 0),
    strip.text = element_text(size = 12),
    axis.text    = element_text(size = 10, angle = 0),
    plot.title   = element_text(size = 16, hjust = 0.5)
  )
p_pred

p <- gridExtra::grid.arrange(p_pri, p_pred, ncol = 1, layout_matrix = matrix(c(1, 1, 1, 2, 2, 2), 6, 1))

ggsave(paste0("Figure/", "pred_dataanalysis", ".pdf"), p, width = 10, height = 7.5, dpi = 300)