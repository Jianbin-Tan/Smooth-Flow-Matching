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

# Load functions and packages
source("Function.R")
library(gridExtra)
library(tidyr)
library(rhdf5)
library(scales)
library(transport)

###############################################################################
# 2) Global simulation settings
###############################################################################

# Implementation
basis_num <- 20
n <- 100
obs_num <- 5
H <- 1000
H_g <- 100

###############################################################################
# 3) Run simulations: Gaussian case
#    - SFM (SimFun.R)
#    - GP baseline (SimFun_Gau.R)
#    - KL baseline (SimFun_KL.R)
###############################################################################

################################################################################
# Gaussian Case
method <- "Gaussian"
for(n in c(100, 200, 300)){
  for(obs_num in c(5, 9)){
    source("SimFun.R") # Smooth Flow Matching for Gaussian Case
    
    load(paste0("Result/Result_", n ,"_", obs_num, "_FFM_", method, ".rda"))
    source("SimFun_Gau.R") # Gaussian Process
    
    load(paste0("Result/Result_", n ,"_", obs_num, "_FFM_", method, ".rda"))
    source("SimFun_KL.R") # KL expansions
  }
}

###############################################################################
# 4) Run simulations: non-Gaussian case
#    - SFM (SimFun.R)
#    - GP baseline (SimFun_Gau.R)
#    - KL baseline (SimFun_KL.R)
###############################################################################

################################################################################
# Non-Gaussian Case
method <- "non-Gaussian"
for(n in c(100, 200, 300)){
  for(obs_num in c(5, 9)){
    source("SimFun.R") # Smooth Flow Matching
    
    load(paste0("Result/Result_", n ,"_", obs_num, "_FFM_", method, ".rda"))
    source("SimFun_Gau.R") # Gaussian Process
    
    load(paste0("Result/Result_", n ,"_", obs_num, "_FFM_", method, ".rda"))
    source("SimFun_KL.R") # KL expansion
  }
}

###############################################################################
# 5) Data transformation for external baselines (FM / DSM)
###############################################################################

# Implement Data_transform.R to transform simulated data for use in score-based diffusion models and flow matching.
source("Data_transform.R")

# Implement Function_DSM.ipynb and Function_FM.ipynb to obtain the results for score-based diffusion models and flow matching.

###############################################################################
# 6) Evaluation (Gaussian): Distributional distance (Wasserstein) using snowfall
###############################################################################

################################################################################
# Distributional distance
method <- "Gaussian"
library(snowfall)
sfInit(parallel = T, cpus = 40)
sfSource("Function.R")

Dis_error <- NULL
for(n in c(100, 200, 300)){
  for(obs_num in c(5, 9)){
    load(paste0("Result/Result_", n ,"_", obs_num, "_FFM_", method, ".rda"))
    time_grid <- Result[[1]]$dat_col$time_grid
    ture_para <- lapply(1:length(Result), function(h){
      mu <- Result[[h]]$dat_col$mu
      cov <- Result[[h]]$dat_col$basis %*% diag(Result[[h]]$dat_col$sigma ^ 2) %*% t(Result[[h]]$dat_col$basis)
      return(list(mu = mu, cov = cov))
    })
    
    generated_dat_new <- lapply(1:length(Result), function(h){
      Result[[h]]$generated_dat_new
    })
    sfExport("H_g", "ture_para", "generated_dat_new")
    SFM <- sfSapply(seq_along(Result), function(h) {
      gdat <- generated_dat_new[[h]]
      
      dists <- replicate(100, {
        samp <- mvtnorm::rmvnorm(H_g, mean = ture_para[[h]]$mu, sigma = ture_para[[h]]$cov)
        wasserstein(pp(gdat), pp(samp), p = 2)
      })
      mean(dists)
    })
    
    load(paste0("Result/Result_", n ,"_", obs_num, "_Gau_", method, ".rda"))
    sfExport("Result")
    Gau <- sfSapply(seq_along(Result), function(h) {
      gdat <- Result[[h]]$generated_dat_new
      
      dists <- replicate(100, {
        samp <- mvtnorm::rmvnorm(H_g, mean = ture_para[[h]]$mu, sigma = ture_para[[h]]$cov)
        wasserstein(pp(gdat), pp(samp), p = 2)
      })
      mean(dists)
    })
    
    load(paste0("Result/Result_", n ,"_", obs_num, "_KL_", method, ".rda"))
    sfExport("Result")
    KL <- sfSapply(seq_along(Result), function(h) {
      gdat <- Result[[h]]$generated_dat_new
      
      dists <- replicate(100, {
        samp <- mvtnorm::rmvnorm(H_g, mean = ture_para[[h]]$mu, sigma = ture_para[[h]]$cov)
        wasserstein(pp(gdat), pp(samp), p = 2)
      })
      mean(dists)
    })
    
    Result <- h5read(paste0("Result/Result_", n ,"_", obs_num, "_FM_", method, ".h5"), "all_matrices")
    sfExport("Result")
    FM <- sfSapply(1:100, function(h) {
      gdat <- t(Result[,,h])
      
      dists <- replicate(100, {
        samp <- mvtnorm::rmvnorm(H_g, mean = ture_para[[h]]$mu, sigma = ture_para[[h]]$cov)
        wasserstein(pp(gdat), pp(samp), p = 2)
      })
      mean(dists)
    })
    
    Result <- h5read(paste0("Result/Result_", n ,"_", obs_num, "_DM_", method, ".h5"), "all_matrices")
    sfExport("Result")
    DSM <- sfSapply(1:100, function(h) {
      gdat <- t(Result[,,h])
      
      dists <- replicate(100, {
        samp <- mvtnorm::rmvnorm(H_g, mean = ture_para[[h]]$mu, sigma = ture_para[[h]]$cov)
        wasserstein(pp(gdat), pp(samp), p = 2)
      })
      mean(dists)
    })
    
    Dis_error <- rbind(Dis_error, 
                       data.frame(value = c(DSM, SFM, Gau, KL, FM),
                                  Method = c(rep("DSM", 100), rep("SFM", 100), rep("GP", 100), rep("KL", 100), rep("FM", 100)),
                                  n = rep(n, 500),
                                  p = rep(paste0("{", obs_num - 3, ",...,", obs_num + 1, "}"), 500)))
  }
}
sfStop()

###############################################################################
# 7) Plot (Gaussian): distributional distance boxplots
###############################################################################

Dis_error$Method <- factor(Dis_error$Method, levels = c("DSM", "FM", "GP", "KL", "SFM"))
Dis_error$p <- factor(Dis_error$p,
                      level = c(
                        paste0("{", 5 - 3, ",...,", 5 + 1, "}"),
                        paste0("{", 9 - 3, ",...,", 9 + 1, "}")
                      )
)

p_1 <- ggplot(Dis_error) +
  geom_boxplot(aes(x = Method, y = value, fill = Method),
               position = "dodge", size = 0.3, outliers = F) +
  facet_wrap(p ~  n, nrow = 2, scales = "free_y") +
  labs(x = "", y = "Wasserstein distance",
       title = "",
       colour = "", fill = "", linetype = "") +
  theme_bw() +
  scale_y_log10() +
  theme(text=element_text(size=12),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        panel.border = element_blank(),
        plot.title = element_text(size = 15, hjust = 0.5)) +
  scale_fill_manual(values = c("#2c7fb8", "#fdae61", "#31a354", "#756bb1", "#e34a33")) +
  geom_blank(aes(y = x.value), data = data.frame(
    p = factor(t(matrix(rep(unique(Dis_error$p), 2), ncol = 2)), levels = c(
      paste0("{", 5 - 3, ",...,", 5 + 1, "}"),
      paste0("{", 9 - 3, ",...,", 9 + 1, "}"))),
    x.value = c(rep(c(0, 90), 1),
                rep(c(0, 12), 1)
    )
  ))
p_1

###############################################################################
# 8) Evaluation (Gaussian): computation time summaries + custom axis transform
###############################################################################

# Time
time_error <- NULL
for(n in c(100, 200, 300)){
  for(obs_num in c(5, 9)){
    load(paste0("Result/Result_", n ,"_", obs_num, "_FFM_", method, ".rda"))
    SFM <- sapply(seq_along(Result), function(h) {
      Result[[h]]$execution_time
    })
    
    load(paste0("Result/Result_", n ,"_", obs_num, "_Gau_", method, ".rda"))
    Gau <- sapply(seq_along(Result), function(h) {
      Result[[h]]$execution_time
    })
    
    load(paste0("Result/Result_", n ,"_", obs_num, "_KL_", method, ".rda"))
    KL <- sapply(seq_along(Result), function(h) {
      Result[[h]]$execution_time
    })
    
    FM <- h5read(paste0("Result/Result_", n ,"_", obs_num, "_FM_", method, ".h5"), "simulation_times")
    
    DSM <- h5read(paste0("Result/Result_", n ,"_", obs_num, "_DM_", method, ".h5"), "simulation_times")
    
    time_error <- rbind(time_error, 
                        data.frame(value = c(DSM, SFM, Gau, KL, FM),
                                   Method = c(rep("DSM", 100), rep("SFM", 100), rep("GP", 100), rep("KL", 100), rep("FM", 100)),
                                   n = rep(n, 500),
                                   p = rep(paste0("{", obs_num - 3, ",...,", obs_num + 1, "}"), 500)))
  }
}

time_error$Method <- factor(time_error$Method, levels = c("DSM", "FM", "GP", "KL", "SFM"))
time_error$p <- factor(time_error$p,
                       level = c(
                         paste0("{", 5 - 3, ",...,", 5 + 1, "}"),
                         paste0("{", 9 - 3, ",...,", 9 + 1, "}")
                       )
)

## Define a custom transformation:
vec_time <- c(0, 200, 400, 600, 800, 1000, 2000, 4000, 7000)
custom_trans_time <- trans_new(
  name = "custom",
  transform = function(x) {
    # Map original values to new positions (piecewise linear interpolation)
    approx(x = vec_time, y = c(0, 1, 2, 3, 4, 5, 6, 7, 8), xout = x, rule = 2)$y
  },
  inverse = function(x) {
    # Map back from positions to original values
    approx(x = c(0, 1, 2, 3, 4, 5, 6, 7, 8), y = vec_time, xout = x, rule = 2)$y
  }
)

p_2 <- ggplot(time_error) +
  stat_summary(
    aes(x = Method, y = value, fill = Method),
    fun = median,
    geom = "col",
    position = position_dodge(width = 0.7),
    width = 0.7
  )+
  facet_wrap(p ~  n, nrow = 2) +
  labs(x = "", y = "Average computation time (sec)",
       title = "",
       colour = "", fill = "", linetype = "") +
  theme_bw() +
  # scale_y_log10() +
  scale_y_continuous(
    trans = custom_trans_time,
    breaks = vec_time,
    labels = vec_time
  ) +
  # scale_y_continuous() +
  theme(text=element_text(size=12),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        # axis.text.x=element_blank(),
        panel.border = element_blank(),
        plot.title = element_text(size = 15, hjust = 0.5)) +
  scale_fill_manual(values = c("#2c7fb8", "#fdae61", "#31a354", "#756bb1", "#e34a33")) 
p_2

###############################################################################
# 9) Combine Gaussian distance + time panels
###############################################################################

gridExtra::grid.arrange(p_1, p_2, ncol = 2, top = "(A) Gaussian processes")
p_3 <- gridExtra::grid.arrange(p_1, p_2, ncol = 2, top = "(A) Gaussian processes")

###############################################################################
# 10) Smoothness diagnostics (Gaussian): roughness summary
###############################################################################

# Smoothness diagnostics
smoothness <- NULL
for(n in c(100, 200, 300)){
  for(obs_num in c(5, 9)){
    load(paste0("Result/Result_", n ,"_", obs_num, "_FFM_", method, ".rda"))
    SFM <- sapply(seq_along(Result), function(h) {
      mean(sqrt(sapply(1:100, function(k) sobolev_roughness(Result[[h]]$generated_dat_new[k,], seq(0, 1, length.out = 50)))))
    })
    
    load(paste0("Result/Result_", n ,"_", obs_num, "_Gau_", method, ".rda"))
    Gau <- sapply(seq_along(Result), function(h) {
      mean(sqrt(sapply(1:100, function(k) sobolev_roughness(Result[[h]]$generated_dat_new[k,], seq(0, 1, length.out = 50)))))
    })
    
    load(paste0("Result/Result_", n ,"_", obs_num, "_KL_", method, ".rda"))
    KL <- sapply(seq_along(Result), function(h) {
      mean(sqrt(sapply(1:100, function(k) sobolev_roughness(Result[[h]]$generated_dat_new[k,], seq(0, 1, length.out = 50)))))
    })
    
    Result <- h5read(paste0("Result/Result_", n ,"_", obs_num, "_FM_", method, ".h5"), "all_matrices")
    FM <- sapply(1:dim(Result)[3], function(h) {
      mean(sqrt(sapply(1:100, function(k) sobolev_roughness(Result[,k,h], seq(0, 1, length.out = 50)))))
    })
    
    Result <- h5read(paste0("Result/Result_", n ,"_", obs_num, "_DM_", method, ".h5"), "all_matrices")
    DSM <- sapply(1:dim(Result)[3], function(h) {
      mean(sqrt(sapply(1:100, function(k) sobolev_roughness(Result[,k,h], seq(0, 1, length.out = 50)))))
    })
    
    smoothness <- rbind(smoothness, 
                        data.frame(value = c(DSM, SFM, Gau, KL, FM),
                                   Method = c(rep("DSM", 100), rep("SFM", 100), rep("GP", 100), rep("KL", 100), rep("FM", 100)),
                                   n = rep(n, 500),
                                   p = rep(paste0("{", obs_num - 3, ",...,", obs_num + 1, "}"), 500)))
  }
}

smoothness$Method <- factor(smoothness$Method, levels = c("DSM", "FM", "GP", "KL", "SFM"))
smoothness$p <- factor(smoothness$p,
                       level = c(
                         paste0("{", 5 - 3, ",...,", 5 + 1, "}"),
                         paste0("{", 9 - 3, ",...,", 9 + 1, "}")
                       )
)

p_smooth_gaussian <- ggplot(smoothness) +
  stat_summary(
    aes(x = Method, y = value, fill = Method),
    fun = median,
    geom = "col",
    position = position_dodge(width = 0.7),
    width = 0.7
  )+
  facet_wrap(p ~  n, nrow = 2) +
  labs(x = "", y = "Roughness",
       title = "(A) Gaussian processes",
       colour = "", fill = "", linetype = "") +
  theme_bw() +
  scale_y_log10() +
  theme(text=element_text(size=12),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        # axis.text.x=element_blank(),
        panel.border = element_blank(),
        plot.title = element_text(size = 15, hjust = 0.5)) +
  scale_fill_manual(values = c("#2c7fb8", "#fdae61", "#31a354", "#756bb1", "#e34a33")) 
p_smooth_gaussian

###############################################################################
# 11) Evaluation (non-Gaussian): Distributional distance (Wasserstein)
###############################################################################

################################################################################
method <- "non-Gaussian"
# Distributional distance
library(snowfall)
sfInit(parallel = T, cpus = 40)
sfSource("Function.R")

Dis_error <- NULL
for(n in c(100, 200, 300)){
  for(obs_num in c(5, 9)){
    load(paste0("Result/Result_", n ,"_", obs_num, "_FFM_", method, ".rda"))
    time_grid <- Result[[1]]$dat_col$time_grid
    ture_para <- lapply(1:length(Result), function(h){
      mu <- Result[[h]]$dat_col$mu
      cov <- Result[[h]]$dat_col$cov_mat
      return(list(mu = mu, cov = cov))
    })
    
    generated_dat_new <- lapply(1:length(Result), function(h){
      Result[[h]]$generated_dat_new
    })
    
    sfExport("H_g", "ture_para", "generated_dat_new")
    SFM <- sfSapply(seq_along(Result), function(h) {
      gdat <- generated_dat_new[[h]]
      
      dists <- replicate(100, {
        samp <- mvtnorm::rmvnorm(H_g, mean = ture_para[[h]]$mu, sigma = ture_para[[h]]$cov)
        samp <- qgamma(t(sapply(1:H_g, function(hh) pnorm(c(samp[hh,]), ture_para[[h]]$mu, sqrt(diag(ture_para[[h]]$cov))))), 0.5, 1)
        wasserstein(pp(gdat), pp(samp), p = 2)
      })
      mean(dists)
    })
    
    load(paste0("Result/Result_", n ,"_", obs_num, "_Gau_", method, ".rda"))
    sfExport("Result")
    Gau <- sfSapply(seq_along(Result), function(h) {
      gdat <- Result[[h]]$generated_dat_new
      
      dists <- replicate(100, {
        samp <- mvtnorm::rmvnorm(H_g, mean = ture_para[[h]]$mu, sigma = ture_para[[h]]$cov)
        samp <- qgamma(t(sapply(1:H_g, function(hh) pnorm(c(samp[hh,]), ture_para[[h]]$mu, sqrt(diag(ture_para[[h]]$cov))))), 0.5, 1)
        wasserstein(pp(gdat), pp(samp), p = 2)
      })
      mean(dists)
    })
    
    load(paste0("Result/Result_", n ,"_", obs_num, "_KL_", method, ".rda"))
    sfExport("Result")
    KL <- sfSapply(seq_along(Result), function(h) {
      gdat <- Result[[h]]$generated_dat_new
      
      dists <- replicate(100, {
        samp <- mvtnorm::rmvnorm(H_g, mean = ture_para[[h]]$mu, sigma = ture_para[[h]]$cov)
        samp <- qgamma(t(sapply(1:H_g, function(hh) pnorm(c(samp[hh,]), ture_para[[h]]$mu, sqrt(diag(ture_para[[h]]$cov))))), 0.5, 1)
        wasserstein(pp(gdat), pp(samp), p = 2)
      })
      mean(dists)
    })
    
    Result <- h5read(paste0("Result/Result_", n ,"_", obs_num, "_FM_", method, ".h5"), "all_matrices")
    sfExport("Result")
    FM <- sfSapply(1:100, function(h) {
      gdat <- t(Result[,,h])
      
      dists <- replicate(100, {
        samp <- mvtnorm::rmvnorm(H_g, mean = ture_para[[h]]$mu, sigma = ture_para[[h]]$cov)
        samp <- qgamma(t(sapply(1:H_g, function(hh) pnorm(c(samp[hh,]), ture_para[[h]]$mu, sqrt(diag(ture_para[[h]]$cov))))), 0.5, 1)
        wasserstein(pp(gdat), pp(samp), p = 2)
      })
      mean(dists)
    })
    
    Result <- h5read(paste0("Result/Result_", n ,"_", obs_num, "_DM_", method, ".h5"), "all_matrices")
    sfExport("Result")
    DSM <- sfSapply(1:100, function(h) {
      gdat <- t(Result[,,h])
      
      dists <- replicate(100, {
        samp <- mvtnorm::rmvnorm(H_g, mean = ture_para[[h]]$mu, sigma = ture_para[[h]]$cov)
        samp <- qgamma(t(sapply(1:H_g, function(hh) pnorm(c(samp[hh,]), ture_para[[h]]$mu, sqrt(diag(ture_para[[h]]$cov))))), 0.5, 1)
        wasserstein(pp(gdat), pp(samp), p = 2)
      })
      mean(dists)
    })
    
    Dis_error <- rbind(Dis_error, 
                       data.frame(value = c(DSM, SFM, Gau, KL, FM),
                                  Method = c(rep("DSM", 100), rep("SFM", 100), rep("GP", 100), rep("KL", 100), rep("FM", 100)),
                                  n = rep(n, 500),
                                  p = rep(paste0("{", obs_num - 3, ",...,", obs_num + 1, "}"), 500)))
  }
}
sfStop()

###############################################################################
# 12) Plot (non-Gaussian): distance boxplots with custom y-axis transform
###############################################################################

Dis_error$Method <- factor(Dis_error$Method, levels = c("DSM", "FM", "GP", "KL", "SFM"))
Dis_error$p <- factor(Dis_error$p,
                      level = c(
                        paste0("{", 5 - 3, ",...,", 5 + 1, "}"),
                        paste0("{", 9 - 3, ",...,", 9 + 1, "}")
                      )
)

break_error <- c(2, 3, 4, 5, 10, 30, 100)
p_21 <- ggplot(Dis_error) +
  geom_boxplot(aes(x = Method, y = value, fill = Method),
               position = "dodge", size = 0.3, outliers = F) +
  facet_wrap(p ~  n, nrow = 2, scales = "free_y") +
  labs(x = "", y = "Wasserstein distance",
       title = "",
       colour = "", fill = "", linetype = "") +
  theme_bw() +
  scale_y_continuous(breaks = break_error,
                     trans = trans_new(
                       name = "custom",
                       transform = function(x) {
                         # Map original values to new positions (piecewise linear interpolation)
                         approx(x = break_error, y = c(0, 1, 2, 3, 4, 5, 6), xout = x, rule = 2)$y
                       },
                       inverse = function(x) {
                         # Map back from positions to original values
                         approx(x = c(0, 1, 2, 3, 4, 5, 6), y = break_error, xout = x, rule = 2)$y
                       }
                     )) +
  theme(text=element_text(size=12),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        # axis.text.x=element_blank(),
        panel.border = element_blank(),
        plot.title = element_text(size = 15, hjust = 0.5)) +
  # scale_fill_manual(values = c("blue", "orange")) 
  # scale_fill_manual(values = c("#2c7fb8", "#fdae61", "red", "#b30000")) +
  scale_fill_manual(values = c("#2c7fb8", "#fdae61", "#31a354", "#756bb1", "#e34a33")) +
  geom_blank(aes(y = x.value), data = data.frame(
    p = factor(t(matrix(rep(unique(Dis_error$p), 2), ncol = 2)), levels = c(
      paste0("{", 5 - 3, ",...,", 5 + 1, "}"),
      paste0("{", 9 - 3, ",...,", 9 + 1, "}"))),
    x.value = c(rep(c(0, 100), 1),
                rep(c(0, 30), 1)
    )
  ))
p_21

###############################################################################
# 13) Evaluation (non-Gaussian): computation time summaries
###############################################################################

# Time
time_error <- NULL
for(n in c(100, 200, 300)){
  for(obs_num in c(5, 9)){
    load(paste0("Result/Result_", n ,"_", obs_num, "_FFM_", method, ".rda"))
    SFM <- sapply(seq_along(Result), function(h) {
      Result[[h]]$execution_time
    })
    
    load(paste0("Result/Result_", n ,"_", obs_num, "_Gau_", method, ".rda"))
    Gau <- sapply(seq_along(Result), function(h) {
      Result[[h]]$execution_time
    })
    
    load(paste0("Result/Result_", n ,"_", obs_num, "_KL_", method, ".rda"))
    KL <- sapply(seq_along(Result), function(h) {
      Result[[h]]$execution_time
    })
    
    FM <- h5read(paste0("Result/Result_", n ,"_", obs_num, "_FM_", method, ".h5"), "simulation_times")
    
    DSM <- h5read(paste0("Result/Result_", n ,"_", obs_num, "_DM_", method, ".h5"), "simulation_times")
    
    time_error <- rbind(time_error, 
                        data.frame(value = c(DSM, SFM, Gau, KL, FM),
                                   Method = c(rep("DSM", 100), rep("SFM", 100), rep("GP", 100), rep("KL", 100), rep("FM", 100)),
                                   n = rep(n, 500),
                                   p = rep(paste0("{", obs_num - 3, ",...,", obs_num + 1, "}"), 500)))
  }
}

time_error$Method <- factor(time_error$Method, levels = c("DSM", "FM", "GP", "KL", "SFM"))
time_error$p <- factor(time_error$p,
                       level = c(
                         paste0("{", 5 - 3, ",...,", 5 + 1, "}"),
                         paste0("{", 9 - 3, ",...,", 9 + 1, "}")
                       )
)

p_22 <- ggplot(time_error) +
  stat_summary(
    aes(x = Method, y = value, fill = Method),
    fun = median,
    geom = "col",
    position = position_dodge(width = 0.7),
    width = 0.7
  )+
  facet_wrap(p ~  n, nrow = 2, scales = "free_y") +
  labs(x = "", y = "Average computation time (sec)",
       title = "",
       colour = "", fill = "", linetype = "") +
  theme_bw() +
  scale_y_continuous(
    trans = custom_trans_time,
    breaks = vec_time,
    labels = vec_time,
    limits = c(0, 4000)
  ) +
  # scale_y_continuous() + 
  theme(text=element_text(size=12),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        # axis.text.x=element_blank(),
        panel.border = element_blank(),
        plot.title = element_text(size = 15, hjust = 0.5)) +
  # scale_fill_manual(values = c("blue", "orange")) 
  # scale_fill_manual(values = c("#2c7fb8", "#fdae61", "red", "#b30000")) +
  scale_fill_manual(values = c("#2c7fb8", "#fdae61", "#31a354", "#756bb1", "#e34a33")) 

p_22

###############################################################################
# 14) Combine non-Gaussian distance + time panels; then combine with Gaussian
###############################################################################

gridExtra::grid.arrange(p_21, p_22, ncol = 2, top = "(B) Gamma processes")
p_23 <- gridExtra::grid.arrange(p_21, p_22, ncol = 2, top = "(B) Gamma processes")

p_tol <- gridExtra::grid.arrange(p_3, p_23)

ggsave(paste0("Figure/", "Dis_error", ".pdf"), p_tol, width = 12, height = 9, dpi = 300)

###############################################################################
# 15) Smoothness diagnostics (non-Gaussian): roughness summary + save
###############################################################################

# Smoothness diagnostics
smoothness <- NULL
for(n in c(100, 200, 300)){
  for(obs_num in c(5, 9)){
    load(paste0("Result/Result_", n ,"_", obs_num, "_FFM_", method, ".rda"))
    SFM <- sapply(seq_along(Result), function(h) {
      mean(sqrt(sapply(1:100, function(k) sobolev_roughness(Result[[h]]$generated_dat_new[k,], seq(0, 1, length.out = 50)))))
    })
    
    load(paste0("Result/Result_", n ,"_", obs_num, "_Gau_", method, ".rda"))
    Gau <- sapply(seq_along(Result), function(h) {
      mean(sqrt(sapply(1:100, function(k) sobolev_roughness(Result[[h]]$generated_dat_new[k,], seq(0, 1, length.out = 50)))))
    })
    
    load(paste0("Result/Result_", n ,"_", obs_num, "_KL_", method, ".rda"))
    KL <- sapply(seq_along(Result), function(h) {
      mean(sqrt(sapply(1:100, function(k) sobolev_roughness(Result[[h]]$generated_dat_new[k,], seq(0, 1, length.out = 50)))))
    })
    
    Result <- h5read(paste0("Result/Result_", n ,"_", obs_num, "_FM_", method, ".h5"), "all_matrices")
    FM <- sapply(1:dim(Result)[3], function(h) {
      mean(sqrt(sapply(1:100, function(k) sobolev_roughness(Result[,k,h], seq(0, 1, length.out = 50)))))
    })
    
    Result <- h5read(paste0("Result/Result_", n ,"_", obs_num, "_DM_", method, ".h5"), "all_matrices")
    DSM <- sapply(1:dim(Result)[3], function(h) {
      mean(sqrt(sapply(1:100, function(k) sobolev_roughness(Result[,k,h], seq(0, 1, length.out = 50)))))
    })
    
    smoothness <- rbind(smoothness, 
                        data.frame(value = c(DSM, SFM, Gau, KL, FM),
                                   Method = c(rep("DSM", 100), rep("SFM", 100), rep("GP", 100), rep("KL", 100), rep("FM", 100)),
                                   n = rep(n, 500),
                                   p = rep(paste0("{", obs_num - 3, ",...,", obs_num + 1, "}"), 500)))
  }
}

smoothness$Method <- factor(smoothness$Method, levels = c("DSM", "FM", "GP", "KL", "SFM"))
smoothness$p <- factor(smoothness$p,
                       level = c(
                         paste0("{", 5 - 3, ",...,", 5 + 1, "}"),
                         paste0("{", 9 - 3, ",...,", 9 + 1, "}")
                       )
)

p_smooth_non_gaussian <- ggplot(smoothness) +
  stat_summary(
    aes(x = Method, y = value, fill = Method),
    fun = median,
    geom = "col",
    position = position_dodge(width = 0.7),
    width = 0.7
  )+
  facet_wrap(p ~  n, nrow = 2) +
  labs(x = "", y = "Roughness",
       title = "(B) Gamma processes",
       colour = "", fill = "", linetype = "") +
  theme_bw() +
  scale_y_log10() +
  theme(text=element_text(size=12),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        # axis.text.x=element_blank(),
        panel.border = element_blank(),
        plot.title = element_text(size = 15, hjust = 0.5)) +
  scale_fill_manual(values = c("#2c7fb8", "#fdae61", "#31a354", "#756bb1", "#e34a33")) 
p_smooth_non_gaussian

p_smooth <- gridExtra::grid.arrange(p_smooth_gaussian, p_smooth_non_gaussian, nrow = 2)

ggsave(paste0("Figure/", "smoothness_diagnostics", ".pdf"), p_smooth, width = 8, height = 7, dpi = 300)