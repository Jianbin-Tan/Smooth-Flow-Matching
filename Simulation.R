# Set address
rm(list=ls())
mydir <- dirname(rstudioapi::getSourceEditorContext()$path)
setwd(mydir)

# Load functions and packages
source("Function.R")
library(gridExtra)
library(tidyr)
library(rhdf5)
library(scales)
library(transport)

# Implementation
basis_num <- 4
n <- 100
obs_num <- 5
H <- 1000
H_g <- 100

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

# Implement Data_transform.R to transform simulated data for use in score-based diffusion models and flow matching.
source("Data_transform.R")

# Implement Function_DSM.ipynb and Function_FM.ipynb to obtain the results for score-based diffusion models and flow matching.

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
        # edist(rbind(gdat, samp), sizes = c(H_g, H_g))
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
    x.value = c(rep(c(0, 20), 1),
                rep(c(0, 12), 1)
    )
  ))
p_1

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
  # scale_fill_manual(values = c("blue", "orange")) 
  # scale_fill_manual(values = c("#2c7fb8", "#fdae61", "red", "#b30000")) +
  scale_fill_manual(values = c("#2c7fb8", "#fdae61", "#31a354", "#756bb1", "#e34a33")) 
p_2

gridExtra::grid.arrange(p_1, p_2, ncol = 2, top = "(A) Gaussian processes")
p_3 <- gridExtra::grid.arrange(p_1, p_2, ncol = 2, top = "(A) Gaussian processes")

# Mean/eigen/median function distance
lapply(c(100, 200, 300), function(n){
  
  res_SFM <- sapply(c(5, 9), function(obs_num){
    load(paste0("Result/Result_", n ,"_", obs_num, "_FFM_", method, ".rda"))
    time_grid <- Result[[1]]$dat_col$time_grid
    ture_para_mu <- lapply(1:length(Result), function(h){
      Result[[h]]$dat_col$mu
    })
    
    ture_para_eigen <- lapply(1:length(Result), function(h){
      Result[[h]]$dat_col$basis
    })
    
    SFM <- apply(sapply(seq_along(Result), function(h) {
      gdat <- t(Result[[h]]$generated_dat_new)
      
      mu_r <- sqrt(mean((rowMeans(gdat) - ture_para_mu[[h]]) ^ 2)) 
      
      eigen_r <- sapply(1:2, function(k){
        eigen_com <- eigen(crossprod(t(gdat - rowMeans(gdat))))[[2]][,k]
        eigen_com <- eigen_com / sqrt(mean(eigen_com ^ 2)) * sqrt(mean(ture_para_eigen[[h]][,k] ^ 2))
        sqrt(mean((eigen_com * sign(sum(eigen_com * ture_para_eigen[[h]][,k])) - ture_para_eigen[[h]][,k]) ^ 2))
      })
      
      # median_r <- sqrt(mean((apply(gdat, c(1), median) - ture_para_mu[[h]]) ^ 2))
      
      return(c(mu_r, eigen_r, NA))
    }), 1, mean)
    
    return(SFM)
  })
  res_SFM <- c(res_SFM)
  
  res_Gau <- sapply(c(5, 9), function(obs_num){
    load(paste0("Result/Result_", n ,"_", obs_num, "_FFM_", method, ".rda"))
    time_grid <- Result[[1]]$dat_col$time_grid
    ture_para_mu <- lapply(1:length(Result), function(h){
      Result[[h]]$dat_col$mu
    })
    
    ture_para_eigen <- lapply(1:length(Result), function(h){
      Result[[h]]$dat_col$basis
    })
    
    load(paste0("Result/Result_", n ,"_", obs_num, "_Gau_", method, ".rda"))
    Gau <- apply(sapply(seq_along(Result), function(h) {
      gdat <- t(Result[[h]]$generated_dat_new)
      
      mu_r <- sqrt(mean((rowMeans(gdat) - ture_para_mu[[h]]) ^ 2))
      
      eigen_r <- sapply(1:2, function(k){
        eigen_com <- eigen(crossprod(t(gdat - rowMeans(gdat))))[[2]][,k]
        eigen_com <- eigen_com / sqrt(mean(eigen_com ^ 2)) * sqrt(mean(ture_para_eigen[[h]][,k] ^ 2))
        sqrt(mean((eigen_com * sign(sum(eigen_com * ture_para_eigen[[h]][,k])) - ture_para_eigen[[h]][,k]) ^ 2))
      })
      
      return(c(mu_r, eigen_r, NA))
    }), 1, mean)
    
    return(Gau)
  })
  res_Gau <- c(res_Gau)
  
  res_KL <- sapply(c(5, 9), function(obs_num){
    load(paste0("Result/Result_", n ,"_", obs_num, "_FFM_", method, ".rda"))
    time_grid <- Result[[1]]$dat_col$time_grid
    ture_para_mu <- lapply(1:length(Result), function(h){
      Result[[h]]$dat_col$mu
    })
    
    ture_para_eigen <- lapply(1:length(Result), function(h){
      Result[[h]]$dat_col$basis
    })
    
    load(paste0("Result/Result_", n ,"_", obs_num, "_KL_", method, ".rda"))
    KL <- apply(sapply(seq_along(Result), function(h) {
      gdat <- t(Result[[h]]$generated_dat_new)
      
      mu_r <- sqrt(mean((rowMeans(gdat) - ture_para_mu[[h]]) ^ 2))
      
      eigen_r <- sapply(1:2, function(k){
        eigen_com <- eigen(crossprod(t(gdat - rowMeans(gdat))))[[2]][,k]
        eigen_com <- eigen_com / sqrt(mean(eigen_com ^ 2)) * sqrt(mean(ture_para_eigen[[h]][,k] ^ 2))
        sqrt(mean((eigen_com * sign(sum(eigen_com * ture_para_eigen[[h]][,k])) - ture_para_eigen[[h]][,k]) ^ 2))
      })
      
      return(c(mu_r, eigen_r, NA))
    }), 1, mean)
    
    return(KL)
  })
  res_KL <- c(res_KL)
  
  res_FM <- sapply(c(5, 9), function(obs_num){
    load(paste0("Result/Result_", n ,"_", obs_num, "_FFM_", method, ".rda"))
    time_grid <- Result[[1]]$dat_col$time_grid
    ture_para_mu <- lapply(1:length(Result), function(h){
      Result[[h]]$dat_col$mu
    })
    
    ture_para_eigen <- lapply(1:length(Result), function(h){
      Result[[h]]$dat_col$basis
    })
    
    Result <- h5read(paste0("Result/Result_", n ,"_", obs_num, "_FM_", method, ".h5"), "all_matrices")
    FM <- apply(sapply(1:100, function(h) {
      gdat <- Result[,,h]
      
      mu_r <- sqrt(mean((rowMeans(gdat) - ture_para_mu[[h]]) ^ 2))
      
      eigen_r <- sapply(1:2, function(k){
        eigen_com <- eigen(crossprod(t(gdat - rowMeans(gdat))))[[2]][,k]
        eigen_com <- eigen_com / sqrt(mean(eigen_com ^ 2)) * sqrt(mean(ture_para_eigen[[h]][,k] ^ 2))
        sqrt(mean((eigen_com * sign(sum(eigen_com * ture_para_eigen[[h]][,k])) - ture_para_eigen[[h]][,k]) ^ 2))
      })
      
      return(c(mu_r, eigen_r, NA))
    }), 1, mean)
    
    return(FM)
  })
  res_FM <- c(res_FM)
  
  res_DM <- sapply(c(5, 9), function(obs_num){
    load(paste0("Result/Result_", n ,"_", obs_num, "_FFM_", method, ".rda"))
    time_grid <- Result[[1]]$dat_col$time_grid
    ture_para_mu <- lapply(1:length(Result), function(h){
      Result[[h]]$dat_col$mu
    })
    
    ture_para_eigen <- lapply(1:length(Result), function(h){
      Result[[h]]$dat_col$basis
    })
    
    Result <- h5read(paste0("Result/Result_", n ,"_", obs_num, "_DM_", method, ".h5"), "all_matrices")
    DM <- apply(sapply(1:100, function(h) {
      gdat <- Result[,,h]
      
      mu_r <- sqrt(mean((rowMeans(gdat) - ture_para_mu[[h]]) ^ 2))
      
      eigen_r <- sapply(1:2, function(k){
        eigen_com <- eigen(crossprod(t(gdat - rowMeans(gdat))))[[2]][,k]
        eigen_com <- eigen_com / sqrt(mean(eigen_com ^ 2)) * sqrt(mean(ture_para_eigen[[h]][,k] ^ 2))
        sqrt(mean((eigen_com * sign(sum(eigen_com * ture_para_eigen[[h]][,k])) - ture_para_eigen[[h]][,k]) ^ 2))
      })
      
      return(c(mu_r, eigen_r, NA))
    }), 1, mean)
    
    return(DM)
  })
  res_DM <- c(res_DM)
  
  res_base <- sapply(c(5, 9), function(obs_num){
    load(paste0("Result/Result_", n ,"_", obs_num, "_FFM_", method, ".rda"))
    time_grid <- Result[[1]]$dat_col$time_grid
    ture_para_mu <- lapply(1:length(Result), function(h){
      Result[[h]]$dat_col$mu
    })
    
    ture_para_eigen <- lapply(1:length(Result), function(h){
      Result[[h]]$dat_col$basis
    })
    
    load(paste0("Result/Result_", n ,"_", obs_num, "_KL_", method, ".rda"))
    Base <- apply(sapply(1:100, function(h) {
      
      mu_r <- sqrt(mean((Result[[h]]$mu - ture_para_mu[[h]]) ^ 2))
      
      eigen_r <- sapply(1:2, function(k){
        if(k <= ncol(Result[[h]]$phi)){
          eigen_com <- Result[[h]]$phi[,k]
          eigen_com <- eigen_com / sqrt(mean(eigen_com ^ 2))  * sqrt(mean(ture_para_eigen[[h]][,k] ^ 2))
        }else{
          eigen_com <- rep(NA, nrow(Result[[h]]$phi))
        }
        sqrt(mean((eigen_com * sign(sum(eigen_com * ture_para_eigen[[h]][,k])) - ture_para_eigen[[h]][,k]) ^ 2))
      })
      
      return(c(mu_r, eigen_r, NA))
    }), 1, mean, na.rm = T)
    
    return(Base)
  })
  res_base <- c(res_base)
  
  res <- rbind(res_DM, res_FM, res_Gau, res_KL, res_SFM, res_base)
  rownames(res) <- c("DSM", "FM", "GP", "KL", "SFM", "Oracle")
  xtable::xtable(res)
})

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

Dis_error$Method <- factor(Dis_error$Method, levels = c("DSM", "FM", "GP", "KL", "SFM"))
Dis_error$p <- factor(Dis_error$p,
                      level = c(
                        paste0("{", 5 - 3, ",...,", 5 + 1, "}"),
                        paste0("{", 9 - 3, ",...,", 9 + 1, "}")
                      )
)

p_21 <- ggplot(Dis_error) +
  geom_boxplot(aes(x = Method, y = value, fill = Method),
               position = "dodge", size = 0.3, outliers = F) +
  facet_wrap(p ~  n, nrow = 2, scales = "free") +
  labs(x = "", y = "Wasserstein distance",
       title = "",
       colour = "", fill = "", linetype = "") +
  theme_bw() +
  scale_y_log10() +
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
    x.value = c(rep(c(0, 8), 1),
                rep(c(0, 5), 1)
    )
  ))
p_21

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

gridExtra::grid.arrange(p_21, p_22, ncol = 2, top = "(B) Gamma processes")
p_23 <- gridExtra::grid.arrange(p_21, p_22, ncol = 2, top = "(B) Gamma processes")

p_tol <- gridExtra::grid.arrange(p_3, p_23)

ggsave(paste0("Figure/", "Dis_error", ".pdf"), p_tol, width = 12, height = 9, dpi = 300)

# Mean/eigen/median function distance
lapply(c(100, 200, 300), function(n){
  
  ture <- lapply(c(5, 9), function(obs_num){
    load(paste0("Result/Result_", n ,"_", obs_num, "_FFM_", method, ".rda"))
    lapply(1:100, function(h){
      mu <- Result[[h]]$dat_col$mu
      cov <- Result[[h]]$dat_col$cov_mat
      
      gdat <- mvtnorm::rmvnorm(1000, mean = mu, sigma = cov)
      gdat <- qgamma(sapply(1:1000, function(hh) pnorm(c(gdat[hh,]), mu, sqrt(diag(cov)))), 0.5, 1)
      
      ture_para_mu <- rowMeans(gdat)
      
      ture_para_eigen <- sapply(1:3, function(k){
        eigen_com <- eigen(crossprod(t(gdat - ture_para_mu)))[[2]][,k]
        eigen_com <- eigen_com / sqrt(mean(eigen_com ^ 2))
        return(eigen_com)
      })
      
      ture_median <- apply(gdat, c(1), median)
      
      return(list(ture_para_mu = ture_para_mu,
                  ture_para_eigen = ture_para_eigen,
                  ture_median = ture_median))
    })
  })
  
  res_SFM <- sapply(c(5, 9), function(obs_num){
    load(paste0("Result/Result_", n ,"_", obs_num, "_FFM_", method, ".rda"))
    
    SFM <- apply(sapply(seq_along(Result), function(h) {
      gdat <- t(Result[[h]]$generated_dat_new)
      
      mu_r <- sqrt(mean((rowMeans(gdat) - ture[[(obs_num-1)/4]][[h]]$ture_para_mu) ^ 2))
      
      eigen_r <- sapply(1:2, function(k){
        eigen_com <- eigen(crossprod(t(gdat - rowMeans(gdat))))[[2]][,k]
        eigen_com <- eigen_com / sqrt(mean(eigen_com ^ 2))
        sqrt(mean((eigen_com * sign(sum(eigen_com * ture[[(obs_num-1)/4]][[h]]$ture_para_eigen[,k])) - ture[[(obs_num-1)/4]][[h]]$ture_para_eigen[,k]) ^ 2))
      })
      
      median_r <- sqrt(mean((apply(gdat, c(1), median) - ture[[(obs_num-1)/4]][[h]]$ture_median) ^ 2))
      
      return(c(mu_r, eigen_r, median_r))
    }), 1, mean)
    
    return(SFM)
  })
  res_SFM <- c(res_SFM)
  
  res_Gau <- sapply(c(5, 9), function(obs_num){
    load(paste0("Result/Result_", n ,"_", obs_num, "_Gau_", method, ".rda"))
    Gau <- apply(sapply(seq_along(Result), function(h) {
      gdat <- t(Result[[h]]$generated_dat_new)
      
      mu_r <- sqrt(mean((rowMeans(gdat) - ture[[(obs_num-1)/4]][[h]]$ture_para_mu) ^ 2))
      
      eigen_r <- sapply(1:2, function(k){
        eigen_com <- eigen(crossprod(t(gdat - rowMeans(gdat))))[[2]][,k]
        eigen_com <- eigen_com / sqrt(mean(eigen_com ^ 2))
        sqrt(mean((eigen_com * sign(sum(eigen_com * ture[[(obs_num-1)/4]][[h]]$ture_para_eigen[,k])) - ture[[(obs_num-1)/4]][[h]]$ture_para_eigen[,k]) ^ 2))
      })
      
      median_r <- sqrt(mean((apply(gdat, c(1), median) - ture[[(obs_num-1)/4]][[h]]$ture_median) ^ 2))
      
      return(c(mu_r, eigen_r, median_r))
    }), 1, mean)
    
    return(Gau)
  })
  res_Gau <- c(res_Gau)
  
  res_KL <- sapply(c(5, 9), function(obs_num){
    load(paste0("Result/Result_", n ,"_", obs_num, "_KL_", method, ".rda"))
    KL <- apply(sapply(seq_along(Result), function(h) {
      gdat <- t(Result[[h]]$generated_dat_new)
      
      mu_r <- sqrt(mean((rowMeans(gdat) - ture[[(obs_num-1)/4]][[h]]$ture_para_mu) ^ 2))
      
      eigen_r <- sapply(1:2, function(k){
        eigen_com <- eigen(crossprod(t(gdat - rowMeans(gdat))))[[2]][,k]
        eigen_com <- eigen_com / sqrt(mean(eigen_com ^ 2))
        sqrt(mean((eigen_com * sign(sum(eigen_com * ture[[(obs_num-1)/4]][[h]]$ture_para_eigen[,k])) - ture[[(obs_num-1)/4]][[h]]$ture_para_eigen[,k]) ^ 2))
      })
      
      median_r <- sqrt(mean((apply(gdat, c(1), median) - ture[[(obs_num-1)/4]][[h]]$ture_median) ^ 2))
      
      return(c(mu_r, eigen_r, median_r))
    }), 1, mean)
    
    return(KL)
  })
  res_KL <- c(res_KL)
  
  res_FM <- sapply(c(5, 9), function(obs_num){
    Result <- h5read(paste0("Result/Result_", n ,"_", obs_num, "_FM_", method, ".h5"), "all_matrices")
    FM <- apply(sapply(1:100, function(h) {
      gdat <- Result[,,h]
      
      mu_r <- sqrt(mean((rowMeans(gdat) - ture[[(obs_num-1)/4]][[h]]$ture_para_mu) ^ 2))
      
      eigen_r <- sapply(1:2, function(k){
        eigen_com <- eigen(crossprod(t(gdat - rowMeans(gdat))))[[2]][,k]
        eigen_com <- eigen_com / sqrt(mean(eigen_com ^ 2))
        sqrt(mean((eigen_com * sign(sum(eigen_com * ture[[(obs_num-1)/4]][[h]]$ture_para_eigen[,k])) - ture[[(obs_num-1)/4]][[h]]$ture_para_eigen[,k]) ^ 2))
      })
      
      median_r <- sqrt(mean((apply(gdat, c(1), median) - ture[[(obs_num-1)/4]][[h]]$ture_median) ^ 2))
      
      return(c(mu_r, eigen_r, median_r))
    }), 1, mean)
    
    return(FM)
  })
  res_FM <- c(res_FM)
  
  res_DM <- sapply(c(5, 9), function(obs_num){
    Result <- h5read(paste0("Result/Result_", n ,"_", obs_num, "_DM_", method, ".h5"), "all_matrices")
    DM <- apply(sapply(1:100, function(h) {
      gdat <- Result[,,h]
      
      mu_r <- sqrt(mean((rowMeans(gdat) - ture[[(obs_num-1)/4]][[h]]$ture_para_mu) ^ 2))
      
      eigen_r <- sapply(1:2, function(k){
        eigen_com <- eigen(crossprod(t(gdat - rowMeans(gdat))))[[2]][,k]
        eigen_com <- eigen_com / sqrt(mean(eigen_com ^ 2))
        sqrt(mean((eigen_com * sign(sum(eigen_com * ture[[(obs_num-1)/4]][[h]]$ture_para_eigen[,k])) - ture[[(obs_num-1)/4]][[h]]$ture_para_eigen[,k]) ^ 2))
      })
      
      median_r <- sqrt(mean((apply(gdat, c(1), median) - ture[[(obs_num-1)/4]][[h]]$ture_median) ^ 2))
      
      return(c(mu_r, eigen_r, median_r))
    }), 1, mean)
    
    return(DM)
  })
  res_DM <- c(res_DM)
  
  res_base <- sapply(c(5, 9), function(obs_num){
    
    load(paste0("Result/Result_", n ,"_", obs_num, "_KL_", method, ".rda"))
    Base <- apply(sapply(1:100, function(h) {
      
      mu_r <- sqrt(mean((Result[[h]]$mu - ture[[(obs_num-1)/4]][[h]]$ture_para_mu) ^ 2))
      
      eigen_r <- sapply(1:2, function(k){
        if(k <= ncol(Result[[h]]$phi)){
          eigen_com <- Result[[h]]$phi[,k]
          eigen_com <- eigen_com / sqrt(mean(eigen_com ^ 2))  * sqrt(mean(ture[[(obs_num-1)/4]][[h]]$ture_para_eigen[,k] ^ 2))
        }else{
          eigen_com <- rep(NA, nrow(Result[[h]]$phi))
        }
        sqrt(mean((eigen_com * sign(sum(eigen_com * ture[[(obs_num-1)/4]][[h]]$ture_para_eigen[,k])) - ture[[(obs_num-1)/4]][[h]]$ture_para_eigen[,k]) ^ 2))
      })
      
      # median_r <- sqrt(mean((apply(gdat, c(1), median) - ture_para_mu[[h]]) ^ 2))
      
      return(c(mu_r, eigen_r, NA))
    }), 1, mean, na.rm = T)
    
    return(Base)
  })
  res_base <- c(res_base)
  
  res <- rbind(res_DM, res_FM, res_Gau, res_KL, res_SFM, res_base)
  rownames(res) <- c("DSM", "FM", "GP", "KL", "SFM", "Oracle")
  xtable::xtable(res)
})
