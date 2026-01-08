# Package
library(SpatialGEV)
library(fields)
library(mvtnorm)
library(MASS)
library(mgcv)
library(deSolve)
library(fda)
library(tidyr)
library(ggplot2)
library(fdapace)
library(energy)
library(dplyr)
library(refund)
library(Matrix)
library(transport)
library(dplyr)
library(data.table)
library(mnormt)
library(igraph)
library(copula)
library(mboost)

# Data Generation
data_gen_fun <- function(basis_num, n, obs_num, method = "Gaussian"){
  
  time_grid <- seq(0, 1, length.out = 50)
  basis <- bs(time_grid, degree = 3, intercept = T, Boundary.knots = c(0, 1))
  Eigenbasis <- (fourier(time_grid, nbasis = basis_num + 5)[,2:(basis_num + 3)])[,1:basis_num]
  
  if(method == "Gaussian"){
    mu <- c(basis %*% rnorm(4, 0, 1))
    main <- sqrt(mean(mu ^ 2))
    sigma <- main * exp(((basis_num):1 - 20) / 2)
    a <- sapply(1:basis_num, function(k) rnorm(n, 0, sigma[k]))
    cov_mat <- Eigenbasis %*% diag(sigma ^ 2) %*% t(Eigenbasis)
    
    obs_dat <- lapply(1:n, function(i){
      time_num <- sample((obs_num - 3):(obs_num + 1), 1)
      time <- sort(sample(time_grid, time_num))
      time_mark <- sapply(1:time_num, function(k) which.min(abs(time_grid - time[k])))
      obs_point <- mu[time_mark] + (Eigenbasis %*% a[i,])[time_mark]
      return(list(time = time, obs = obs_point))
    })
  }else{
    mu <- c(basis %*% rnorm(4, 0, 1))
    main <- sqrt(mean(mu ^ 2))
    sigma <- main * exp(((basis_num):1 - 20) / 2)
    a <- sapply(1:basis_num, function(k) rnorm(n, 0, sigma[k]))
    cov_mat <- Eigenbasis %*% diag(sigma ^ 2) %*% t(Eigenbasis)
    
    obs_dat <- lapply(1:n, function(i){
      time_num <- sample((obs_num - 3):(obs_num + 1), 1)
      time <- sort(sample(time_grid, time_num))
      time_mark <- sapply(1:time_num, function(k) which.min(abs(time_grid - time[k])))
      obs_point <- qgamma(pnorm(c(mvtnorm::rmvnorm(1, mean = mu, sigma = cov_mat)), mu, sqrt(diag(cov_mat))), 0.5, 1)[time_mark]
      return(list(time = time, obs = obs_point))
    })
  }
  
  obs_dat_plot <- cbind(obs_dat[[1]]$time, obs_dat[[1]]$obs, rep(1, length(obs_dat[[1]]$obs)))
  for(i in 2:n){
    obs_dat_plot <- rbind(obs_dat_plot, cbind(obs_dat[[i]]$time, obs_dat[[i]]$obs, rep(i, length(obs_dat[[i]]$obs))))
  }
  obs_dat_plot <- as.data.frame(obs_dat_plot)
  colnames(obs_dat_plot) <- c("Time", "Obse", "Subject")
  obs_dat_plot$Subject <- factor(obs_dat_plot$Subject)
  
  p <- ggplot(obs_dat_plot) +
    geom_line(aes(x = Time, y = Obse, colour = Subject), size = 0.8) +
    labs(x = "", y = "",
         title = "",
         colour = "", fill = "", linetype = "") +
    theme_bw(base_family = "Times") +
    theme(panel.grid.major = element_blank(),   # Remove major grid lines
          panel.grid.minor = element_blank(),   # Remove minor grid lines
          legend.position = "none",
          panel.border = element_blank(),
          element_text(size = 30),
          plot.title = element_text(hjust = 0.5),
          axis.text.x = element_text(angle = 0))
  # print(p)
  
  return(list(obs_dat = obs_dat,
              basis = Eigenbasis,
              a = a,
              mu = mu,
              basis_num = basis_num,
              n = n,
              sigma = sigma,
              time_grid = time_grid,
              p = p,
              cov_mat = cov_mat
  ))
}

Copula_est <- function(time_grid, dat, model, nu = NULL, acceleration = F){
  
  n <- length(dat)
  mark <- 1:n
  
  time_dat <- unlist(sapply(mark, function(i) dat[[i]]$time))
  obs_dat <- unlist(sapply(mark, function(i) dat[[i]]$obs))
  sam_mark <- unlist(sapply(mark, function(i) rep(i, length(dat[[i]]$obs))))
  
  inver_data <- invert_flow(y = obs_dat, time = time_dat, model, nsteps = 50)
  
  if(is.null(nu) == T){
    Ldat <- lapply(mark, function(i){
      y <- inver_data[which(sam_mark == i)]
      return(list(obs = y[is.finite(y)], time = dat[[i]]$time[is.finite(y)]))
    })
  }else{
    Ldat <- lapply(mark, function(i){
      y <- pnorm(inver_data[which(sam_mark == i)])
      mark <- which((y <= 1 - 10 ^ (-5)) * (y >= 10 ^ (-5)) == 1)
      y[mark] <- qt(y[mark], df = nu) * sqrt((nu - 2) / nu)
      y[-mark] <- NA
      return(list(obs = y[is.finite(y)], time = dat[[i]]$time[is.finite(y)]))
    })
  }
  
  Y <- matrix(NA, n, length(time_grid))
  for(i in 1:n){
    if(length(Ldat[[i]]$time) != 0){
      mark <- sapply(1:length(Ldat[[i]]$time), function(h) which.min(abs(Ldat[[i]]$time[h] - time_grid)))
      Y[i,mark] <- Ldat[[i]]$obs
    }
  }
  
  if(acceleration == T){
    cov_mat <- estimate_surface(Y = Y, argvals = time_grid, makePD = T, corr = F, acceleration = T)
  }else{
    cov_mat <- estimate_surface(Y = Y, argvals = time_grid, makePD = T, corr = F)
  }
  
  cov_mat <- cov_mat / sqrt(outer(diag(cov_mat), diag(cov_mat)))
  
  return(cov_mat)
}

# Smooth surface
estimate_surface <- function(Y, argvals, makePD = FALSE, corr = F, nbasis = 10, acceleration = F) {
  
  # Dimensions
  I <- nrow(Y)
  D <- ncol(Y)
  
  # Precompute total size
  sizes <- sapply(1:I, function(i) {
    k <- sum(!is.na(Y[i, ]))
    k * k
  })
  N <- sum(sizes)
  
  row.vec <- numeric(N)
  col.vec <- numeric(N)
  G0.vec  <- numeric(N)
  weight  <- numeric(N)
  
  pos <- 1
  
  for (i in 1:I) {
    obs <- which(!is.na(Y[i, ]))
    k <- length(obs)
    if (k == 0) next
    
    idx <- pos:(pos + k*k - 1)
    
    # fill vectors
    row.vec[idx] <- rep(argvals[obs], each = k)
    col.vec[idx] <- rep(argvals[obs], k)
    
    temp <- tcrossprod(Y[i, obs])
    G0.vec[idx] <- as.vector(temp)
    
    weight[idx] <- 1 / (k*k)
    
    pos <- pos + k*k
  }
  
  # Create a prediction grid for the GAM smoothing
  row.vec.pred <- rep(argvals, each = D)
  col.vec.pred <- rep(argvals, D)
  
  # Fit a GAM with a tensor product spline using the vectorized covariance data
  if(acceleration == F){
    gam_fit <- gam(G0.vec ~ te(row.vec, col.vec, k = nbasis), weights = weight, family = gaussian(), method = "REML")
  }else{
    gam_fit <- bam(G0.vec ~ te(row.vec, col.vec, k = nbasis), weights = weight, family = gaussian(), method = "fREML", 
                   nthreads = max(1L, parallel::detectCores(logical = TRUE) - 1L), 
                   discrete = T, gc.level = 0)
  }
  
  # Predict the smoothed covariance surface over the grid
  pred_vals <- predict(gam_fit, newdata = data.frame(row.vec = row.vec.pred, 
                                                     col.vec = col.vec.pred))
  covmat <- matrix(pred_vals, D, D)
  
  # Enforce symmetry by averaging with its transpose
  covmat <- (covmat + t(covmat)) / 2
  
  # Optionally enforce positive semidefiniteness using nearPD
  if (makePD) {
    if(corr == F){
      covmat <- as.matrix(nearPD(covmat, corr = F, keepDiag = FALSE, 
                                 do2eigen = TRUE, trace = F)$mat)
    }else{
      covmat <- as.matrix(nearPD(covmat, corr = T,  maxit  = 500, keepDiag = FALSE, 
                                 do2eigen = TRUE, trace = F)$mat)
    }
  }
  
  return(covmat)
}

build_group_dt <- function(l, groups, time_mark, dat, generated_dat, H, time_grid_u,
                           obs_min, obs_max, time_grid, length_u) {
  
  mark <- groups[[l]]
  rows_list <- vector("list", length(mark))
  
  for (ii in seq_along(mark)) {
    i  <- mark[[ii]]
    tm <- time_mark[[i]]
    K  <- length(tm)
    if (!K) { rows_list[[ii]] <- NULL; next }
    
    current_times <- time_grid[tm]                 # length K
    current_obs   <- dat[[i]]$obs                  # length K, aligned with tm
    G <- generated_dat[, tm, drop = FALSE]         # H x K
    O <- matrix(rep(current_obs, each = H), H, K)  # H x K (column-wise constants)
    
    Delta <- O - G                                 # H x K
    gvec  <- as.vector(G)                          # length H*K (col-major)
    dvec  <- as.vector(Delta)                      # length H*K
    
    # z for all u at once: HK x U; then flatten by columns (u-major)
    Z_mat <- gvec + outer(dvec, time_grid_u)
    
    rows_list[[ii]] <- data.table(
      u = rep(time_grid_u, each = H * K),
      t = rep(rep(current_times, each = H), times = length_u),
      z = as.vector(Z_mat),
      y = rep(dvec, times = length_u),             # y independent of u
      w = rep(1 / K,  H * K * length_u)            # constant within i
    )
  }
  
  dt <- rbindlist(rows_list, use.names = TRUE)
  
  z_br <- seq(max(obs_min - 5, min(dt$z)), min(obs_max + 5, max(dt$z)), length.out = 20 + 1)
  
  if (nrow(dt) == 0L) return(dt)
  
  dt[, z_bin := findInterval(z, z_br, rightmost.closed = TRUE)]
  dt <- dt[, .(
    y = mean(y),
    w = mean(w),
    z = mean(z)
  ), by = .(u, t, z_bin)]
  dt[, z_bin := NULL]
  setcolorder(dt, c("u","t","y","w","z"))
  
  dt
}

# Smooth flow matching
SFM <- function(dat, time_grid, H, batch_size = 100, basis_num = NULL, acceleration = F){
  
  if(acceleration == T){
    
    has_torch  <- requireNamespace("torch", quietly = TRUE)
    
    max_cores <- max(1L, parallel::detectCores(logical = TRUE) - 1L)
    data.table::setDTthreads(max_cores)
    
    n <- length(dat)
    
    time_mark <- lapply(seq_len(n), function(i) {
      sapply(seq_along(dat[[i]]$time), function(k)
        which.min(abs(dat[[i]]$time[k] - time_grid)))
    })
    
    obs <- unlist(lapply(dat, `[[`, "obs"))
    obs_min <- min(obs)
    obs_max <- max(obs)
    
    cov_mat <- diag(1, length(time_grid))
    
    length_u   <- 30L
    time_grid_u <- seq(0, 1, length.out = length_u)
    
    if (has_torch) {
      device <- if (torch::cuda_is_available())         # <<< MODIFIED
        torch::torch_device("cuda") else torch::torch_device("cpu")
      
      gen_tensor <- torch::torch_randn(                 # <<< MODIFIED
        c(H, length(time_grid)),
        device = device
      )
      
      generated_dat <- as.matrix(torch::as_array(gen_tensor))   # <<< MODIFIED
      
    } else {
      generated_dat <- mvtnorm::rmvnorm(
        n    = H,
        mean = rep(0, length(time_grid)),
        sigma = cov_mat
      )
    }
    
    groups <- split(seq_len(n), ceiling(seq_len(n) / batch_size))
    
    dat_fit <- parallel::mclapply(
      seq_along(groups),
      build_group_dt,
      groups = groups, time_mark = time_mark, dat = dat,
      generated_dat = generated_dat, H = H,
      time_grid_u = time_grid_u, time_grid = time_grid, length_u = length_u,
      obs_min = obs_min, obs_max = obs_max,
      mc.cores = max_cores
    )
    
    dat_fit <- data.table::rbindlist(dat_fit, use.names = TRUE)
    gc()
    
    if (length(groups) > 50L && nrow(dat_fit) > 0L) {
      z_br <- seq(
        max(obs_min - 5, min(dat_fit$z)),
        min(obs_max + 5, max(dat_fit$z)),
        length.out = 21L
      )
      
      dat_fit[, z_bin := findInterval(z, z_br, rightmost.closed = TRUE)]
      
      dat_fit <- dat_fit[, .(
        y = mean(y),
        w = mean(w),
        z = mean(z)
      ), by = .(u, t, z_bin)]
      
      dat_fit[, z_bin := NULL]
      data.table::setcolorder(dat_fit, c("u", "t", "y", "w", "z"))
    }
    
    if (is.null(basis_num)) {
      basis_num <- min(
        ceiling(mean(sapply(seq_len(n), function(i) length(time_mark[[i]])))),
        8L
      )
    }
    
    model <- mgcv::bam(
      y ~ te(u, t, z, bs = "cr", k = c(basis_num, basis_num, basis_num)),
      data = dat_fit,
      weights = w,
      family = "gaussian",
      method = "fREML",
      discrete = T,
      nthreads = max_cores,
      gc.level = 0
    )
    
    rm(dat_fit); gc()
    
    cov_matrix <- Copula_est(time_grid, dat, model, acceleration = T)
    
    list(
      Vector_field = model,
      cov_matrix  = cov_matrix
    )
    
  }else{
    n <- length(dat)
    time_mark <- lapply(1:n, function(i){
      sapply(1:length(dat[[i]]$time), function(k) which.min(abs(dat[[i]]$time[k] - time_grid)))
    })
    
    obs <- unlist(lapply(1:n, function(i){
      dat[[i]]$obs
    }))
    
    obs_min <- min(obs)
    obs_max <- max(obs)
    
    cov_mat <- diag(1, length(time_grid))
    
    length_u <- 30
    time_grid_u <- seq(0, 1, length.out = length_u)
    
    generated_dat <- mvtnorm::rmvnorm(n = H, mean = rep(0, length(time_grid)), sigma = cov_mat)
    groups <- split(1:n, ceiling((1:n) / batch_size))
    
    dat_fit <- lapply(1:length(groups), function(l){
      mark <- groups[[l]]
      rows_list <- vector("list", length(mark))
      
      for (ii in seq_along(mark)) {
        i  <- mark[[ii]]
        tm <- time_mark[[i]]
        K  <- length(tm)
        if (!K) { rows_list[[ii]] <- NULL; next }
        
        current_times <- time_grid[tm]                 # length K
        current_obs   <- dat[[i]]$obs                  # length K, aligned with tm
        G <- generated_dat[, tm, drop = FALSE]         # H x K
        O <- matrix(rep(current_obs, each = H), H, K)  # H x K (column-wise constants)
        
        Delta <- O - G                                 # H x K
        gvec  <- as.vector(G)                          # length H*K (col-major)
        dvec  <- as.vector(Delta)                      # length H*K
        
        # z for all u at once: HK x U; then flatten by columns (u-major)
        Z_mat <- gvec + outer(dvec, time_grid_u)
        
        rows_list[[ii]] <- data.table(
          u = rep(time_grid_u, each = H * K),
          t = rep(rep(current_times, each = H), times = length_u),
          z = as.vector(Z_mat),
          y = rep(dvec, times = length_u),             # y independent of u
          w = rep(1 / K,  H * K * length_u)            # constant within i
        )
      }
      
      dt <- rbindlist(rows_list, use.names = TRUE)
      
      z_br <- seq(max(obs_min - 5, min(dt$z)), min(obs_max + 5, max(dt$z)), length.out = 20 + 1)
      
      if (nrow(dt) == 0L) return(dt)
      
      dt[, z_bin := findInterval(z, z_br, rightmost.closed = TRUE)]
      dt <- dt[, .(
        y = mean(y),
        w = mean(w),
        z = mean(z)
      ), by = .(u, t, z_bin)]
      dt[, z_bin := NULL]
      setcolorder(dt, c("u","t","y","w","z"))
      
      dt
    })
    
    dat_fit <- rbindlist(dat_fit, use.names = TRUE)
    gc()
    
    if(length(groups) > 50){
      dat_fit <- as.data.frame(dat_fit)
      setDT(dat_fit)
      
      # 1. define your z‐breaks
      z_br <- seq(max(obs_min - 5, min(dt$z)), min(obs_max + 5, max(dt$z)), length.out = 20 + 1)
      
      # 2. Bin z
      dat_fit[, z_bin := findInterval(z, z_br, rightmost.closed = TRUE)]
      
      # 3. Summarize within each (u, t, z_bin)
      dat_fit <- dat_fit[, .(
        y_wmean  = mean(y),      
        w_total  = mean(w),      
        z_center = mean(z)
      ), by = .(u, t, z_bin)]
      
      dat_fit <- dat_fit[,-c(3)]
      colnames(dat_fit) <- c("u", "t", "y", "w", "z")
    }
    
    # Vector field estimation
    if(is.null(basis_num) == T){
      basis_num <- min(ceiling(mean(sapply(1:n, function(i) length(time_mark[[i]])))), 8)
      model <- mgcv::bam(
        y ~ te(u, t, z, bs = "cr", k = c(8, basis_num, basis_num)),
        data = dat_fit,
        weights = w,
        family = "gaussian",
        method = "fREML",
        discrete = T,
        gc.level = 0
      )
    }else{
      model <- mgcv::bam(
        y ~ te(u, t, z, bs = "cr", k = c(basis_num, basis_num, basis_num)),
        data = dat_fit,
        weights = w,
        family = "gaussian",
        method = "fREML",
        discrete = T,
        gc.level = 0
      )
    }
    
    rm(dat_fit)
    
    # Optionally, trigger garbage collection if needed
    gc()
    
    cov_mat <- Copula_est(time_grid, dat, model)
    
    return(
      list(
        Vector_field = model,
        cov_matrix = cov_mat
      )
    )
  }
}

SFM_T_base <- function(dat, time_grid, model, nu = NULL, acceleration){
  
  if(is.null(nu) == T){
    nu <- T_copula_est(dat, time_grid)$nu
  }
  
  cov_mat <- Copula_est(time_grid, dat, model, nu, acceleration)
  
  return(
    list(
      Vector_field = model,
      cov_matrix = cov_mat,
      nu = nu
    )
  )
}

T_copula_est <- function(dat, time_grid){
  
  n <- length(dat)
  
  smooth_dat <- t(sapply(1:n, function(i){
    return(sapply(1:length(time_grid), function(k){
      mark <- which(abs(dat[[i]]$time - time_grid[k]) <= 0.05)
      if(length(mark) != 0){
        mean(dat[[i]]$obs[mark])
      }else{
        NA
      }
    }))
  }))
  
  mark <- which(sapply(1:nrow(smooth_dat), function(i) prod(is.na(smooth_dat[i,])) != T))
  smooth_dat <- smooth_dat[mark,]
  
  # Kendall’s tau
  kendall <- matrix(NA, ncol(smooth_dat), ncol(smooth_dat))
  num_count <- matrix(NA, ncol(smooth_dat), ncol(smooth_dat))
  for(i in 2:ncol(smooth_dat)){
    for(j in 1:(i-1)){
      cor_dat <- cbind(smooth_dat[,i], smooth_dat[,j])
      cor_dat <- cor_dat[complete.cases(cor_dat),]
      num_count[i,j] <- length(cor_dat) / 2
      if(num_count[i,j] >= max(n / 5, 50)){
        kendall[i,j] <- cor(cor_dat[,1], cor_dat[,2], method = "kendall")
      }
    }
  }
  kendall[upper.tri(kendall)] <- t(kendall)[upper.tri(t(kendall))]
  diag(kendall) <- 1
  
  # Remove NA
  A <- (is.na(kendall) != T)
  g <- graph_from_adjacency_matrix(A, mode = "undirected", diag = FALSE)
  k <- clique_num(g)
  all_clqs <- largest_cliques(g)
  max_clique <- all_clqs[[1]]
  mark <- sort(as.integer(max_clique))
  
  mark <- unique(mark[sapply(1:6, function(k) which.min(abs(time_grid[mark] - 0.2 * (k-1))))])
  kendall <- kendall[mark,mark]
  R0  <- sin(pi/2 * kendall)
  
  if(length(R0) > 1){
    R0 <- as.matrix(nearPD(R0, keepDiag = T)$mat)
    par0 <- P2p(R0)
    
    # Rank transformation
    U_pobs <-sapply(mark, function(k){
      dat_k <- smooth_dat[,k]
      dat_k[is.na(dat_k) == F] <- pobs(dat_k[is.na(dat_k) == F])
      return(dat_k)
    })
    
    d <- ncol(U_pobs)
    pairs <- combn(d, 2)
    
    # Optimization
    tryCatch({
      opt <- optim(par = 30, fn = function(nu) {
        if (nu <= 2) return(Inf)   
        s <- 0
        for (k in seq_len(ncol(pairs))) {
          i <- pairs[1,k]; j <- pairs[2,k]
          cop_ij <- tCopula(param = par0[which(combn(d,2, simplify=FALSE) %>% sapply(function(p) all(p==c(i,j))))], 
                            df    = nu,
                            dim   = 2,
                            dispstr = "un")
          uij <- cbind(U_pobs[,i], U_pobs[,j])
          uij <- uij[complete.cases(uij),]
          s   <- s + sum(dCopula(uij, cop_ij, log = TRUE))
        }
        - s
      },
      method = "BFGS"
      )
      nu <- opt$par
    }, error = function(e) {nu = NULL})
    
    if(is.null(nu) == T){
      nu <- 100
    }
    
    
  }else{
    nu <- 100
  }
  
  return(list(
    nu = nu
  ))
}

pre_FM <- function(model, input){
  as.numeric(predict(model, newdata = list(u = input[,1], t = input[,2], z = input[,3])))
}

# Invert a flow on [0,1], starting at z(1)=y and stepping backwards
invert_flow <- function(y, time, model, nsteps = 50) {
  
  d  <- length(y)
  dt <- -1 / nsteps       # negative step to go from t=1 → t=0
  z  <- y            # initialize at t=1
  t  <- 1.0
  
  for (i in seq_len(nsteps - 1)) {
    # Compute RK4 increments
    k1 <- pre_FM(model, cbind(t, time, z))
    k2 <- pre_FM(model, cbind(t + dt/2, time, z + dt/2 * k1)) 
    k3 <- pre_FM(model, cbind(t + dt/2, time, z + dt/2 * k2))   
    k4 <- pre_FM(model, cbind(t + dt, time, z + dt   * k3))    
    
    # Update state and time
    z <- z + dt / 6 * (k1 + 2*k2 + 2*k3 + k4)
    t <- t + dt
  }
  
  return(z)
}

FM_fda <- function(H, time_grid, regenerated_dat, model, nsteps = 100) {
  
  n_time <- length(time_grid)
  h_step <- 1 / nsteps  # step size
  
  # Flatten regenerated_dat into a vector (length = H * n_time)
  y0_vec <- c(regenerated_dat)
  # For each integration, replicate the corresponding tn value
  tn_vec <- rep(time_grid, each = H)
  N <- length(y0_vec)
  
  u_current <- 0
  for (i in seq_len(nsteps - 1)) {
    # k1 = f(t, y)
    input_k1 <- cbind(rep(u_current, N), tn_vec, y0_vec)
    k1 <- pre_FM(model, input_k1)
    
    # k2 = f(t + h/2, y + h/2 * k1)
    input_k2 <- cbind(rep(u_current + h_step / 2, N), tn_vec, y0_vec + (h_step / 2) * k1)
    k2 <- pre_FM(model, input_k2)
    
    # k3 = f(t + h/2, y + h/2 * k2)
    input_k3 <- cbind(rep(u_current + h_step / 2, N), tn_vec, y0_vec + (h_step / 2) * k2)
    k3 <- pre_FM(model, input_k3)
    
    # k4 = f(t + h, y + h * k3)
    input_k4 <- cbind(rep(u_current + h_step, N), tn_vec, y0_vec + h_step * k3)
    k4 <- pre_FM(model, input_k4)
    
    # RK4 update
    y0_vec <- y0_vec + (h_step / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
    
    u_current <- u_current + h_step
  }
  
  # Reshape the result back into an H x n_time matrix and transpose (n_time x H)
  generated_dat_new <- matrix(y0_vec, nrow = H, ncol = n_time)
  return(t(generated_dat_new))
}

sample_sfm <- function(time_grid, n, H_g, FM_fit, upper){
  
  generated_dat_new <- matrix(NA, length(time_grid), n)
  nu <- FM_fit$nu
  if(is.null(nu) == T){
    tryCatch({
      regenerated_dat <- mvtnorm::rmvnorm(n = H_g, mean = rep(0, length(time_grid)), sigma = FM_fit$cov_matrix)
      generated_dat_new <- FM_fda(H_g, time_grid, regenerated_dat, FM_fit$Vector_field)
    }, error = function(e) {
      # Do nothing, just catch the error and proceed
    })
    
    generated_dat_new <- sapply(1:ncol(generated_dat_new), function(k){
      generated_dat_new[is.na(generated_dat_new[,k]),k] <- upper 
      mark <-  (abs(generated_dat_new[,k]) >= upper)
      generated_dat_new[mark,k] <- NA
      return(generated_dat_new[,k])
    })
    
    mark <- which(colMeans(is.na(generated_dat_new)) <= 0)
    try_num <- 1
    while((length(mark) < H_g) & (try_num < 100)){
      try_num <- try_num + 1
      tryCatch({
        regenerated_dat <- mvtnorm::rmvnorm(n = H_g, mean = rep(0, length(time_grid)), sigma = FM_fit$cov_matrix)
        generated_dat_new_add <- FM_fda(H_g, time_grid, regenerated_dat, FM_fit$Vector_field)
        
        generated_dat_new_add <- sapply(1:ncol(generated_dat_new_add), function(k){
          generated_dat_new_add[is.na(generated_dat_new_add[,k]),k] <- upper 
          mark <-  (abs(generated_dat_new_add[,k]) >= upper)
          generated_dat_new_add[mark,k] <- NA
          return(generated_dat_new_add[,k])
        })
      }, error = function(e) {
        # Do nothing, just catch the error and proceed
      })
      generated_dat_new <- cbind(generated_dat_new[,mark], generated_dat_new_add)
      mark <- which(colMeans(is.na(generated_dat_new)) <= 0)
    }
    gc()
    generated_dat_new <- generated_dat_new[,sample(mark, H_g)]
    
    generated_dat_new <- sapply(1:ncol(generated_dat_new), function(k){
      generated_dat_new[is.na(generated_dat_new[,k]),k] <- upper 
      mark <-  which(abs(generated_dat_new[,k]) >= upper)
      if(sum(mark) == 0){
        generated_dat_new[,k]
      }else{
        fit <- spline(x = time_grid[-mark], 
                      y = generated_dat_new[-mark,k], method = "natural", xmin = 0, xmax = 1, xout = time_grid)
        generated_dat_new[mark,k] <- fit$y[mark]
        generated_dat_new[,k]
      }
    })
  }else{
    tryCatch({
      regenerated_dat <- qnorm(pt(rmt(n = H_g, S = FM_fit$cov_matrix, df = nu), df = nu))
      generated_dat_new <- FM_fda(H_g, time_grid, regenerated_dat, FM_fit$Vector_field)
    }, error = function(e) {
      # Do nothing, just catch the error and proceed
    })
    
    generated_dat_new <- sapply(1:ncol(generated_dat_new), function(k){
      generated_dat_new[is.na(generated_dat_new[,k]),k] <- upper 
      mark <-  (abs(generated_dat_new[,k]) >= upper)
      generated_dat_new[mark,k] <- NA
      return(generated_dat_new[,k])
    })
    
    mark <- which(colMeans(is.na(generated_dat_new)) <= 0)
    try_num <- 1
    while((length(mark) < H_g) & (try_num < 100)){
      try_num <- try_num + 1
      tryCatch({
        regenerated_dat <- qnorm(pt(rmt(n = H_g, S = FM_fit$cov_matrix, df = nu), df = nu))
        generated_dat_new_add <- FM_fda(H_g, time_grid, regenerated_dat, FM_fit$Vector_field)
        
        generated_dat_new_add <- sapply(1:ncol(generated_dat_new_add), function(k){
          generated_dat_new_add[is.na(generated_dat_new_add[,k]),k] <- upper 
          mark <-  (abs(generated_dat_new_add[,k]) >= upper)
          generated_dat_new_add[mark,k] <- NA
          return(generated_dat_new_add[,k])
        })
      }, error = function(e) {
        # Do nothing, just catch the error and proceed
      })
      generated_dat_new <- cbind(generated_dat_new[,mark], generated_dat_new_add)
      mark <- which(colMeans(is.na(generated_dat_new)) <= 0)
    }
    gc()
    generated_dat_new <- generated_dat_new[,sample(mark, H_g)]
    
    generated_dat_new <- sapply(1:ncol(generated_dat_new), function(k){
      generated_dat_new[is.na(generated_dat_new[,k]),k] <- upper 
      mark <-  which(abs(generated_dat_new[,k]) >= upper)
      if(sum(mark) == 0){
        generated_dat_new[,k]
      }else{
        fit <- spline(x = time_grid[-mark], 
                      y = generated_dat_new[-mark,k], method = "natural", xmin = 0, xmax = 1, xout = time_grid)
        generated_dat_new[mark,k] <- fit$y[mark]
        generated_dat_new[,k]
      }
    })
  }
  
  return(t(generated_dat_new))
}

# Simulation
sobolev_roughness <- function(rho, t = NULL) {
  # rho: numeric vector of function or kernel values ρ(t)
  # t: grid points. If NULL, assume equally spaced [0,1].
  n <- length(rho)
  if (is.null(t)) t <- seq(0, 1, length.out = n)
  if (length(t) != n) stop("Length of t must equal length of rho.")
  
  # Second-order finite-difference matrix (handles non-uniform grids)
  D2 <- matrix(0, n, n)
  for (i in 2:(n - 1)) {
    h1 <- t[i] - t[i - 1]
    h2 <- t[i + 1] - t[i]
    D2[i, i - 1] <-  2 / (h1 * (h1 + h2))
    D2[i, i]     <- -2 / (h1 * h2)
    D2[i, i + 1] <-  2 / (h2 * (h1 + h2))
  }
  # Boundary rows (simple one-sided differences)
  D2[1, 1:3] <- c(1, -2, 1) / (t[2] - t[1])^2
  D2[n, (n - 2):n] <- c(1, -2, 1) / (t[n] - t[n - 1])^2
  
  # Apply second-derivative operator
  rho_tt <- as.vector(D2 %*% rho)
  
  # Numerical integral of squared curvature (roughness)
  dt <- mean(diff(t))
  penalty <- sum(rho_tt^2) * dt     # ∫ |ρ''(t)|^2 dt
  return(penalty)
}

sim_fun <- function(basis_num, n, obs_num, H, H_g, seed, save_init = F, upper = NULL, method){
  
  set.seed(seed)
  
  dat_col <- data_gen_fun(basis_num, n, obs_num, method)
  dat <- dat_col$obs_dat
  
  obs <- unlist(lapply(1:n, function(i) dat[[i]]$obs))
  
  # Preparation
  time_grid <- dat_col$time_grid
  
  execution_time <- system.time({
    FM_fit <- SFM(dat, time_grid, H, basis_num = NULL)
  })
  
  gc()
  
  # Data generation
  generated_dat_new <- sample_sfm(time_grid, n, H_g, FM_fit, upper = max(abs(obs)) * 2)
  
  if(save_init == T){
    return(
      list(
        dat_col = dat_col,
        FM_fit = FM_fit,
        generated_dat_new = generated_dat_new,
        execution_time = execution_time[3]
      )
    )
  }else{
    return(
      list(
        dat_col = dat_col,
        generated_dat_new = generated_dat_new,
        execution_time = execution_time[3]
      )
    )
  }
}

sim_fun_Gau <- function(H_g, Result, seed){
  
  dat_col <- Result[[seed]]$dat_col
  dat <- dat_col$obs_dat
  
  # Preparation
  time_grid <- dat_col$time_grid
  
  # # Implementation
  execution_time <- system.time({
    n <- length(dat)
    if(n > 2000){
      mark <- sample(1:n, 2000)
    }else{
      mark <- 1:n
    }
    
    fit <- smooth.spline(x = unlist(lapply(mark, function(i) dat[[i]]$time)),
                         y = unlist(lapply(mark, function(i) dat[[i]]$obs)),
                         w = unlist(lapply(mark, function(i)
                           rep(1 / length(dat[[i]]$obs), length(dat[[i]]$obs)))),
                         all.knots = T, cv = F)
    mu <- predict(fit, x = time_grid)$y
    
    Y <- matrix(NA, n, length(time_grid))
    for(i in 1:n){
      mark <- sapply(1:length(dat[[i]]$time), function(h) which.min(abs(dat[[i]]$time[h] - time_grid)))
      Y[i,mark] <- dat[[i]]$obs - mu[mark]
    }
    
    cov_mat <- estimate_surface(Y = Y, argvals = time_grid, makePD = T)
    
  })
  
  # Data generation
  generated_dat_new <- mvtnorm::rmvnorm(n = H_g, mean = mu, sigma = cov_mat)
  gc()
  
  return(list(generated_dat_new = generated_dat_new,
              mu = mu,
              sigma = cov_mat,
              execution_time = execution_time[3]
  ))
}

sim_fun_KL <- function(H_g, Result, seed){
  
  dat_col <- Result[[seed]]$dat_col
  dat <- dat_col$obs_dat
  
  # Preparation
  time_grid <- dat_col$time_grid
  
  ## Implementation
  execution_time <- system.time({
    n <- length(dat)
    if(n > 2000){
      mark <- sample(1:n, 2000)
    }else{
      mark <- 1:n
    }
    
    fit <- smooth.spline(x = unlist(lapply(mark, function(i) dat[[i]]$time)),
                         y = unlist(lapply(mark, function(i) dat[[i]]$obs)),
                         w = unlist(lapply(mark, function(i) 
                           rep(1 / length(dat[[i]]$obs), length(dat[[i]]$obs)))),
                         all.knots = T, cv = F)
    mu <- predict(fit, x = time_grid)$y
    
    Y <- matrix(NA, n, length(time_grid))
    for(i in 1:n){
      mark <- sapply(1:length(dat[[i]]$time), function(h) which.min(abs(dat[[i]]$time[h] - time_grid)))
      Y[i,mark] <- dat[[i]]$obs - mu[mark]
    }
    
    # Avoid errors using fpca.sc. It does not affect the estimation eigenvalue and eigenfunction.
    Y_pred <- matrix(0, n, length(time_grid))
    
    fit <- fpca.sc(Y, Y.pred = Y_pred, argvals = time_grid, pve = 0.95, useSymm = T,
                   makePD = T,
                   center = F,
                   cov.est.method = 1,
                   var = F)
  })
  
  # Data generation
  generated_dat_new <- t(mu + fit$efunctions %*% t(sapply(1:fit$npc, function(k){
    rnorm(H_g, 0, sqrt(fit$evalues[k]))
  })))
  gc()
  
  return(list(generated_dat_new = generated_dat_new,
              mu = mu,
              phi = fit$efunctions,
              execution_time = execution_time[3]
  ))
}