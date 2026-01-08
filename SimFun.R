# Packages and functions
library(snowfall)
source("Function.R")

# Simulation
sfInit(parallel = T, cpus = 10)
sfExport("basis_num", "n", "obs_num", "H", "H_g", "method")
sfSource("Function.R")
Result <- sfLapply(seq(1, 10000, length.out = 100), sim_fun,
                   basis_num = basis_num, n = n,
                   obs_num = obs_num, H = H, H_g = H_g, method = method)

sfStop()

save(Result, file = paste0("Result/Result_", n ,"_", obs_num, "_FFM_", method, ".rda"), version = 2)
gc()