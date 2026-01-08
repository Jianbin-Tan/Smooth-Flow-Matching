# Packages and functions
library(snowfall)
source("Function.R")

# Simulation
sfInit(parallel = T, cpus = 40)
sfExport("Result", "H_g")
sfSource("Function.R")
Result <- sfLapply(seq(1, 100, length.out = 100), sim_fun_Gau,
                   Result = Result, H_g = H_g)

sfStop()

save(Result, file = paste0("Result/Result_", n ,"_", obs_num, "_", "Gau_", method, ".rda"), version = 2)
rm(Result)
gc()