# Fit individual splines with each core_id in turn

# The master code (to fit to an individual marine core) is found in:
# R/Individual_Core_CO2_Estimate_Cosmoothed_Errors_in_Variables.R
# This just cycles through the cores and creates the plots

for(core_id_to_use in 1:5) {
  cat("\n Core:", core_id_to_use, "\n")
  source("R/Individual_Core_CO2_Estimate_Cosmoothed_Errors_in_Variables.R")
  rm(list = ls()) # Clear variables
  gc() # Clear memory
}
