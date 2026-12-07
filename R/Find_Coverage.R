# This file aims to find the coverage of the data by the combined stack
# We provide the coverage for the data:
# 1) on its original timescale
# 2) at its posterior mean
# We estimate the coverage of the nominal coverage_prob% intervals

out_file_name_coverage <- paste(output_file_name,
                                "ModelChecking/",
                                sep = "")
plot_width_coverage <- 8
plot_height_coverage <- 6


# Calculate the point wise means and sd for the stack
in_stack_range <- which(marine_record$cal_age < max(stack_cal_age_range) &
                          marine_record$cal_age > min(stack_cal_age_range))

# Create some x-axis and y-axis ticks
cal_age_ticks <- seq(0, max(plot_cal_age_range_curve), by = 20) # On ka scale
major_cal_age_ticks <- seq(0, max(plot_cal_age_range_curve), by = 200)
co2_ticks <- seq(0, round(max(plot_y_range_curve), -1) + 10, by = 10)

# Store observed co2 values (and core_id) of observations in range
co2_in_range_obs <- marine_record$CO2_obs[in_stack_range]
co2_in_range_sd <- marine_record$CO2_sigma[in_stack_range]
core_id_in_range <- marine_record$core_id[in_stack_range]
  
# Find prior and posterior mean calendar ages for samples
prior_cal_age_data <- marine_record$cal_age[in_stack_range]
posterior_thetas_post_burn <- f1_theta[n_burn:n_MCMC_iter, in_stack_range] * scalefac_time
posterior_cal_age_data <- apply(posterior_thetas_post_burn, 2, mean)

# Rescale posterior calendar ages onto ka scale
posterior_cal_age_data_ka <- posterior_cal_age_data/1000

# Estimate the coverage
Find_Coverage <- function(cal_ages, 
                          co2_obs, 
                          co2_sd, 
                          nominal_coverage, 
                          inc_mean_unc = FALSE) {
  
  n_data <- length(cal_ages)
  
  stack_co2_est <- approx(x = t_grid, y = f1_est_mean, xout = cal_ages)$y
  stack_co2_sd <- approx(x = t_grid, y = f1_est_sd, xout = cal_ages)$y
  if(inc_mean_unc) { # Include uncertainty on stack
    combined_co2_sd <- sqrt(co2_sd^2 + stack_co2_sd^2)
  } else { # Just use uncertainty on data
    combined_co2_sd <- sqrt(co2_sd^2) 
  }
  
  # Now find out coverage (vector of TRUE and FALSE)
  covered <- rep(NA, length = n_data)
  sigma_coverage_multipler <- -qnorm((1-nominal_coverage)/2)
  
  covered <- (
    (co2_obs < stack_co2_est + sigma_coverage_multipler * combined_co2_sd) &
      (co2_obs > stack_co2_est - sigma_coverage_multipler * combined_co2_sd)
  )
  return(mean(covered))
}

########################################################
# With 95% nominal coverage (i.e., 2 sigma)
# Find the coverage at original calendar ages (i.e., initial age depth model)
Find_Coverage(cal_ages = prior_cal_age_data, 
              co2_obs = co2_in_range_obs, 
              co2_sd = co2_in_range_sd, 
              nominal_coverage = 0.95  
)


Find_Coverage(cal_ages = posterior_cal_age_data, 
              co2_obs = co2_in_range_obs, 
              co2_sd = co2_in_range_sd, 
              nominal_coverage = 0.95  
)

########################################################
# With 68% nominal coverage (i.e. 1 sigma)
# Find the coverage at original calendar ages (i.e., initial age depth model)
Find_Coverage(cal_ages = prior_cal_age_data, 
              co2_obs = co2_in_range_obs, 
              co2_sd = co2_in_range_sd, 
              nominal_coverage = 0.683  
)

Find_Coverage(cal_ages = posterior_cal_age_data, 
              co2_obs = co2_in_range_obs, 
              co2_sd = co2_in_range_sd, 
              nominal_coverage = 0.683 
)

#####
Find_Residuals <- function(cal_ages, co2_obs, co2_sd) {
  
  n_data <- length(cal_ages)
  
  stack_co2_est <- approx(x = t_grid, y = f1_est_mean, xout = cal_ages)$y
  
  standard_residuals <- (stack_co2_est - co2_obs)/co2_sd 
  return(standard_residuals)
}

posterior_cal_age_resids <-  Find_Residuals(cal_ages = posterior_cal_age_data, 
                                            co2_obs = co2_in_range_obs,
                                            co2_sd = co2_in_range_sd)


# Panel A - A scale location plot for the residuals
if(pdf_output) {
  pdf(paste(out_file_name_coverage, "FigS10A_Post_Residuals_to_Stack_Scale_Location.pdf", sep = ""),
      width = plot_width_coverage,
      height = plot_height_coverage)
} else {
  png(paste(out_file_name_coverage, "FigS10A_Post_Residuals_to_Stack_Scale_Location.png", sep = ""),
      width = plot_width_coverage,
      height = plot_height_coverage,
      units = "in", res = 480)
}

# Plot the scale-location plots
plot(posterior_cal_age_data_ka, posterior_cal_age_resids,
     col = plot_col_list_cores[marine_record$core_id[in_stack_range]],
     pch = 19, cex = 0.8,
     xaxt = "n",
     xlim = plot_cal_age_range_curve, xaxs = "i",
     ylim = c(-3,3), yaxs = "i",
     type = "p",
     xlab = "Calendar Age (ka)",
     ylab = "Standardised Residuals")
axis(side=1, at=major_cal_age_ticks, labels = TRUE)

axis(side=1, at=cal_age_ticks, labels = FALSE, lwd = 0.5, tck = -0.015)
axis(side=2, at=co2_ticks, labels = FALSE, lwd = 0.5, tck = -0.015)

legend(x = c(400), y = c(-1.5),
       legend = levels(marine_record$core_id),
       col = plot_col_list_cores,
       pch = 19,
       cex = 0.8)

mtext(LETTERS[1], side = 3, adj = lab_adj, font = 2,
      line = 5/3 * (-1), outer = FALSE)

dev.off()


# Panel B - A qqnorm plot for the residuals
if(pdf_output) {
  pdf(paste(out_file_name_coverage, "FigS10B_Post_Residuals_to_Stack_QQplot.pdf", sep = ""),
      width = plot_width_coverage,
      height = plot_height_coverage)
} else {
  png(paste(out_file_name_coverage, "FigS10B_Post_Residuals_to_Stack_QQplot.png", sep = ""),
      width = plot_width_coverage,
      height = plot_height_coverage,
      units = "in", res = 480)
}


qqnorm(posterior_cal_age_resids)
mtext(LETTERS[2], side = 3, adj = lab_adj, font = 2,
      line = 5/3 * (-1), outer = FALSE)

dev.off()





