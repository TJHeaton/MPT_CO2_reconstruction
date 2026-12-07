# Plot the combined marine CO_2 stack against the individual marine cores. Specifically 

# x-axis: CO_2 of marine stack
# y-axis: CO_2 of individual marine cores

out_file_name_scatterplot <- paste(output_file_name,
                                "Scatterplots/",
                                sep = "")
plot_width_scatterplot <- 16
plot_height_scatterplot <- 8


########## Stack Calculations

#######################################################################
## Calculate the marine stack at the initial calendar ages estimates
t_grid_obs_ages <- prior_cal_age_data / scalefac_time
B_grid_obs_ages <- splineDesign(ext_knots, t_grid_obs_ages, sparse = TRUE)
f1_betapostburn <- f1_beta[n_burn:n_MCMC_iter,]
f1_est_obs_ages <- B_grid_obs_ages %*% t(f1_betapostburn)

# Rescale (according to initial adjustments)
t_grid_obs_ages <- t_grid_obs_ages * scalefac_time # Rescaled time
f1_est_obs_ages <-f1_est_obs_ages + y_shift_co2 # Add back in initial shift to CO2
stack_obs_ages_mean <- apply(f1_est_obs_ages, 1, mean)

## Calculate marine stack at posterior calendar ages
t_grid_posterior_ages <- posterior_cal_age_data / scalefac_time
B_grid_posterior_ages <- splineDesign(ext_knots, t_grid_posterior_ages, sparse = TRUE)
f1_betapostburn <- f1_beta[n_burn:n_MCMC_iter,]
f1_est_posterior_ages <- B_grid_posterior_ages %*% t(f1_betapostburn)

# Rescale (according to initial adjustments)
t_grid_posterior_ages <- t_grid_posterior_ages * scalefac_time # Rescaled time
f1_est_posterior_ages <- f1_est_posterior_ages + y_shift_co2 # Add back in initial shift to CO2
stack_posterior_ages_mean <- apply(f1_est_posterior_ages, 1, mean)
########################################################################

# Select square plotting range to cover all the values
plot_range <- range(c(stack_obs_ages_mean, stack_posterior_ages_mean, co2_in_range_obs)) 




########################################################################
# Plot 1: Marine Stack vs Marine Core
########################################################################
# Plot A - Comparing stack values vs observed at initial calendar age estimates 

if(pdf_output) {
  pdf(paste(out_file_name_scatterplot, "FigS9_Stack_vs_Core_Scatterplot.pdf", sep = ""),
      width = plot_width_scatterplot,
      height = plot_height_scatterplot)
} else {
  png(paste(out_file_name_scatterplot, "FigS9_Stack_vs_Core_Scatterplot.png", sep = ""),
      width = plot_width_scatterplot,
      height = plot_height_scatterplot,
      units = "in",
      res = 300)
}

# Plot the stack (evaluated at initial calendar age estimates) vs the observed values 
par(pty = "s", mfrow = c(1,2))
xlab <- bquote(atop("Estimated mean pCO"[2] ~ "in combined marine stack", "at initial calendar age estimates ")) 

plot(x = stack_obs_ages_mean, 
     y = co2_in_range_obs, 
     xlim = plot_range,
     ylim = plot_range,
     col = plot_col_list_cores[core_id_in_range],
     pch = 19, cex = 0.8, las = 1,
     xlab = "",
     ylab = expression(paste("Observed pCO"[2], " in individual marine cores")))

mtext(xlab, side = 1, line = 4)

legend("bottomright",
       legend = levels(core_id_in_range),
       col = plot_col_list_cores,
       pch = 19,
       cex = 0.8)

mtext(LETTERS[1], side = 3, adj = lab_adj, font = 2,
      line = 5/3 * (-1), outer = FALSE)

co2_ticks <- seq(0, round(max(plot_y_range_curve), -1) + 10, by = 10)
axis(side=1, at=co2_ticks, labels = FALSE, lwd = 0.5, tck = -0.015)
axis(side=2, at=co2_ticks, labels = FALSE, lwd = 0.5, tck = -0.015)

abline(a = 0, b = 1, col = "red", lty = 2, lwd = 2)


### Plot B - Comparing stack values vs observed at posterior mean calendar age estimates 

# Plot the stack (evaluated at posterior calendar age estimates) vs the observed values 
xlab <- bquote(atop("Estimated mean pCO"[2] ~ "in combined marine stack", "at posterior calendar age estimates ")) 

plot(x = stack_posterior_ages_mean, 
     y = co2_in_range_obs, 
     xlim = plot_range,
     ylim = plot_range,
     col = plot_col_list_cores[core_id_in_range],
     pch = 19, cex = 0.8, las = 1,
     xlab = "",
     ylab = expression(paste("Observed pCO"[2], " in individual marine cores")))

mtext(xlab, side = 1, line = 4)

legend("bottomright",
       legend = levels(core_id_in_range),
       col = plot_col_list_cores,
       pch = 19,
       cex = 0.8)

mtext(LETTERS[2], side = 3, adj = lab_adj, font = 2,
      line = 5/3 * (-1), outer = FALSE)

co2_ticks <- seq(0, round(max(plot_y_range_curve), -1) + 10, by = 10)
axis(side=1, at=co2_ticks, labels = FALSE, lwd = 0.5, tck = -0.015)
axis(side=2, at=co2_ticks, labels = FALSE, lwd = 0.5, tck = -0.015)

abline(a = 0, b = 1, col = "red", lty = 2, lwd = 2)

dev.off()


