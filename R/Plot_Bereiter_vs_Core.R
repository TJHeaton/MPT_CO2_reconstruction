# Plot the Bereiter ice core CO_2 against the individual marine cores. Specifically 

# x-axis: CO_2 of Bereiter ice core stack
# y-axis: CO_2 of individual marine cores

out_file_name_compare_ice <- paste(output_file_name,
                                   "CompareIceCore/",
                                   sep = "")
plot_width_compare_ice <- 16
plot_height_compare_ice <- 8
# For square plots 
plot_size_square <- plot_height_compare_ice

plot_width_residuals <- 8
plot_height_residuals <- 6


########## Stack Calculations

####################################################
# Scatterplot - Marine CO2 Data vs Ice Core

## Calculate the Bereiter ice core stack (by interpolation) at initial and posterior calendar ages

# Which marine data are in ice core range?
in_ice_core_range <- which(marine_record$cal_age < max(raw_ice_core_time_range) &
                             marine_record$cal_age > min(raw_ice_core_time_range))

# Store observed co2 values, initial calendar ages, and core_id of observations in ice core range
prior_cal_age_data_in_ice_range <- marine_record$cal_age[in_ice_core_range]
co2_obs_in_ice_range <- marine_record$CO2_obs[in_ice_core_range]
co2_sd_in_ice_range <- marine_record$CO2_sigma[in_ice_core_range]
core_id_in_ice_range <- marine_record$core_id[in_ice_core_range]
posterior_thetas_post_burn <- f1_theta[n_burn:n_MCMC_iter, in_ice_core_range] * scalefac_time
posterior_cal_age_data_in_ice_range <- apply(posterior_thetas_post_burn, 2, mean)

# Find the ice core CO_2 values at the initial and posterior calendar ages
ice_core_co2_initial_ages <- approx(x = raw_ice_core_obs_info$t, 
                                    y = raw_ice_core_obs_info$y,
                                    xout = prior_cal_age_data_in_ice_range)$y

ice_core_co2_posterior_ages <- approx(x = raw_ice_core_obs_info$t, 
                                      y = raw_ice_core_obs_info$y,
                                      xout = posterior_cal_age_data_in_ice_range)$y


# Select square plotting range to cover all the values
plot_range <- range(c(ice_core_co2_initial_ages, 
                      ice_core_co2_posterior_ages, 
                      co2_obs_in_ice_range), na.rm = TRUE) 


########################################################################
# Scatterplot of Ice Core (Bereiter et al. 2015) vs Marine Core CO2
########################################################################
# Plot A - Comparing ice core stack values vs observed CO2 in marine core at initial calendar age estimates 

if(pdf_output) {
  pdf(paste(out_file_name_compare_ice, "FigS12_IceCore_vs_Marine_Scatterplot.pdf", sep = ""),
      width = plot_width_compare_ice,
      height = plot_height_compare_ice)
} else {
  png(paste(out_file_name_compare_ice, "FigS12_IceCore_vs_Marine_Scatterplot.png", sep = ""),
      width = plot_width_compare_ice,
      height = plot_height_compare_ice,
      units = "in",
      res = 300)
}

# Plot the stack (evaluated at initial calendar age estimates) vs the observed values 
par(pty = "s", mfrow = c(1,2))
xlab <- bquote(atop("pCO"[2] ~ "in combined ice core stack", "at initial calendar age estimates ")) 

plot(x = ice_core_co2_initial_ages, 
     y = co2_obs_in_ice_range, 
     xlim = plot_range,
     ylim = plot_range,
     col = plot_col_list_cores[core_id_in_ice_range],
     pch = 19, cex = 0.8, las = 1,
     xlab = "",
     ylab = expression(paste("Observed pCO"[2], " in individual marine cores")))

mtext(xlab, side = 1, line = 4)

legend("bottomright",
       legend = levels(core_id_in_ice_range),
       col = plot_col_list_cores,
       pch = 19,
       cex = 0.8)

mtext(LETTERS[1], side = 3, adj = lab_adj, font = 2,
      line = 5/3 * (-1), outer = FALSE)

co2_ticks <- seq(0, round(max(plot_y_range_curve), -1) + 10, by = 10)
axis(side=1, at=co2_ticks, labels = FALSE, lwd = 0.5, tck = -0.015)
axis(side=2, at=co2_ticks, labels = FALSE, lwd = 0.5, tck = -0.015)

abline(a = 0, b = 1, col = "red", lty = 2, lwd = 2)


### Plot B - Comparing ice core Bereiter stack values vs observed at posterior mean calendar age estimates 

# Plot the stack (evaluated at posterior calendar age estimates) vs the observed values 
xlab <- bquote(atop("pCO"[2] ~ "in combined ice core stack", "at posterior calendar age estimates ")) 

plot(x = ice_core_co2_posterior_ages, 
     y = co2_obs_in_ice_range, 
     xlim = plot_range,
     ylim = plot_range,
     col = plot_col_list_cores[core_id_in_ice_range],
     pch = 19, cex = 0.8, las = 1,
     xlab = "",
     ylab = expression(paste("Observed pCO"[2], " in individual marine cores")))

mtext(xlab, side = 1, line = 4)

legend("bottomright",
       legend = levels(core_id_in_ice_range),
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


####################################################################################
## Calculate the bias between the marine measurements and the ice core stack
hist_x_lim <- c(-110,110)
hist_y_lim <- c(0,0.022) 

if(pdf_output) {
  pdf(paste(out_file_name_compare_ice, "FigS13_IceCore_Offset_Histogram_Initial_Ages.pdf", sep = ""),
      width = plot_size_square,
      height = plot_size_square)
} else {
  png(paste(out_file_name_compare_ice, "FigS13_IceCore_Offset_Histogram_Initial_Ages.png", sep = ""),
      width = plot_size_square,
      height = plot_size_square,
      units = "in",
      res = 300)
}

par(mfrow = c(1,1))

# Plot at initial calendar ages
bias_initial_ages <- ice_core_co2_initial_ages - co2_obs_in_ice_range

hist_title <- bquote(atop("Offset in pCO"[2] ~ "between ice core stack", "and observed marine data at initial calendar age estimates ")) 
hist(bias_initial_ages, 
     prob = TRUE, 
     breaks = 15,
     main = hist_title,
     xlim = hist_x_lim,
     ylim = hist_y_lim, 
     xlab = expression(paste("Observed pCO"[2], " offset (ppm)")))
mtext(LETTERS[1], side = 3, adj = lab_adj, font = 2,
      line = 5/3 * (-1), outer = FALSE)
# abline(v = 0, col = "red", lty = 2, lwd = 2)

text(65, 0.01, 
     paste("Mean Offset \n", round(mean(bias_initial_ages), 1), " ppm",
           sep = ""))

dev.off()



if(pdf_output) {
  pdf(paste(out_file_name_compare_ice, "IceCore_Offset_Histogram_Posterior_Ages.pdf", sep = ""),
      width = plot_size_square,
      height = plot_size_square)
} else {
  png(paste(out_file_name_compare_ice, "IceCore_Offset_Histogram_Posterior_Ages.png", sep = ""),
      width = plot_size_square,
      height = plot_size_square,
      units = "in",
      res = 300)
}

par(mfrow = c(1,1))

# Plot at posterior calendar ages
bias_posterior_ages <- ice_core_co2_posterior_ages - co2_obs_in_ice_range

hist_title <- bquote(atop("Offset in pCO"[2] ~ "between ice core stack", "and observed marine data at posterior calendar age estimates ")) 
hist(bias_posterior_ages, 
     prob = TRUE, 
     breaks = 15,
     main = hist_title,
     xlim = hist_x_lim,
     ylim = hist_y_lim,
     xlab = expression(paste("Observed pCO"[2], " offset (ppm)")))
mtext(LETTERS[2], side = 3, adj = lab_adj, font = 2,
      line = 5/3 * (-1), outer = FALSE)

# abline(v = 0, col = "red", lty = 2, lwd = 2)

text(65, 0.01, 
     paste("Mean Offset \n", round(mean(bias_posterior_ages, na.rm = TRUE), 1), " ppm",
           sep = ""))

dev.off()

# Calculate the mean bias (at initial and posterior calendar ages)
mean(bias_initial_ages)
mean(bias_posterior_ages, na.rm = TRUE)


### Plot the residuals between the marine data and the ice core 

Find_Ice_Core_Residuals <- function(cal_ages, co2_obs, co2_sd) {
  
  n_data <- length(cal_ages)
  
  ice_core_co2_est <- approx(x = raw_ice_core_obs_info$t, 
                             y = raw_ice_core_obs_info$y, 
                             xout = cal_ages)$y
  
  standard_residuals <- (ice_core_co2_est - co2_obs)/co2_sd 
  return(standard_residuals)
}

prior_cal_age_ice_core_resids <-  Find_Ice_Core_Residuals(cal_ages = prior_cal_age_data_in_ice_range, 
                                            co2_obs = co2_obs_in_ice_range,
                                            co2_sd = co2_sd_in_ice_range)

# Panel A - A scale location plot for the residuals
if(pdf_output) {
  pdf(paste(out_file_name_compare_ice, "FigS14A_Prior_Age_Residuals_To_Ice_Scale_Location.pdf", sep = ""),
      width = plot_width_residuals,
      height = plot_height_residuals)
} else {
  png(paste(out_file_name_compare_ice, "FigS14A_Prior_Age_Residuals_To_Ice_Scale_Location.png", sep = ""),
      width = plot_width_residuals,
      height = plot_height_residuals,
      units = "in", res = 480)
}

# Plot the scale-location plots
plot(prior_cal_age_data_in_ice_range/1000, 
     prior_cal_age_ice_core_resids,
     col = plot_col_list_cores[core_id_in_ice_range],
     pch = 19, cex = 0.8,
     xaxt = "n",
     xlim = raw_ice_core_time_range/1000, xaxs = "i",
     ylim = c(-3,3), yaxs = "i",
     type = "p",
     xlab = "Calendar Age (ka)",
     ylab = "Standardised Residuals")
axis(side=1, at=major_cal_age_ticks, labels = TRUE)

axis(side=1, at=cal_age_ticks, labels = FALSE, lwd = 0.5, tck = -0.015)
axis(side=2, at=co2_ticks, labels = FALSE, lwd = 0.5, tck = -0.015)

legend(x = c(400), y = c(-1.5),
       legend = levels(core_id_in_ice_range),
       col = plot_col_list_cores,
       pch = 19,
       cex = 0.8)

mtext(LETTERS[1], side = 3, adj = lab_adj, font = 2,
      line = 5/3 * (-1), outer = FALSE)

dev.off()


# Panel B - A qqnorm plot for the residuals
if(pdf_output) {
  pdf(paste(out_file_name_compare_ice, "FigS14B_Prior_Age_Residuals_To_Ice_QQplot.pdf", sep = ""),
      width = 7,
      height = 5.03)
} else {
  png(paste(out_file_name_compare_ice, "FigS14B_Prior_Age_Residuals_To_Ice_QQplot.png", sep = ""),
      width = 7,
      height = 5.03,
      units = "in", res = 480)
}


qqnorm(posterior_cal_age_resids)
mtext(LETTERS[2], side = 3, adj = lab_adj, font = 2,
      line = 5/3 * (-1), outer = FALSE)

dev.off()







