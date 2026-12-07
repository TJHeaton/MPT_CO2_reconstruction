# This file plots the posterior in the interval surrounding the 1080-1060ka period
# We plot:
# 1) The stacked curve
# 2) The prior  calendar ages (using an ellipse)
# 3) The peeled convex hull of the posterior calendar ages in each core

# Assumes have just run the main code
out_file_name_insert <- paste(output_file_name,
                       "Detailed_Insert/Detailed_1110_to_1004ka_",
                       sep = "")
  
n_post <- nrow(f1_betapostburn)

## Coverage probability for confidence region
coverage_level <- 0.683 # (i.e. 1 sigma)
# How many points must be included in the peeled convex hull
hull_threshold_points <- coverage_level * n_post

# Select plotting range
plot_cal_age_range_detailed <- c(1004, 1116)
plot_y_range_detailed <- c(138, 378)

# Decide on size of plots (in inches)
detailed_insert_plot_width <- 7
detailed_insert_plot_height <- 5.03

# Put axis ticks every 10ka
major_cal_age_ticks <- seq(0, 
                           max(plot_cal_age_range_detailed), 
                           by = 10)

if(reverse_cal_axis) plot_cal_age_range_detailed <- rev(plot_cal_age_range_detailed)

# Determine cases to plot
plot_cases_id <- which(marine_record$cal_ka < max(plot_cal_age_range_detailed) 
                       & marine_record$cal_ka > min(plot_cal_age_range_detailed))
n_plot_cases <- length(plot_cases_id)

# Reduce the marine dataset to just the points we are going to plot
reduced_marine_cases <- marine_record[plot_cases_id,]

###################################################################
## Create plot
###################################################################

# Plot Panel A - just the prior information and the final curve

if(pdf_output) {
  pdf(paste(out_file_name_insert, "Prior.pdf", sep = ""),
      width = detailed_insert_plot_width,
      height = detailed_insert_plot_height)
} else {
  png(paste(out_file_name_insert, "Prior.png", sep = ""),
      width = detailed_insert_plot_width,
      height = detailed_insert_plot_height,
      units = "in", res = 480)
}


par(mar = c(4, 4, 0.3, 2) + 0.1, 
    las = 1)

# Plot the curve and the raw data
plot(marine_record$cal_ka, marine_record$CO2_obs,
     col = plot_col_list_cores[marine_record$core_id],
     pch = 19, cex = 0.3,
     xaxt = "n",
     xlim = plot_cal_age_range_detailed, xaxs = "i",
     ylim = plot_y_range_detailed, yaxs = "i",
     type = "n",
     xlab = "Calendar Age (ka)",
     ylab = expression("pCO"[2]))
axis(side=1, at=major_cal_age_ticks, labels = TRUE)

# Create some smaller x-axis and y-axis ticks
cal_age_ticks <- seq(0, max(plot_cal_age_range_curve), by = 2)
co2_ticks <- seq(0, round(max(plot_y_range_curve), -1) + 10, by = 10)

# Overlay the final curve
lines(t_grid_ka, f1_est_mean)
polygon(c(t_grid_ka, rev(t_grid_ka)),
        c(f1_est_ub, rev(f1_est_lb)),
        col = grey(0.6,0.35),
        lty = 2, border = grey(0.23, 1))

# Add ellipses in appropriate colour
for(i in 1:nrow(reduced_marine_cases))  {
  case_ellipse <- ellipse(0, 
                          scale=c(reduced_marine_cases$cal_sigma_ka[i], 
                                  reduced_marine_cases$CO2_sigma[i]),
                          centre=c(reduced_marine_cases$cal_ka[i],
                                   reduced_marine_cases$CO2_obs[i]),
                          level = coverage_level)
  lines(case_ellipse, 
        lty=1, 
        lwd = 1.1, 
        col = plot_col_list_cores[reduced_marine_cases$core_id[i]])
  # Plot segments with 1 sigma intervals
  segments(reduced_marine_cases$cal_ka[i] - reduced_marine_cases$cal_sigma_ka[i],
           reduced_marine_cases$CO2_obs[i],
           reduced_marine_cases$cal_ka[i] + reduced_marine_cases$cal_sigma_ka[i],
           reduced_marine_cases$CO2_obs[i]) 
  segments(reduced_marine_cases$cal_ka[i],
           reduced_marine_cases$CO2_obs[i] - reduced_marine_cases$CO2_sigma[i],
           reduced_marine_cases$cal_ka[i],
           reduced_marine_cases$CO2_obs[i] + reduced_marine_cases$CO2_sigma[i])
}

# Add smaller ticks
axis(side=1, at=cal_age_ticks, labels = FALSE, lwd = 0.5, tck = -0.015)
axis(side=2, at=co2_ticks, labels = FALSE, lwd = 0.5, tck = -0.015)

# Add panel label
mtext(LETTERS[1], side = 3, adj = 0.01, cex = 1.2, font = 2,
      line = 3.4/3 * (-1), outer = FALSE)


legend("topright",
       legend = levels(marine_record$core_id),
       col = plot_col_list_cores,
       pch = 19,
       cex = 0.8)


legend("bottomleft", col = c("black", grey(0.23, 1)), bty = "o",
       lty = c(1, 0), lwd = c(1,0), pch = c(NA, 22),
       pt.bg = c(NA, grey(0.6,0.35)),
       pt.cex = 2, 
       legend = c(expression(paste("Marine CO"[2], " stack")), 
                  "95% CI"))

dev.off()




#####################################################################
## Now panel B with the posterior peeled convex hulls shown too

if(pdf_output) {
  pdf(paste(out_file_name_insert, "Posterior.pdf", sep = ""),
      width = detailed_insert_plot_width,
      height = detailed_insert_plot_height)
} else {
  png(paste(out_file_name_insert, "Posterior.png", sep = ""),
      width = detailed_insert_plot_width,
      height = detailed_insert_plot_height,
      units = "in", 
      res = 480)
}

par(mar = c(4, 4, 0.3, 2) + 0.1, las = 1)

# Plot the curve and the raw data
plot(marine_record$cal_ka, marine_record$CO2_obs,
     col = plot_col_list_cores[marine_record$core_id],
     pch = 19, cex = 0.3,
     xaxt = "n",
     xlim = plot_cal_age_range_detailed, xaxs = "i",
     ylim = plot_y_range_detailed, yaxs = "i",
     type = "n",
     xlab = "Calendar Age (ka)",
     ylab = expression("pCO"[2]))
axis(side=1, at=major_cal_age_ticks, labels = TRUE)

# Overlay the final curve
lines(t_grid_ka, f1_est_mean)
polygon(c(t_grid_ka, rev(t_grid_ka)),
        c(f1_est_ub, rev(f1_est_lb)),
        col = grey(0.6,0.35),
        lty = 2, border = grey(0.23, 1))

# Add ellipses in appropriate colour
for(i in 1:nrow(reduced_marine_cases))  {
  case_ellipse <- ellipse(0, 
                          scale=c(reduced_marine_cases$cal_sigma_ka[i], 
                                  reduced_marine_cases$CO2_sigma[i]),
                          centre=c(reduced_marine_cases$cal_ka[i],
                                   reduced_marine_cases$CO2_obs[i]),
                          level = coverage_level)
  lines(case_ellipse, 
        lty=1, 
        lwd = 1.1, 
        col = plot_col_list_cores[reduced_marine_cases$core_id[i]])
  # Plot segments with 1 sigma intervals
  segments(reduced_marine_cases$cal_ka[i] - reduced_marine_cases$cal_sigma_ka[i],
           reduced_marine_cases$CO2_obs[i],
           reduced_marine_cases$cal_ka[i] + reduced_marine_cases$cal_sigma_ka[i],
           reduced_marine_cases$CO2_obs[i]) 
  segments(reduced_marine_cases$cal_ka[i],
           reduced_marine_cases$CO2_obs[i] - reduced_marine_cases$CO2_sigma[i],
           reduced_marine_cases$cal_ka[i],
           reduced_marine_cases$CO2_obs[i] + reduced_marine_cases$CO2_sigma[i])
}

# Add smaller ticks
axis(side=1, at=cal_age_ticks, labels = FALSE, lwd = 0.5, tck = -0.015)
axis(side=2, at=co2_ticks, labels = FALSE, lwd = 0.5, tck = -0.015)

# Add panel label
mtext(LETTERS[2], side = 3, adj = 0.01, cex = 1.2, font = 2,
      line = 3.4/3 * (-1), outer = FALSE)


legend("topright",
       legend = levels(marine_record$core_id),
       col = plot_col_list_cores,
       pch = 19,
       cex = 0.8)


legend("bottomleft", col = c("black", grey(0.23, 1)), bty = "o",
       lty = c(1, 0), lwd = c(1,0), pch = c(NA, 22),
       pt.bg = c(NA, grey(0.6,0.35)),
       pt.cex = 2, 
       legend = c(expression(paste("Marine CO"[2], " stack")), 
                  "95% CI"))

#############################################################
# Now show the posterior peeled hull of chosen cases
posterior_thetas_post_burn <- f1_theta[n_burn:n_MCMC_iter, plot_cases_id]
f1_est_at_theta <- matrix(NA, nrow = n_post, ncol = n_plot_cases)

# Calculate the value for the curve for each theta 
for(i in 1:n_post) {
  B_grid_at_theta <- splineDesign(ext_knots, posterior_thetas_post_burn[i,], sparse = TRUE)
  f1_est_at_theta[i,] <- as.vector(B_grid_at_theta %*% f1_betapostburn[i,])
}

# Add back in the shift in CO2 made at start so mean is zero
f1_est_at_theta <- f1_est_at_theta + y_shift_co2
posterior_thetas_post_burn <- posterior_thetas_post_burn * scalefac_time

# Change calendar age thetas to ka scale
posterior_thetas_post_burn <- posterior_thetas_post_burn/1000

# Now work out the peeled hull
cat("\nPlotting the posterior peeled convex hulls:\n")
for (i in 1:n_plot_cases)
{
  peeled_posterior <- cbind(posterior_thetas_post_burn[,i],
                                  f1_est_at_theta[,i])
  while(dim(peeled_posterior)[1] > hull_threshold_points)
  {
    convex_hull <- chull(peeled_posterior)
    peeled_posterior  <- peeled_posterior[-convex_hull,] # Remove convex hull to peel
  }
  
  convex_hull <- chull(peeled_posterior)
  convex_hull <- c(convex_hull , convex_hull[1]) # Join back up to start
  lines(peeled_posterior[convex_hull, ], col="blue")
  
  # A simple check to see that the code is running
  if((i %% 10) == 0) cat(".")
}

dev.off()




