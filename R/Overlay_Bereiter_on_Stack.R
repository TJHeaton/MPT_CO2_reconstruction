# This file:
# 1) Plots the Bereiter data overlain on marine stack

out_file_name_overlay_ice <- paste(output_file_name,
                                   "CompareIceCore/",
                                   sep = "")
plot_width_overlay_ice <- 12
plot_height_overlay_ice <- 4


# Create some x-axis and y-axis ticks
cal_age_ticks <- seq(0, max(plot_cal_age_range_curve), by = 10) # On ka scale
major_cal_age_ticks <- seq(0, max(plot_cal_age_range_curve), by = 100)
co2_ticks <- seq(0, round(max(plot_y_range_curve), -1) + 10, by = 10)


if(pdf_output) {
  pdf(paste(out_file_name_overlay_ice, "FigS11_Overlay_Bereiter_on_Stack.pdf", sep = ""),
      width = plot_width_overlay_ice,
      height = plot_height_overlay_ice)
} else {
  png(paste(out_file_name_overlay_ice, "FigS11_Overlay_Bereiter_on_Stack.png", sep = ""),
      width = plot_width_overlay_ice,
      height = plot_height_overlay_ice,
      units = "in",
      res = 300)
}
par(mar = c(4, 4, 1, 2) + 0.1,
    las = 1)

# Marine Data
plot(marine_record$cal_ka, marine_record$CO2_obs,
     col = plot_col_list_cores[marine_record$core_id],
     pch = 19, cex = 0.3,
     xaxt = "n", type = "n",
     xlim = raw_ice_core_time_range/1000, xaxs = "i",
     ylim = c(100, max(plot_y_range_curve)), yaxs = "i",
     xlab = "Calendar Age (ka)",
     ylab = expression("pCO"[2]))

lines(t_grid_ka, f1_est_mean)
polygon(c(t_grid_ka, rev(t_grid_ka)),
        c(f1_est_ub, rev(f1_est_lb)),
        col = rgb(0,0,1,alpha = 0.3),
        lty = 2, border = grey(0.23, 1))
axis(side=1, at=major_cal_age_ticks, labels = TRUE)

# Add minor ticks 
axis(side=1, at=cal_age_ticks, labels = FALSE, lwd = 0.5, tck = -0.015)
axis(side=2, at=co2_ticks, labels = FALSE, lwd = 0.5, tck = -0.015)

# Overlay Bereiter data
points(raw_ice_core_obs_info$cal_ka,
       raw_ice_core_obs_info$y,
       pch = 19, cex = 0.6)

legend("topright",
       legend = expression(paste("Ice Core Data (Bereiter ", italic('et al.'), ", 2015)")),
       col = "black",
       pch = 19,
       cex = 0.8)

dev.off()




