# Performs co-smoothing, using splines, of:

# 1) Marine core CO2 records (which extend from 0 - 1500 ka BP)

# This data is observed subject to errors-in-variables on calendar axis
# Calendar Age t ~ N(theta, sd = tau)
# CO2 y ~ N(f(theta), sd = sigma)
# We estimate uncertainty tau from fitting recent section to ice cores (done in separate 001_Estimate_Cal_Age_Uncertainty_Marine_Cores.R analysis) as
marine_core_calendar_tau <- 3600


# 2) Ice core CO2 record (which extends from 0 - 800 ka BP)
# Assumed observed exactly - used to cosmooth and inform on roughness

# To allow even co-smoothing, we have reflected the ice core record
# to enable it to extend over the same time period as the marine CO2 record

## Additional notes:
## Plotting is done on the ka scale

########################################################

# Libraries and files with base functions
library(fda)
library(mvtnorm)
library(Matrix)
library(mvnfast)
library(colorspace)
library(ellipse)
source("R/Errors_in_Variables_Functions.R")

###########
# Setting parameters
set.seed(14)

# Number of MCMC iterations
n_MCMC_iter <- 50000
n_burn <- floor(n_MCMC_iter/2)

# The range over which we calculate the stack (in yrs)
stack_cal_age_range <- c(1350000,0)

#######
# Plotting variables
reverse_cal_axis <- FALSE # TRUE: Oldest on plot LHS
plot_width <- 12
plot_height <- 8
lab_adj <- 0.02
pdf_output <- FALSE # TRUE: pdf plots; FALSE: png plots 
restrict_plotting_cal_age_range <- TRUE # Flag: FALSE - shows all data; TRUE uses stack_plotting_range above
output_file_name <- "output/Marine_CO2_Stack/All_Cores_Combined_CO2_Stack/"

#####################################################
## Model parameters

# Choose prior parameters for spline smoothing parameter lambda
# Mean is Alam * Blam as here Blam is scale
Alam <- 1
Blam <- 50000

## Decide upon the number of knots
num_knots <- 200
spline_order <- 4 # i.e. cubic
num_basis <- num_knots + spline_order - 2

# Rescaling of calendar time to make numerical computations more robust 
scalefac_time <- 100 # e.g. if 100 then cal_age -> cal_age/100 (so centuries)


######################################################
#### Read in marine CO2 data
# Decide upon which cores to use in the estimation
marine_cores_to_use <- c("MD2896+MD2897", 
                         "ODP1144", 
                         "ODP871", 
                         "ODP999", 
                         "U1476")
marine_cores_to_use <- marine_cores_to_use[1:5]

marine_record_raw <- read.csv("data/Nuber_Marine_Core_CO2_Data.csv",
                             header = TRUE)

# Create simplified data (make assumption 95% CI are symmetric and relate to 2 sigma)
marine_record <- data.frame(
  core_id = marine_record_raw$Core.ID,
  CO2_obs = marine_record_raw$pCO2.reconstructed.from.d11B..ppm...inlcudes.core.disequilibrium,
  CO2_sigma = 1/4 *( marine_record_raw$upper.95.percentile..ppm. - marine_record_raw$lower.95.percentile..ppm.),
  cal_age = 1000 * marine_record_raw$Age..ka.,
  cal_sigma = 1000 * marine_record_raw$estimated.uncertainty..ka.
)

# Set uncertainty on calendar age to specific value of tau estimated
marine_record$cal_sigma <- marine_core_calendar_tau

# Drop NAs and tidy up
marine_record <- marine_record[!is.na(marine_record$CO2_obs),]
rm(marine_record_raw)

# Make core ID a factor variable
marine_record$core_id <- as.factor(marine_record$core_id)
names(marine_record)

# Find number of distinct cores
n_cores <- length(unique(marine_record$core_id))
plot_col_list_cores <- rainbow_hcl(n_cores) # Colour palette for cores

# Reduce to specific cores you want to use
marine_record <- marine_record[marine_record$core_id %in% marine_cores_to_use,]

marine_core_time_range <- range(marine_record$cal_age)

#############
#### Read in ice core record and reflect so same calendar span as marine cores 

# Read in ice core data
ice_core_record <- read.csv("Data/Bereiter2015_icecoreCO2.csv", header = TRUE,
                            skip = 4)
# Only use cal yr and CO2 columns (others are just kyr and Myr)

ice_core_record <- ice_core_record[, c(1, 4, 5)]
names(ice_core_record) <- c("calendar_age",
                            "CO2_obs_ppmv",
                            "CO2_sigma_ppmv")

# Create f_exact_time_obs_info containing reference ice core data
raw_ice_core_obs_info <- data.frame(
  t = ice_core_record$calendar_age,
  y = ice_core_record$CO2_obs_ppmv,
  sdy = ice_core_record$CO2_sigma_ppmv
)

raw_ice_core_time_range <- range(raw_ice_core_obs_info$t)

# Now reflect (around oldest time) so that the ice core record length matches the marine core record
n_raw_ice_core_obs <- dim(raw_ice_core_obs_info)[1]
reflected_ice_core_obs_info <- raw_ice_core_obs_info[(n_raw_ice_core_obs-1):1,] # Do not include last value twice
# Adjust times so reflected around oldest time
reflected_ice_core_obs_info$t <- 2 * max(raw_ice_core_time_range) - reflected_ice_core_obs_info$t

#### Create pseudo/extended ice core record (by merging raw and reflected)
extended_ice_core_obs_info <- rbind(raw_ice_core_obs_info,
                                    reflected_ice_core_obs_info)

# Remove values from pseudo ice core that are outside of the maximum calendar age range of the marine cores
in_marine_core_time_range <- which(extended_ice_core_obs_info$t < max(marine_core_time_range))
extended_ice_core_obs_info <- extended_ice_core_obs_info[in_marine_core_time_range,]


##########
# Plot final extended ice core record

# Create initial plot of data
par(mfrow = c(2,1), 
    mar = c(4, 4, 1, 2) + 0.1)

plot_y_range <- range(c(extended_ice_core_obs_info$y, marine_record$CO2_obs))

if(reverse_cal_axis) { # Plot in ka
  cal_axis_limits <- rev(marine_core_time_range)/1000 
} else {
  cal_axis_limits <- marine_core_time_range/1000 
}

# Marine CO2 observations
plot(marine_record$cal_age/1000, marine_record$CO2_obs,
     col = plot_col_list_cores[marine_record$core_id],
     pch = 19, cex = 0.3,
     xlim = cal_axis_limits, xaxs = "i",
     ylim = plot_y_range, yaxs = "i",
     xlab = "Calendar Age (ka)",
     ylab = expression("pCO"[2]))
segments(x0 = marine_record$cal_age/1000,
         y0 = marine_record$CO2_obs + marine_record$CO2_sig,
         y1 = marine_record$CO2_obs - marine_record$CO2_sig,
         col = plot_col_list_cores[marine_record$core_id])
legend("topright",
       legend = levels(marine_record$core_id),
       col = plot_col_list_cores,
       pch = 19,
       cex = 0.4)

# Extended (by reflection) ice core  CO2 record
plot(extended_ice_core_obs_info$t/1000, extended_ice_core_obs_info$y,
     pch = 19, cex = 0.3,
     xlim = cal_axis_limits, xaxs = "i",
     ylim = plot_y_range, yaxs = "i",
     xlab = "Calendar Age (ka)",
     ylab = expression("pCO"[2]))


##########################################################
# Create variables for co-smoothed regression

# The errors-in-variables regression and observations 
# Function 1 - marine cores
f1_times_obs <- marine_record$cal_age # Observed subject to noise
f1_times_obs_sd <- marine_record$cal_sigma
f1_obs <- marine_record$CO2_obs
f1_obs_sd <- marine_record$CO2_sigma

# The NONE errors-in-variables regression and observations 
# Function 2 - ice cores
f2_times <- extended_ice_core_obs_info$t # Exact/true (and not observed subject to noise)
f2_obs <- extended_ice_core_obs_info$y
f2_obs_sd <- extended_ice_core_obs_info$sdy

#####################################################################
# Rescale functions f1 and f2 so calculations are numerically more robust
# 1 - Rescale calendar axis from x yrs to (x/scale_fac) scale_fac yrs
# 2 - Shift y axis so mean is zero 

f1_times_obs <- f1_times_obs/scalefac_time
f1_times_obs_sd <- f1_times_obs_sd/scalefac_time

f2_times <- f2_times/scalefac_time 
# No uncertainty to rescale for f2 as calendar ages exact

# Shift the CO2 values so the mean is zero
y_shift_co2 <- mean(f1_obs)
f1_obs <- f1_obs - y_shift_co2
f2_obs <- f2_obs - y_shift_co2

###
n1_obs <- length(f1_obs)
n2_obs <- length(f2_obs)
range_times <- range(c(f1_times_obs, f2_times))


###############################
# Fit a spline curve to both
###############################

# Create the B-spline basis based upon the knots

# Choose knot locations (spaced evenly along range)
knots <- seq(from = min(range_times), 
             to = max(range_times), 
             length = num_knots)
knots <- sort(knots)

# IMPORTANT: Extend the boundary knots outside the range of the data (else code will crash)
knots[1] <- knots[1] - 0.1
knots[num_knots] <- knots[num_knots] + 0.1
ext_knots <-  c(rep(knots[1], spline_order-1), knots, rep(knots[num_knots], spline_order-1)) # For use to speed up in splinedes

Bspl.basis <- create.bspline.basis(knots, norder = spline_order)
# Now let us work out the penalty matrix for these splines
D <- B_penmat <- bsplinepen(Bspl.basis)
age_bounds <- range(knots)
rm(Bspl.basis)

######################################################
##### MCMC sampler
######################################################

#### Set up parameters beta, lambda and theta

# For f1 we have spline coefficients beta AND true times theta
f1_beta <- matrix(NA, nrow = n_MCMC_iter, ncol = num_basis)
f1_theta <-  matrix(NA, nrow = n_MCMC_iter, ncol = n1_obs)
# For f2 we just have spline coefficients beta
f2_beta <- matrix(NA, nrow = n_MCMC_iter, ncol = num_basis)
# The shared hyperparameter in the prior on the spline coefficients
lambda <- rep(NA, n_MCMC_iter)

# Initialise variables for:
# f1 (beta and theta)
# f2 (beta)
# shared hyperparameter lambda
lambda[1] <- 0.0001
f1_beta[1,] <- 0
f1_theta[1,] <- f1_times_obs
f2_beta[1,] <- 0

# Store fixed B matrix for f2 where times are known exactly (as no errors-in-variables)
B_matrix_f2 <- splineDesign(ext_knots, f2_times, sparse = TRUE)
H_matrix_f2 <- crossprod(sweep(B_matrix_f2, 1, 1/f2_obs_sd, "*"))

# Now the sampler itself
for (i in 2:n_MCMC_iter) {
  ### Step 1: Gibbs Sampling Step
  ### Update beta (the spline coefficients) for each function separately

  # Step 1A: For f1 we need to evaluate the B matrix each time at the current values of theta
  B_matrix_f1 <- splineDesign(ext_knots, f1_theta[i-1,], sparse = TRUE)
  H_matrix_f1 <- crossprod(sweep(B_matrix_f1, 1, 1/f1_obs_sd, "*"))
  Q_matrix_f1 <- solve(H_matrix_f1 + lambda[i-1]*D)
  f1_beta[i, ] <- rmvn(1, mu = as.vector(Q_matrix_f1 %*% (t(B_matrix_f1) %*% as.vector(f1_obs/f1_obs_sd^2))),
                       sigma = as.matrix(Q_matrix_f1))

  # Step 1B: For f2 we can use the static B matrix as this has no errors-in-variables
  Q_matrix_f2 <- solve(H_matrix_f2 + lambda[i-1]*D)
  f2_beta[i, ] <- rmvn(1, mu = as.vector(Q_matrix_f2 %*% (t(B_matrix_f2) %*% as.vector(f2_obs/f2_obs_sd^2))),
                       sigma = as.matrix(Q_matrix_f2))

  ################################
  ### Step 2: Gibbs Sampling Step
  ### Update lambda the shared smoothing coefficient for the spline coefficients
  lambda[i] <- UpdateCosmoothLambda(beta_coefficients_list = list(f1 = f1_beta[i, ], f2 = f2_beta[i, ]),
                                    D = D,
                                    Alam = Alam,
                                    Blam = Blam,
                                    nbasis = num_basis)

  ################################
  ### Step 3: Metropolis Hastings Step
  ### Update the true calendar ages of the
  f1_theta[i,] <- UpdatethetaIndTempered(theta = f1_theta[i-1,],
                                         t = f1_times_obs,
                                         y = f1_obs,
                                         beta = f1_beta[i,],
                                         lambda = lambda[i],
                                         sdt = f1_times_obs_sd,
                                         ext_knots = ext_knots,
                                         sdy = f1_obs_sd,
                                         knotrange = age_bounds)$theta

  # A simple check to see that the code is running
  if((i %% 100) == 0) cat(".")
  if((i %% 1000) == 0) cat("+\n")
}



##### Plot the posterior estimate of the co-smoothed curves

# Find the estimated function on a t_true grid 
# Choose every 500 yrs - need to then adjust by scalefac for calculations
t_grid_range <- range(marine_record$cal_age) # True calendar range (yrs) 
t_grid <- seq(min(t_grid_range), max(t_grid_range), by = 500) / scalefac_time # The (scaled) calendar grid on which to output function
B_grid <- splineDesign(ext_knots, t_grid, sparse = TRUE)

# Calculate posterior estimates
f1_betapostburn <- f1_beta[n_burn:n_MCMC_iter,]
f1_est <- B_grid %*% t(f1_betapostburn)

f2_betapostburn <- f2_beta[n_burn:n_MCMC_iter,]
f2_est <- B_grid %*% t(f2_betapostburn)

# Rescale (according to initial adjustments)
t_grid <- t_grid * scalefac_time # Rescaled time

f1_est <- f1_est + y_shift_co2 # Add back in initial shift to CO2 
f2_est <- f2_est + y_shift_co2 # Add back in initial shift to CO2

# Find means, variances and CIs of posterior estimates
# Function 1: Marine core record
f1_est_mean <- apply(f1_est, 1, mean)
f1_est_sd <- apply(f1_est, 1, sd)
f1_est_ub <- apply(f1_est, 1, quantile, probs = 0.975)
f1_est_lb <- apply(f1_est, 1, quantile, probs = 0.025)

# Function 2: Ice core record
f2_est_mean <- apply(f2_est, 1, mean)
f2_est_sd <- apply(f2_est, 1, sd)
f2_est_ub <- apply(f2_est, 1, quantile, probs = 0.975)
f2_est_lb <- apply(f2_est, 1, quantile, probs = 0.025)



#######################################################
## Create Plots
#######################################################

# Plot the estimates against the raw data
plot_y_range_curve <- range(c(f1_est_ub, f1_est_lb))
if(restrict_plotting_cal_age_range) {
  plot_cal_age_range_curve <- rev(stack_cal_age_range)
} else {
  plot_cal_age_range_curve <- marine_core_time_range
}

if(reverse_cal_axis) { 
  plot_cal_age_range_curve <- rev(plot_cal_age_range_curve)/1000 # Plot in ka
} else {
  plot_cal_age_range_curve <- plot_cal_age_range_curve/1000 # Plot in ka
}

# Create some x-axis and y-axis ticks
cal_age_ticks <- seq(0, max(plot_cal_age_range_curve), by = 10) # On ka scale
major_cal_age_ticks <- seq(0, max(plot_cal_age_range_curve), by = 100)
co2_ticks <- seq(0, round(max(plot_y_range_curve), -1) + 10, by = 10)

if(pdf_output) {
  pdf(paste(output_file_name,
            "FigS7_MarineCO2_Stack_Cosmoothed_Reflect_Bereiter_200knots_All_Cores.pdf",
            sep = ""),
      width = plot_width, 
      height = plot_height)
} else {
  png(paste(output_file_name,
            "FigS7_MarineCO2_Stack_Cosmoothed_Reflect_Bereiter_200knots_All_Cores.png",
            sep = ""),
      width = plot_width,
      height = plot_height,
      units = "in",
      res = 300)
}

par(mar = c(4, 4, 1, 2) + 0.1,
    las = 1,
    mfrow = c(2,1))

# Change to ka scale for plotting
marine_record$cal_ka <- marine_record$cal_age/1000
marine_record$cal_sigma_ka <- marine_record$cal_sigma/1000
t_grid_ka <- t_grid/1000
raw_ice_core_obs_info$cal_ka <- raw_ice_core_obs_info$t/1000

# Marine Data
plot(marine_record$cal_ka, marine_record$CO2_obs,
     col = plot_col_list_cores[marine_record$core_id],
     pch = 19, cex = 0.3,
     xaxt = "n",
     xlim = plot_cal_age_range_curve, xaxs = "i",
     ylim = plot_y_range_curve, yaxs = "i",
     xlab = "Calendar Age (ka)",
     ylab = expression("pCO"[2]))
segments(x0 = marine_record$cal_ka,
         y0 = marine_record$CO2_obs + marine_record$CO2_sig,
         y1 = marine_record$CO2_obs - marine_record$CO2_sig,
         col = plot_col_list_cores[marine_record$core_id])

lines(t_grid_ka, f1_est_mean)
polygon(c(t_grid_ka, rev(t_grid_ka)),
        c(f1_est_ub, rev(f1_est_lb)),
        col = grey(0.6,0.6),
        lty = 2, border = grey(0.23, 1))
axis(side=1, at=major_cal_age_ticks, labels = TRUE)

# Add minor ticks 
axis(side=1, at=cal_age_ticks, labels = FALSE, lwd = 0.5, tck = -0.025)
axis(side=2, at=co2_ticks, labels = FALSE, lwd = 0.5, tck = -0.025)


legend("bottomright",
       legend = levels(marine_record$core_id),
       col = plot_col_list_cores,
       pch = 19,
       cex = 0.8)
mtext(LETTERS[1], side = 3, adj = lab_adj, font = 2,
      line = 5/3 * (-1), outer = FALSE)


# Ice core record - only plot the original Bereiter (from ca 0-800 ka)
within_range_raw_ice <- which(t_grid < max(raw_ice_core_time_range))


plot(raw_ice_core_obs_info$cal_ka, raw_ice_core_obs_info$y,
     pch = 19, cex = 0.3,
     xaxt = "n",
     xlim = plot_cal_age_range_curve, xaxs = "i",
     ylim = plot_y_range_curve, yaxs = "i",
     xlab = "Calendar Age (ka)",
     ylab = expression("pCO"[2]))
segments(x0 = raw_ice_core_obs_info$cal_ka,
         y0 = raw_ice_core_obs_info$y + raw_ice_core_obs_info$sdy,
         y1 = raw_ice_core_obs_info$y - raw_ice_core_obs_info$sdy,
         col = "black")


lines(t_grid_ka[within_range_raw_ice], f2_est_mean[within_range_raw_ice])
polygon(c(t_grid_ka[within_range_raw_ice], rev(t_grid_ka[within_range_raw_ice])),
        c(f2_est_ub[within_range_raw_ice], rev(f2_est_lb[within_range_raw_ice])),
        col = grey(0.6,0.6),
        lty = 2, border = grey(0.23, 1))

axis(side=1, at=major_cal_age_ticks, labels = TRUE)

# Add minor ticks 
axis(side=1, at=cal_age_ticks, labels = FALSE, lwd = 0.5, tck = -0.025)
axis(side=2, at=co2_ticks, labels = FALSE, lwd = 0.5, tck = -0.025)

mtext(LETTERS[2], side = 3, adj = lab_adj, font = 2,
      line = 5/3 * (-1), outer = FALSE)

dev.off()

####################################################
# Write output of marine CO2 stack to a csv file

# Save output in term of mean, sd and 95% CIs
marine_co2_curve_est <- data.frame(calage_yr = t_grid,
                                   CO2_fitted_mean = round(f1_est_mean, 2),
                                   CO2_fitted_sd = round(f1_est_sd, 2),
                                   CO2_fitted_upper_97.5 = round(f1_est_ub, 2),
                                   CO2_fitted_lower_2.5 = round(f1_est_lb, 2))

# Remove those values outside calendar age limit of stack
marine_co2_curve_est <- marine_co2_curve_est[marine_co2_curve_est$calage_yr <= max(stack_cal_age_range),]

write.csv(marine_co2_curve_est,
          file = paste(output_file_name,
                       "MarineCO2_Stack_Cosmoothed_Reflect_Bereiter_200knots_All_Cores.csv",
                       sep = ""),
          row.names = FALSE)

# Also output the reconstruction of the cosmoothed record
cosmoothed_co2_curve_est <- data.frame(calage_yr = t_grid[within_range_raw_ice],
                                       CO2_fitted_mean = round(f2_est_mean[within_range_raw_ice], 2),
                                       CO2_fitted_sd = round(f2_est_sd[within_range_raw_ice], 2),
                                       CO2_fitted_upper_97.5 = round(f2_est_ub[within_range_raw_ice], 2),
                                       CO2_fitted_lower_2.5 = round(f2_est_lb[within_range_raw_ice], 2))

write.csv(cosmoothed_co2_curve_est,
          file = paste(output_file_name,
                       "Cosmoothed_Bereiter_Ice_Core_Estimate_200knots_All_Cores.csv",
                       sep = ""),
          row.names = FALSE)


## Plot peeled convex hulls (for a detailed section of curve from 1110 - 1004 ka)
source("R/Plot_Peeled_Convex_Hull.R")

## Plot the residuals and find the coverage of the data with the combined stack
source("R/Find_Coverage.R")

## Create scatterplots of the marine stack vs individual marine cores
source("R/Plot_Stack_vs_Core.R")

## Create scatterplots of the ice core Bereiter stack vs individual marine cores
source("R/Plot_Bereiter_vs_Core.R")

## Overlay Bereiter ice core data on marine CO2 stack
source("R/Overlay_Bereiter_on_Stack.R")



