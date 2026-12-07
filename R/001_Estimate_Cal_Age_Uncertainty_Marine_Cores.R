####################################################
# Estimate the calendar age uncertainty in the marine core tuned chronologies by comparing to ice core CO2 in last 800ka

# Model for marine CO2 data we have observed (t_obs, y_obs):
# t_obs ~ N(theta, sd = t_obs_sd_tau)
# y_obs ~ N(f(theta), sd = y_obs_sd_sigma)

# Assume f(theta) is known from ice cores and y_obs_sd_sigma also known. Then estimate what value of t_obs_sd_tau makes marine observations consistent?
####################################################

set.seed(14)

source("R/Update_Functions_Cal_Age_Uncertainty.R")

# Decide upon which cores to use in the estimation
marine_cores_to_use <- c("MD2896+MD2897", "ODP1144", "ODP871", "ODP999", "U1476")

#############################
# Values for MCMC

# Set up MCMC
n_MCMC_iter <- 100000
n_burn <- floor(n_MCMC_iter/2)

# Proposal for theta (measured in yr not ka)
prop_sd <- 1000

# Uninformative exponential prior on precision for calendar age
# obs_t ~ N(theta_true, prec = t_obs_precision)
# Note t_obs_sd_tau = 1/sqrt(t_obs_precision)
# Prior on t_obs_precision ~ Gamma(shape, rate)
prior_precision_gamma_shape <- 1
prior_precision_gamma_rate <- 100000

#############################
# Plotting variables
plot_height <- 8
plot_width <- 8
lab_adj <- 0.02
long_legend <- FALSE # List all references for marine cores in legend
rev_cal_range <- FALSE # TRUE: oldest ages on LHS; FALSE: oldest on RHS  


#########################################################
# Read in ice core data
ice_core_record <- read.csv("data/Bereiter2015_icecoreCO2.csv", header = TRUE,
                            skip = 4)
# Only use cal yr and CO2 columns (others are just kyr and Myr)

ice_core_record <- ice_core_record[, c(1, 4, 5)]
names(ice_core_record) <- c("calendar_age",
                            "CO2_obs_ppmv",
                            "CO2_sigma_ppmv")

# Create f_obs_info containing reference ice core data
f_obs_info <- data.frame(
  t = ice_core_record$calendar_age,
  y = ice_core_record$CO2_obs_ppmv
)

t_range <- range(f_obs_info$t)

# Read in marine data
marine_record_raw <- read.csv("data/Nuber_Marine_Core_CO2_Data.csv", header = TRUE)

# Create simplified marine data
# Reported 95% CI on CO2 values are considered symmetric and relate to 2 sigma
marine_record <- data.frame(
  core_id = marine_record_raw$Core.ID,
  CO2_obs = marine_record_raw$pCO2.reconstructed.from.d11B..ppm...inlcudes.core.disequilibrium,
  CO2_sigma = 1/4 *( marine_record_raw$upper.95.percentile..ppm. - marine_record_raw$lower.95.percentile..ppm.),
  cal_age = 1000 * marine_record_raw$Age..ka.,
  cal_sigma = 1000 * marine_record_raw$estimated.uncertainty..ka.
)

# Drop NAs and tidy up
marine_record <- marine_record[!is.na(marine_record$CO2_obs),]
rm(marine_record_raw)

# Make core ID a factor variable
marine_record$core_id <- as.factor(marine_record$core_id)
names(marine_record)

# Find number of distinct cores
n_cores <- length(unique(marine_record$core_id))

# Reduce to specific cores you want to use
marine_record <- marine_record[marine_record$core_id %in% marine_cores_to_use,]

# Select calendar age cut off for estimating uncertainty
calendar_age_cutoff <- max(ice_core_record$calendar_age) - 50000
include_data_id <- which(marine_record$cal_age < calendar_age_cutoff)
marine_record <- marine_record[include_data_id,]

plot_y_range <- c(100, 400)

##########################################

# Plot raw CO2 data from ice cores and overlay marine record
png("output/Estimate_Cal_Age_Uncertainty/RawBereiter2015_icecoreCO2.png",
    width = 10,
    height = 7,
    units = "in",
    res = 300)
par(mar = c(5, 4, 2, 2) + 0.1)
plot(f_obs_info$t/1000,
     f_obs_info$y,
     xlim = rev(t_range)/1000,
     ylim = plot_y_range,
     xlab = "Calendar (Gas) Age (kyr BP)",
     ylab = expression(paste("CO"[2], " (ppmv)")),
     pch = 19, cex = 0.2, las = 1)

points(marine_record$cal_age/1000,
       marine_record$CO2_obs,
       pch = 19, cex = 0.4,
       col = "red")

segments(x0 = marine_record$cal_age/1000,
         y0 = marine_record$CO2_obs - marine_record$CO2_sigma,
         y1 = marine_record$CO2_obs + marine_record$CO2_sigma,
         col = "red")

legend("topleft",
       legend = c("Ice Core (Bereiter)",
                  "Marine (Nuber)"),
       pch = 19,
       col = c("black", "red"),
       pt.cex = 0.4)

dev.off()


################################################

# Now estimate calendar age uncertainty


# Observed variables
y_obs <- marine_record$CO2_obs
y_obs_sd_sigma <- marine_record$CO2_sigma
t_obs <- marine_record$cal_age
n_obs <- length(y_obs)
t_range <- range(f_obs_info$t)

# Aim to reconstruct
theta_estimates <- matrix(NA,
                          nrow = n_MCMC_iter,
                          ncol = n_obs)
theta_MH_accept <- matrix(NA,
                          nrow = n_MCMC_iter,
                          ncol = n_obs)
t_sd_estimates <- rep(NA, n_MCMC_iter)

theta_estimates[1,] <- t_obs
t_sd_estimates[1] <- 1000

for(i in 2:n_MCMC_iter) {
  # Update theta
  updated_theta <- UpdateTheta(theta_old = theta_estimates[i-1,],
                               y_obs = y_obs,
                               f_obs_info = f_obs_info,
                               y_obs_sd_sigma = y_obs_sd_sigma,
                               t_obs_sd_tau = t_sd_estimates[i-1],
                               prop_sd = prop_sd,
                               t_range =  t_range)
  theta_estimates[i,] <- updated_theta$theta
  theta_MH_accept[i, ] <- updated_theta$accept
  
  # Update t_obs_sd
  updated_t_obs_precision <- UpdatePrecision(theta_true = theta_estimates[i,],
                                             obs_t = t_obs,
                                             prior_gamma_shape = prior_precision_gamma_shape,
                                             prior_gamma_rate = prior_precision_gamma_rate)
  t_sd_estimates[i] <- 1/sqrt(updated_t_obs_precision)
  
  if((i %% 1000) == 0) {
    cat("iter = ", i , "\n")
  }
  
}

# Calculate the posterior mean of tau for use in creating the stack
(post_mean_tau <- mean(t_sd_estimates[n_burn:n_MCMC_iter]))


# Create Figure S6 plot for paper showing:
# A - the raw marine core CO2 2data against the Bereiter data
# B - the posterior chain to show convergence
# C - the histogram of the posterior calendar age uncertainty tau

if(long_legend) {
  plot_fname_uncertainty <- "Marine_Nuber_Calendar_Sigma_Long_Legend.png"
} else {
  plot_fname_uncertainty <- "Marine_Nuber_Calendar_Sigma_Short_Legend.png"
}
plot_fname_uncertainty <- paste("output/Estimate_Cal_Age_Uncertainty/FigS6_",
                                plot_fname_uncertainty, sep = "")


png(plot_fname_uncertainty,
    width = plot_height,
    height = plot_width,
    units = "in",
    res = 300)
par(mar = c(5, 4, 2, 2) + 0.1, mfrow = c(3,1))

if(rev_cal_range) {
  plot_cal_range <- rev(t_range)/1000
} else {
  plot_cal_range <- t_range/1000
}

# Plot A showing the raw marine CO2 data with tuned calendar age estimates against ice core CO2 compilation
plot(f_obs_info$t/1000,
     f_obs_info$y,
     xlim = plot_cal_range,
     ylim = plot_y_range + c(0,50), # To leave space for the legend
     xlab = "Calendar Age (ka)",
     ylab = expression(paste("CO"[2], " (ppm)")),
     pch = 19, cex = 0.2, las = 1)
points(marine_record$cal_age/1000,
       marine_record$CO2_obs,
       pch = 19, cex = 0.4,
       col = "red")
segments(x0 = marine_record$cal_age/1000,
         y0 = marine_record$CO2_obs - marine_record$CO2_sigma,
         y1 = marine_record$CO2_obs + marine_record$CO2_sigma,
         col = "red")
if(long_legend) {
  legend("topright",
         legend = c(expression(paste("Ice Cores (Bereiter ", italic('et al.'), ", 2015)")),
                    expression(paste("Marine Cores (this study;",
                                     " De la Vega ", italic('et al.'), ", 2023;",
                                     " Chalk ", italic('et al.'), ", 2017, in prep.)"))),
         pch = 19,
         col = c("black", "red"),
         pt.cex = 0.4)
} else {
  legend("topright",
         legend = c(expression(paste("Ice Cores (Bereiter ", italic('et al.'), ", 2015)")),
                    "Marine Core Reconstructed Values"),
         pch = 19,
         col = c("black", "red"),
         pt.cex = 0.4)
  
}
mtext(LETTERS[1], side = 3, adj = lab_adj, font = 2,
      line = 5/3 * (-1), outer = FALSE)


# Plot B showing the convergence of the sampler
plot(t_sd_estimates,
     xlab = "MCMC iteration",
     ylab = expression(paste("Estimate of ", tau)),
     pch = 19,
     cex = 0.1)
mtext(LETTERS[2], side = 3, adj = lab_adj, font = 2,
      line = 5/3 * (-1), outer = FALSE)

# Plot C showing the posterior for tau
hist(t_sd_estimates[n_burn:n_MCMC_iter],
     xlab = expression(tau),
     main = expression(paste("Posterior Estimate of ", tau)),
     probability = TRUE)
abline(v = post_mean_tau, col = "purple", lwd = 2, lty = 2)
mtext(LETTERS[3], side = 3, adj = lab_adj, font = 2,
      line = 5/3 * (-1), outer = FALSE)
text(x = 4000, y = 0.0006, labels = bquote(bar(tau)*" = " ~ .(round(post_mean_tau, -2))))

dev.off()



