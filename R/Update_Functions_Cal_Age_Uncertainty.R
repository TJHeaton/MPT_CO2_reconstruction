# Helper functions to estimate the calendar age uncertainty of marine cores


# Update precision based upon model
# obs_t ~ N(theta_true, precision = precision)
# Arguments:
# theta_true - current vector of true calendar age
# obs_t - reported calendar age observations
# prior_gamma_shape and prior_gamma_rate - Gamma prior on precision
UpdatePrecision <- function(
    theta_true,
    obs_t,
    prior_gamma_shape,
    prior_gamma_rate) {

  n_obs <- length(obs_t)
  obs_diff <- theta_true - obs_t

  # Posterior parameters using conjugate prior
  post_gamma_shape <- prior_gamma_shape + (n_obs/2)
  post_gamma_rate <- prior_gamma_rate + sum(obs_diff^2)/2

  # Sample from posterior
  post_precision <- rgamma(1,
                           shape = post_gamma_shape,
                           rate = post_gamma_rate)
  return(post_precision)
}


# Update theta using MH
# Model 
# 1: t_obs ~ N(theta, t_obs_sd_tau)
# 2: y_obs ~ N(f(theta), y_obs_sd_sigma)
# We assume that f is known
# Arguments:
# theta_old - the current vector of calendar ages
# y_obs - observed (noisy) values of f(theta)
# f_obs_info - information on value of f(t) for any t (dataframe)
# y_obs_sd_sigma - reported observational uncertainty on y
# t_obs_sd_tau - observational uncertainty on t
# prop_sd - proposal sd for new theta
# t_range - range for possible theta (reject if outside)
UpdateTheta <- function(
    theta_old,
    y_obs,
    f_obs_info,
    y_obs_sd_sigma,
    t_obs_sd_tau,
    prop_sd,
    t_range) {

  n_obs <- length(theta_old)

  # Symmetric proposal distribution
  theta_new <- rnorm(n_obs,
                     mean = theta_old,
                     sd = prop_sd)

  # If proposed values outside range then automatically reject
  # achieved by setting theta_new to theta_old for these values (so updated will remain the same)
  out_range <- (theta_new > max(t_range)) | (theta_new < min(t_range))
  theta_new[out_range] <- theta_old[out_range]

  # Likelihood contribution of t_obs
  old_theta_log_lik_t_obs <- dnorm(theta_old,
                                   mean = t_obs,
                                   sd = t_obs_sd_tau,
                                   log = TRUE)
  new_theta_log_lik_t_obs <- dnorm(theta_new,
                                   mean = t_obs,
                                   sd = t_obs_sd_tau,
                                   log = TRUE)

  # Likelihood contribution of y_obs
  old_theta_f_fit <- approx(x = f_obs_info$t,
                            y = f_obs_info$y,
                            xout = theta_old)$y
  old_theta_log_lik_y_obs <- dnorm(y_obs,
                                   mean = old_theta_f_fit,
                                   sd = y_obs_sd_sigma,
                                   log = TRUE)

  new_theta_f_fit <- approx(x = f_obs_info$t,
                            y = f_obs_info$y,
                            xout = theta_new)$y
  new_theta_log_lik_y_obs <- dnorm(y_obs,
                                   mean = new_theta_f_fit,
                                   sd = y_obs_sd_sigma,
                                   log = TRUE)

  # Calculate HR
  old_theta_log_lik_combined <- old_theta_log_lik_y_obs + old_theta_log_lik_t_obs
  new_theta_log_lik_combined <- new_theta_log_lik_y_obs + new_theta_log_lik_t_obs

  hastings_ratio <- exp(new_theta_log_lik_combined - old_theta_log_lik_combined)

  # Decide whether to accept or reject
  accept <- (runif(n_obs) < hastings_ratio)

  # Alter the accepted values but keep others the same
  theta_updated <- theta_old
  theta_updated[accept] <- theta_new[accept]

  retlist <- list(accept = accept, theta = theta_updated)
  return(retlist)
}
