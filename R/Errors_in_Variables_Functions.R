# Updates lambda given betas, D and prior parameters
# Arguments are:
# beta - the spline coefficients
# D - the penalty matrix
# alam + blam - the prior parameters on the gamma distribution
# nbasis - the number of basis functions
## We do not currently change this for the tempered version since this is a hyperprior
Updatelambda <- function(beta, D, Alam, Blam, nbasis) {
  # Update lambda  (with informative prior based on GCV of naive spline)
  newscale <- (1/Blam + 0.5 * t(beta) %*% D %*% beta)^(-1)
  lambda <- rgamma(1, shape = Alam + (nbasis - 2)/2, scale = newscale)
  return(lambda)
}

# Updates lambda given multiple betas, D and prior parameters
# Arguments are:
# beta_coefficients_list - the list of spline coefficients for each function to cosmooth
# D - the penalty matrix
# alam + blam - the prior parameters on the gamma distribution
# nbasis - the number of basis functions
UpdateCosmoothLambda <- function(beta_coefficients_list, D, Alam, Blam, nbasis) {
  # Find number of functions we are cosmoothing
  n_curves <- length(beta_coefficients_list)

  # Find contribution to new scale
  scale_mod <- 0
  for(i in 1:n_curves) {
    scale_mod <- scale_mod + 0.5 * t(beta_coefficients_list[[i]]) %*% D %*% beta_coefficients_list[[i]]
  }

  # Update lambda  (with informative prior based on GCV of naive spline)
  newscale <- (1/Blam + scale_mod)^(-1)
  lambda <- rgamma(1, shape = Alam + n_curves * (nbasis - 2)/2, scale = newscale)
  return(lambda)
}





# Metropolis Hastings step which updates theta given beta and lambda plus prior parameters
# Version a - Independent noise
# Arguments:
# theta - vector of all the independent theta values
# t - vector of all the observed t values
# y - vector of observed y values
# beta - current spline coefficients
# lambda - current smoothing parameter
# sdt - uncertainty on observed t values
# Bspl.basis - basis object which allows you to evaluate the basis functions at specific values
# sdy - uncertainty on the y observations
# tune - the proposal sigma for the new theta values
# knotrange - the range of the knots so we can reject if thetas fall outside
UpdatethetaIndTempered <- function(theta, t, y, beta, lambda, sdt, ext_knots, sdy, tune = NA, knotrange) {

  if(is.na(tune)[1]) tune <- 2 * sdt # Default is to set tune to 2 * sig (i,.e. twice the uncertainty)

  # Propose new theta values centered around current values (with normal proposal at twice the sig values)
  ntheta <- length(theta)
  thetanew <- rnorm(ntheta, mean = theta, sd = tune)

  # Reject thetas outside the range of the knots (bit of an ugly hack)
  outrange <- (thetanew > knotrange[2]) | (thetanew < knotrange[1])
  thetanew[outrange] <- theta[outrange] # Automatically reject if outside range - since thetanew=theta for these

  # Now determine the likelihood of the ys given the new and old theta
  # Evaluate the value of the function at theta
  B_grid_old <- splineDesign(ext_knots, theta)
  festold <- as.vector(B_grid_old %*% beta) # The f estimate at each theta
  ylikold <- dnorm(y, mean = festold, sd = sdy, log = TRUE) # vector of likelihoods

  B_grid_new <- splineDesign(ext_knots, thetanew)
  festnew <- as.vector(B_grid_new %*% beta) # The f estimate at each theta
  yliknew <- dnorm(y, mean = festnew, sd = sdy, log = TRUE) # vector of likelihoods

  # Now determine the likelihood of the theta under the prior
  priorlikold <- dnorm(t, mean = theta, sd = sdt, log = TRUE) # Vector of likelihoods
  priorliknew <- dnorm(t, mean = thetanew, sd = sdt, log = TRUE) # Vector of likelihoods

  # Find log-likelihoods
  loglikold <- ylikold + priorlikold
  logliknew <- yliknew + priorliknew

  # Hastings Ratio
  HR <- exp(logliknew - loglikold) # This is now a vector

  # Now decide whether to accept or reject
  accept <- (runif(ntheta) < HR)

  # Alter the accepted values but keep others the same
  theta[accept] <- thetanew[accept]

  retlist <- list(accept = accept, theta = theta)
  return(retlist)
}

