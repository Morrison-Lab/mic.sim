#' Simulate Prediction Bands for a Component
#'
#' Draws coefficients from their approximate normal distribution and a new
#' response for every draw, and returns quantiles of the simulated responses.
#' Used for the prediction bands in plot_fm(). The covariance matrix is the one
#' from the last M step, so component membership is treated as known.
#'
#' @param df Data frame of values at which bands are wanted
#' @param fit Fitted mean model of one component
#' @param alpha Numeric, one minus the coverage of the band
#' @param nSims Numeric, number of simulated responses
#'
#' @return df with added columns lwr and upr
#' @keywords internal
#'
sim_pi_survreg_boot = function (df, fit, alpha = 0.05, nSims = 10000){
  distr = fit$dist

  #out <- predict(fit, newdata = df, type = "quantile", p = 0.5)
  params <- sim_surv_coefs(df = df, fit = fit, nSims = nSims, distr)
  sim_response <- get_sim_response_surv_boot(df, fit, params, distr)
  lwr <- apply(sim_response, 1, FUN = quantile, probs = alpha/2,
               type = 1)
  upr <- apply(sim_response, 1, FUN = quantile, probs = 1 -
                 alpha/2, type = 1)
  #df %>% mutate(out, lwr, upr) %>% return
  df %>% mutate(lwr, upr) %>% return()
}

sim_surv_coefs = function (df, fit, nSims, distr){
  beta.hat <- coef(fit)
  if (distr == "exponential") {
    vcov.hat <- vcov(fit)
  }
  else {
    if(attr(fit, "model") == "mgcv"){
      vcov.hat <- vcov(fit)
    }else{
      vcov.hat <- vcov(fit)[1:length(beta.hat), 1: length(beta.hat)]
    }
  }

  params <- matrix(NA, nrow = nSims, ncol = length(beta.hat))
  params <- MASS::mvrnorm(nSims, beta.hat, vcov.hat)
  return(params)
}

get_sim_response_surv_boot = function (df, fit, params, distr)
{
  nSims <- dim(params)[1]
  nPreds <- NROW(df)
  modmat <- model.matrix(fit, data = df)
  if(attr(fit, "model") == "mgcv"){
    modmat <- adjust_model_matrix_to_df_mgcv(modmat, df)
  }
  sim_response <- matrix(0, ncol = nSims, nrow = nPreds)
  scale <- fit %>% get_scale()
  for (i in 1:nSims) {
    linear_pred <- modmat %*% params[i, 1:dim(params)[2]]
    if ((distr == "lognormal") || (distr == "loggaussian")) {
      sim_response[, i] <- exp(linear_pred + scale * rnorm(n = nPreds))
    }
    if (distr == "weibull") {
      sim_response[, i] <- exp(linear_pred + scale * rsev(n = nPreds))
    }
    if (distr == "exponential") {
      sim_response[, i] <- exp(linear_pred + rsev(n = nPreds))
    }
    if (distr == "loglogistic") {
      sim_response[, i] <- exp(linear_pred + scale * rlogis(n = nPreds))
    }
    if((distr == "gaussian") || (distr == "normal")) {
      sim_response[, i] <- (linear_pred + scale * rnorm(n = nPreds))
    }
  }
  sim_response %>% return()
}

adjust_model_matrix_to_df_mgcv = function(modmat, df){
  modmat %>% as_tibble() %>% reframe(.by = everything(),
                                     c = as.character(1:(nrow(df)/nrow(modmat)))
  ) %>% select(-c) %>% as.matrix()
}

# Draws from the standard smallest extreme value distribution, the error
# distribution of a Weibull survreg model on the log scale.
rsev = function(n){
  log(stats::rexp(n))
}
