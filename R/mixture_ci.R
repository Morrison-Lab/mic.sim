#' Confidence Intervals for a Fitted Mixture Model
#'
#' Computes pointwise confidence intervals for the component means (mu, log2
#' scale) and for the weight of the upper component (pi) of a two-component
#' model fitted with fit_EM() or EM_algorithm().
#'
#' The standard errors stored in \code{fit$mu_model} and \code{fit$pi_model}
#' come from the weighted regressions of the last M step. Those regressions
#' treat the posterior component probabilities as known case weights, so their
#' standard errors leave out the uncertainty about which component each
#' observation belongs to and are too small when the components overlap.
#'
#' With \code{method = "observed"} (the default) the information matrix of the
#' weighted regressions is replaced by the observed information of the censored
#' mixture, using the missing-information identity of Louis (1982): the
#' information lost because membership is unknown is subtracted, jointly for the
#' two mean curves, the two standard deviations, and the weight curve. The
#' smoothing penalties are kept, which gives the usual Bayesian covariance
#' matrix of a penalized spline (Wood 2017, section 6.10), conditional on the
#' selected smoothness.
#'
#' If \code{cluster} is given, \code{method = "observed"} adds the covariance of
#' the scores of different observations in the same cluster (a cluster-robust
#' sandwich term). Where that term is negative it is set to zero, so accounting
#' for clusters never narrows an interval. With few clusters
#' the intervals can still be too narrow.
#'
#' With \code{method = "bootstrap"}, observations (or clusters) are resampled
#' with replacement and the EM algorithm is rerun on every resample, starting
#' from the posterior probabilities of the original fit so that the component
#' labels cannot switch. The degrees of freedom of the mean curves stay at the
#' values used in \code{fit}; the smoothness of the weight curve is selected
#' again in every resample.
#'
#' The two methods suit different parameters. The observed-information intervals
#' treat the smoothness of the weight curve as known, so they can be too narrow
#' for the weight when the sample is small or when the weight changes quickly;
#' the bootstrap repeats that choice and is the more cautious option there. The
#' bootstrap leaves out the bias caused by smoothing, so for the means the
#' observed-information intervals are usually the better choice.
#'
#' All intervals are symmetric on the scale of the linear predictor: log2 MIC
#' for the means and logit for the weight, which is then transformed back, so
#' the interval for a weight always lies between 0 and 1. Neither method
#' accounts for choosing the degrees of freedom by cross-validation.
#'
#' @param fit Output of fit_EM() or EM_algorithm() with \code{approach = "full"},
#'   \code{ncomp = 2}, \code{model = "pspline"} or \code{"polynomial"}, and a logit
#'   link for pi.
#' @param newdata Data frame with the values of the non-linear term (and any
#'   covariates) at which intervals are wanted.
#' @param level Numeric, confidence level.
#' @param method String, "observed" or "bootstrap".
#' @param cluster NULL, or the name of a column of the fitted data that
#'   identifies clusters of dependent observations, such as the farm or
#'   processing plant an isolate came from.
#' @param contrast Logical. If FALSE, one interval is returned for each row of
#'   \code{newdata}. If TRUE, each interval is for the change from the first row of
#'   \code{newdata} to a later row: a difference in log2 MIC for the means and a log
#'   odds ratio for the weight.
#' @param n_boot Numeric, number of bootstrap resamples.
#' @param max_it Numeric, maximum number of EM iterations for each resample.
#' @param tol Numeric, convergence tolerance for each resample: the largest
#'   change in any fitted linear predictor between two EM iterations.
#'
#' @return A tibble with one row per parameter and row of \code{newdata}, containing
#'   \code{parameter} ("mu_1", "mu_2", or "pi_2"), the columns of \code{newdata},
#'   \code{estimate}, \code{se} (on the linear predictor scale), \code{lower},
#'   and \code{upper}. Attribute \code{missing_information} holds the largest
#'   fraction of information lost to unknown membership over all directions
#'   of the parameter space (method "observed"), and attribute
#'   \code{n_converged} the number of resamples used (method "bootstrap").
#'
#' @references
#' Louis TA (1982). Finding the observed information matrix when using the EM
#' algorithm. Journal of the Royal Statistical Society B 44(2), 226-233.
#' \doi{10.1111/j.2517-6161.1982.tb01203.x}
#'
#' Wood SN (2017). Generalized Additive Models: An Introduction with R,
#' second edition. Chapman and Hall. \doi{10.1201/9781315370279}
#'
#' @export
#'
#' @examples
#' \donttest{
#' set.seed(1)
#' data = simulate_mics()
#' fit = fit_EM(visible_data = data, pre_set_degrees = c(4, 4), max_it = 300,
#'              verbose = 0)
#' mixture_ci(fit, newdata = data.frame(t = c(0, 8, 16)))
#' mixture_ci(fit, newdata = data.frame(t = c(0, 16)), contrast = TRUE)
#' }
mixture_ci = function(fit, newdata, level = 0.95,
                      method = c("observed", "bootstrap"), cluster = NULL,
                      contrast = FALSE, n_boot = 500, max_it = 500,
                      tol = 1e-4){
  method = match.arg(method)
  check_mixture_ci_input(fit, newdata, level, cluster, contrast)

  design = linear_predictor_matrix(fit, newdata)
  if(anyNA(design)){
    stop("newdata has missing values in the model variables", call. = FALSE)
  }
  labels = tidyr::expand_grid(parameter = c("mu_1", "mu_2", "pi_2"), as_tibble(newdata))
  if(contrast){
    n_new = nrow(newdata)
    first = rep((0:2) * n_new + 1, each = n_new)
    keep = -((0:2) * n_new + 1)
    design = (design - design[first, , drop = FALSE])[keep, , drop = FALSE]
    labels = labels[keep, ]
  }
  estimate = drop(design %*% mixture_coefficients(fit))

  if(method == "observed"){
    covariance = observed_covariance(fit)
    variance = rowSums((design %*% covariance) * design)
    if(!is.null(cluster)){
      between = cluster_covariance(fit, covariance, cluster)
      variance = variance + pmax(rowSums((design %*% between) * design), 0)
    }
    se = sqrt(variance)
    info = list(missing_information = attr(covariance, "missing_information"))
  }else{
    draws = bootstrap_coefficients(fit, newdata, cluster, n_boot, max_it, tol)
    if(contrast){
      draws = (draws - draws[first, , drop = FALSE])[keep, , drop = FALSE]
    }
    se = apply(draws, 1, sd)
    info = list(n_converged = ncol(draws))
  }

  z = stats::qnorm(1 - (1 - level) / 2)
  out = labels %>% mutate(estimate = !!estimate, se = !!se,
                          lower = estimate - z * se, upper = estimate + z * se)
  if(!contrast){
    out = out %>% mutate(across(c("estimate", "lower", "upper"),
                                ~if_else(parameter == "pi_2", stats::plogis(.x), .x)))
  }
  attributes(out)[names(info)] = info
  out
}

check_mixture_ci_input = function(fit, newdata, level, cluster, contrast){
  if(!is.null(fit$fixed_side) || !identical(as.numeric(fit$ncomp), 2)){
    stop("mixture_ci() needs a two-component model fitted with approach = 'full'", call. = FALSE)
  }
  if(!fit$model %in% c("surv", "polynomial")){
    stop("mixture_ci() supports model = 'pspline' and model = 'polynomial' only", call. = FALSE)
  }
  if(fit$converge %in% "NO"){
    stop("The model did not converge, so its confidence intervals are not defined", call. = FALSE)
  }
  if(!fit$converge %in% "YES"){
    warning("The EM algorithm stopped before converging; the intervals may be inaccurate", call. = FALSE)
  }
  if(!identical(fit$pi_model$family$link, "logit")){
    stop("mixture_ci() needs pi_link = 'logit' or 'logit_simple'", call. = FALSE)
  }
  if(!is.data.frame(newdata) || nrow(newdata) < 1 + contrast){
    stop("newdata must be a data frame with at least one row (two if contrast = TRUE)", call. = FALSE)
  }
  if(!is.numeric(level) || length(level) != 1 || is.na(level) || level <= 0 || level >= 1){
    stop("level must be a number between 0 and 1", call. = FALSE)
  }
  if(!is.null(cluster)){
    if(!is.character(cluster) || length(cluster) != 1 || !cluster %in% names(fit$possible_data)){
      stop("cluster must be the name of a column of the fitted data", call. = FALSE)
    }
    if(anyNA(fit$possible_data[[cluster]])){
      stop("cluster column '", cluster, "' has missing values", call. = FALSE)
    }
    if(n_distinct(fit$possible_data[[cluster]]) < 2){
      stop("cluster column '", cluster, "' must identify at least two clusters", call. = FALSE)
    }
  }
}

# Parameter order everywhere: coefficients of mu_1, log(sigma_1),
# coefficients of mu_2, log(sigma_2), coefficients of the pi model.
mixture_coefficients = function(fit){
  c(coef(fit$mu_model[[1]]), log(fit$mu_model[[1]]$scale),
    coef(fit$mu_model[[2]]), log(fit$mu_model[[2]]$scale),
    coef(fit$pi_model))
}

mu_design = function(mu_model, newdata){
  x = model.matrix(mu_model, data = newdata)
  if(nrow(x) != nrow(newdata)){
    stop("missing values are not allowed in the model variables", call. = FALSE)
  }
  x
}

pi_design = function(pi_model, newdata){
  if(inherits(pi_model, "gam")){
    return(predict(pi_model, newdata = newdata, type = "lpmatrix"))
  }
  model.matrix(stats::delete.response(stats::terms(pi_model)), data = newdata)
}

block_diagonal = function(blocks){
  n_row = purrr::map_int(blocks, nrow)
  n_col = purrr::map_int(blocks, ncol)
  out = matrix(0, sum(n_row), sum(n_col))
  for(k in seq_along(blocks)){
    out[sum(n_row[seq_len(k - 1)]) + seq_len(n_row[k]),
        sum(n_col[seq_len(k - 1)]) + seq_len(n_col[k])] = blocks[[k]]
  }
  out
}

# Matrix mapping mixture_coefficients() to c(mu_1, mu_2, logit(pi_2)) at newdata
linear_predictor_matrix = function(fit, newdata){
  block_diagonal(list(
    cbind(mu_design(fit$mu_model[[1]], newdata), 0),
    cbind(mu_design(fit$mu_model[[2]], newdata), 0),
    pi_design(fit$pi_model, newdata)
  ))
}

# Derivatives of log(P(left < Y <= right)) for Y ~ N(mean, sd^2) with respect
# to the mean and to log(sd); for an exact value (left == right), of log density.
interval_score = function(left, right, mean, sd){
  z_left = (left - mean) / sd
  z_right = (right - mean) / sd
  # Work with logs in the lower tail, so that intervals far from the mean, whose
  # probability underflows, still give finite scores.
  flip = z_left > 0
  upper = stats::pnorm(ifelse(flip, -z_left, z_right), log.p = TRUE)
  lower = stats::pnorm(ifelse(flip, -z_right, z_left), log.p = TRUE)
  log_prob = upper + log1p(-exp(lower - upper))
  # density over interval probability at each end point; 0 at infinite end points
  ratio = function(z){exp(stats::dnorm(z, log = TRUE) - log_prob)}
  z_ratio = function(z){ifelse(is.finite(z), z * ratio(z), 0)}
  exact = left == right
  tibble(
    mean = ifelse(exact, z_left / sd, (ratio(z_left) - ratio(z_right)) / sd),
    log_sd = ifelse(exact, z_left^2 - 1, z_ratio(z_left) - z_ratio(z_right))
  )
}

# Complete-data scores of every observation under membership in component 1 and
# component 2, and the posterior probability of component 2.
complete_data_scores = function(fit){
  data_1 = fit$possible_data %>% filter(c == "1") %>% arrange(obs_id)
  data_2 = fit$possible_data %>% filter(c == "2") %>% arrange(obs_id)
  if(!identical(as.character(data_1$obs_id), as.character(data_2$obs_id)) || anyDuplicated(data_1$obs_id)){
    stop("obs_id must identify every observation of the fitted data exactly once", call. = FALSE)
  }
  mu_scores = purrr::map(1:2, function(k){
    model = fit$mu_model[[k]]
    x = mu_design(model, data_1)
    s = interval_score(data_1$left_bound, data_1$right_bound, drop(x %*% coef(model)), model$scale)
    cbind(x * s$mean, s$log_sd)
  })
  x_pi = pi_design(fit$pi_model, data_1)
  prior = stats::plogis(drop(x_pi %*% coef(fit$pi_model)))
  list(
    score_1 = cbind(mu_scores[[1]], 0 * mu_scores[[2]], -prior * x_pi),
    score_2 = cbind(0 * mu_scores[[1]], mu_scores[[2]], (1 - prior) * x_pi),
    posterior = as.numeric(data_2$`P(C=c|y,t)`),
    data = data_1
  )
}

observed_covariance = function(fit){
  complete = block_diagonal(list(vcov(fit$mu_model[[1]]), vcov(fit$mu_model[[2]]), vcov(fit$pi_model)))
  scores = complete_data_scores(fit)
  w = scores$posterior
  # Louis (1982): observed information = complete information - Var(complete
  # score | data). With two components the variance is w (1 - w) d d', where d is
  # the difference between the two scores. The correction is applied through a
  # square root of the complete-data covariance, whose inverse can be
  # numerically singular when a curve is smoothed to a straight line.
  difference = sqrt(w * (1 - w)) * (scores$score_2 - scores$score_1)
  e = eigen((complete + t(complete)) / 2, symmetric = TRUE)
  root = e$vectors %*% diag(sqrt(pmax(e$values, 0)))
  lost = eigen(crossprod(difference %*% root), symmetric = TRUE)
  if(max(lost$values) >= 1 - 1e-8){
    stop("The observed information matrix is not positive definite: the data do not identify the two components. Use method = 'bootstrap' or a simpler model.", call. = FALSE)
  }
  half = root %*% lost$vectors
  covariance = half %*% (t(half) / (1 - lost$values))

  attr(covariance, "missing_information") = max(lost$values, 0)
  covariance
}

# Change in the covariance matrix when scores may be correlated within clusters:
# V (sum over clusters of S_g S_g' - sum over observations of s_i s_i') V.
cluster_covariance = function(fit, covariance, cluster){
  scores = complete_data_scores(fit)
  score = (1 - scores$posterior) * scores$score_1 + scores$posterior * scores$score_2
  by_cluster = rowsum(score, as.character(scores$data[[cluster]]))
  n_cluster = nrow(by_cluster)
  between = n_cluster / (n_cluster - 1) * (crossprod(by_cluster) - crossprod(score))
  covariance %*% between %*% covariance
}

# Linear predictors c(mu_1, mu_2, logit(pi_2)) at newdata for every resample
# that converged, one column per resample.
bootstrap_coefficients = function(fit, newdata, cluster, n_boot, max_it, tol){
  draws = purrr::map(seq_len(n_boot), function(b){
    resample = draw_resample(fit$possible_data, cluster)
    refit_linear_predictor(resample, fit, newdata, max_it, tol)
  }) %>% purrr::compact()
  if(length(draws) < 0.9 * n_boot){
    warning(n_boot - length(draws), " of ", n_boot, " bootstrap fits did not converge and were dropped", call. = FALSE)
  }
  if(length(draws) < 2){
    stop("Fewer than two bootstrap fits converged", call. = FALSE)
  }
  do.call(cbind, draws)
}

# Resample observations (both component rows together) or whole clusters.
draw_resample = function(data, cluster = NULL){
  rows = split(seq_len(nrow(data)), as.character(data$obs_id))
  if(is.null(cluster)){
    drawn = sample(names(rows), replace = TRUE)
  }else{
    observations = data %>% distinct(obs_id, .data[[cluster]])
    members = split(as.character(observations$obs_id), as.character(observations[[cluster]]))
    drawn = unlist(members[sample(length(members), replace = TRUE)], use.names = FALSE)
  }
  rows = rows[drawn]
  resample = data[unlist(rows, use.names = FALSE), ]
  resample$obs_id = rep(seq_along(rows), lengths(rows))
  attr(resample, "model") = attr(data, "model")
  resample
}

# EM iterations on a resample, starting from the posterior probabilities of the
# original fit. Returns NULL if a model fit fails or max_it is reached.
refit_linear_predictor = function(resample, fit, newdata, max_it, tol){
  old = NULL
  for(i in seq_len(max_it)){
    mu_models = fit_all_mu_models(resample, 2, fit$mu_formula, approach = "full") %>%
      suppressWarnings()
    if(check_mu_models_convergence(mu_models, 2)){return(NULL)}
    pi_model = fit_mgcv_pi_model_safe_reformat(fit$pi_model$formula, pi_link_name(fit$pi_model), resample)
    if(check_error(pi_model)){return(NULL)}
    new = c(predict(mu_models[[1]], newdata = newdata),
            predict(mu_models[[2]], newdata = newdata),
            predict(pi_model, newdata = newdata))
    if(!all(is.finite(new))){return(NULL)}
    if(!is.null(old) && max(abs(new - old)) < tol){return(new)}
    old = new
    resample = E_step(resample, mu_models, pi_model)
  }
  NULL
}

pi_link_name = function(pi_model){
  if(inherits(pi_model, "gam")){"logit"}else{"logit_simple"}
}
