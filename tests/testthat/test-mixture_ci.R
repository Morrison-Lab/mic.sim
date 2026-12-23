fit_overlapping = function(seed = 3, n = 300, ...){
  data = sim_two_component_data(n = n, seed = seed)
  data$farm = rep(seq_len(n / 10), 10)
  fit_EM(visible_data = data, max_it = 2000, verbose = 0, initial_weighting = 1, ...)
}

# Fully parametric model: no smoothing penalty, so the covariance matrix must be
# the inverse of the Hessian of the observed-data log-likelihood.
fit_parametric = function(...){
  fit_overlapping(model = "polynomial", pre_set_degrees = c(2, 1),
                  pi_link = "logit_simple", tol_ll = 1e-9,
                  model_coefficient_tolerance = 1e-8, ...)
}
parametric = fit_parametric()
spline = fit_overlapping(pre_set_degrees = c(4, 4))
last_m_step_se = function(fit, newdata){
  c(predict(fit$mu_model[[1]], newdata, se.fit = TRUE)$se.fit,
    predict(fit$mu_model[[2]], newdata, se.fit = TRUE)$se.fit,
    predict(fit$pi_model, newdata, se.fit = TRUE)$se.fit)
}

test_that("interval_score() is the derivative of the log interval probability", {
  left = c(-Inf, -1, 0, 3, 5, 1)
  right = c(-2, 0, 1, 4, Inf, 1)
  log_prob = function(mean, log_sd){
    ifelse(left == right, dnorm(left, mean, exp(log_sd), log = TRUE),
           log(pnorm(right, mean, exp(log_sd)) - pnorm(left, mean, exp(log_sd))))
  }
  h = 1e-5
  score = interval_score(left, right, 0.4, exp(0.2))
  expect_equal(score$mean, (log_prob(0.4 + h, 0.2) - log_prob(0.4 - h, 0.2)) / (2 * h), tolerance = 1e-6)
  expect_equal(score$log_sd, (log_prob(0.4, 0.2 + h) - log_prob(0.4, 0.2 - h)) / (2 * h), tolerance = 1e-6)
})

test_that("interval_score() stays finite when the interval probability underflows", {
  # For left >> mean the interval behaves like an exact value at its near end
  score = interval_score(c(100, -Inf), c(101, -100), 0, 1)
  expect_equal(score$mean, c(100, -100), tolerance = 1e-3)
  expect_equal(score$log_sd, c(1e4, 1e4), tolerance = 1e-3)
})

test_that("observed covariance is the inverse Hessian of the observed log-likelihood", {
  fit = parametric
  expect_identical(fit$converge, "YES")
  data = fit$possible_data %>% dplyr::filter(c == "1")
  design = linear_predictor_matrix(fit, data)
  n = nrow(data)
  k = length(coef(fit$mu_model[[1]]))
  l = length(coef(fit$mu_model[[2]]))
  observed_log_likelihood = function(theta){
    eta = drop(design %*% theta)
    prob = function(mean, sd){pnorm(data$right_bound, mean, sd) - pnorm(data$left_bound, mean, sd)}
    p = plogis(eta[2 * n + 1:n])
    sum(log((1 - p) * prob(eta[1:n], exp(theta[k + 1])) + p * prob(eta[n + 1:n], exp(theta[k + l + 2]))))
  }
  theta = mixture_coefficients(fit)
  expect_equal(observed_log_likelihood(theta), tail(fit$likelihood$loglikelihood, 1), tolerance = 1e-6)
  # poly() coefficients are on very different scales, so step sizes follow the SEs
  step = sqrt(diag(observed_covariance(fit)))
  hessian = optimHess(theta, observed_log_likelihood, control = list(parscale = step, fnscale = -1, ndeps = rep(1e-2, length(theta))))
  numeric_se = sqrt(rowSums((design %*% solve(-hessian)) * design))
  analytic_se = sqrt(rowSums((design %*% observed_covariance(fit)) * design))
  expect_equal(analytic_se, numeric_se, tolerance = 2e-3)
})

test_that("unknown membership widens the intervals when components overlap", {
  newdata = data.frame(t = c(1, 5, 9))
  ci = mixture_ci(spline, newdata)
  expect_identical(ci$parameter, rep(c("mu_1", "mu_2", "pi_2"), each = 3))
  expect_equal(ci$estimate[1:3], unname(predict(spline$mu_model[[1]], newdata)))
  expect_equal(ci$estimate[7:9], as.numeric(predict(spline$pi_model, newdata, type = "response")))
  expect_true(all(ci$se > last_m_step_se(spline, newdata)))
  expect_true(all(ci$lower < ci$estimate & ci$estimate < ci$upper))
  expect_true(all(ci$lower[7:9] > 0 & ci$upper[7:9] < 1))
  missing_information = attr(ci, "missing_information")
  expect_true(missing_information > 0 && missing_information < 1)
})

test_that("the correction vanishes when membership is known", {
  known = spline
  known$possible_data$`P(C=c|y,t)` = round(known$possible_data$`P(C=c|y,t)`)
  newdata = data.frame(t = c(1, 5, 9))
  expect_equal(mixture_ci(known, newdata)$se, unname(last_m_step_se(known, newdata)), tolerance = 1e-4)
})

test_that("contrast = TRUE gives the change from the first row", {
  newdata = data.frame(t = c(1, 5, 9))
  ci = mixture_ci(parametric, newdata)
  change = mixture_ci(parametric, newdata, contrast = TRUE)
  expect_identical(change$t, rep(c(5, 9), 3))
  expect_equal(change$estimate[1:2], ci$estimate[2:3] - ci$estimate[1])
  expect_equal(change$estimate[5:6], qlogis(ci$estimate[8:9]) - qlogis(ci$estimate[7]))
  # weight model is logit(pi) = a + b t, so the change over 8 units is 8 b
  covariance = observed_covariance(parametric)
  expect_equal(change$se[6], 8 * sqrt(covariance[nrow(covariance), ncol(covariance)]))
})

test_that("clusters of size one change nothing, and duplicated data double the variance", {
  newdata = data.frame(t = c(1, 9))
  independent = mixture_ci(parametric, newdata)
  singletons = mixture_ci(parametric, newdata, cluster = "obs_id")
  expect_equal(singletons$se, independent$se, tolerance = 1e-10)

  data = sim_two_component_data(n = 300, seed = 3)
  data$original = seq_len(300)
  twice = fit_EM(visible_data = rbind(data, data) %>% `attr<-`("scale", "log"),
                 model = "polynomial", pre_set_degrees = c(2, 1), pi_link = "logit_simple",
                 tol_ll = 1e-9, model_coefficient_tolerance = 1e-8,
                 max_it = 2000, verbose = 0, initial_weighting = 1)
  naive = mixture_ci(twice, newdata)
  clustered = mixture_ci(twice, newdata, cluster = "original")
  expect_equal(naive$se, independent$se / sqrt(2), tolerance = 1e-3)
  expect_gt(min(clustered$se / naive$se), 1.2)
})

test_that("bootstrap intervals run for observations and clusters", {
  newdata = data.frame(t = c(1, 9))
  set.seed(1)
  ci = mixture_ci(parametric, newdata, method = "bootstrap", n_boot = 5, tol = 0.01)
  expect_identical(attr(ci, "n_converged"), 5L)
  expect_equal(ci$estimate, mixture_ci(parametric, newdata)$estimate)
  expect_true(all(ci$se > 0))
  set.seed(1)
  again = mixture_ci(parametric, newdata, method = "bootstrap", n_boot = 5, tol = 0.01)
  expect_identical(ci, again)
  clustered = mixture_ci(parametric, newdata, method = "bootstrap", n_boot = 3, tol = 0.01,
                         cluster = "farm", contrast = TRUE)
  expect_identical(nrow(clustered), 3L)
})

test_that("draw_resample() keeps component rows and clusters together", {
  data = parametric$possible_data
  set.seed(2)
  resample = draw_resample(data)
  expect_identical(nrow(resample), nrow(data))
  expect_true(all(table(resample$obs_id, resample$c) == 1))
  posterior_sum = tapply(resample$`P(C=c|y,t)`, resample$obs_id, sum)
  expect_equal(as.numeric(posterior_sum), rep(1, 300))

  # 30 farms with 10 observations each: every farm appears a multiple of 10 times
  by_farm = draw_resample(data, "farm")
  counts = table(by_farm$farm[by_farm$c == "1"])
  expect_true(all(counts %% 10 == 0))
  expect_identical(sum(counts), 300L)
  expect_lt(length(counts), 30)
  copies = table(table(by_farm$t[by_farm$c == "1" & by_farm$farm == names(counts)[1]]))
  expect_length(copies, 1)
})

test_that("a bootstrap refit on the original data returns the original estimates", {
  newdata = data.frame(t = c(1, 5, 9))
  refit = refit_linear_predictor(parametric$possible_data, parametric, newdata, max_it = 50, tol = 1e-4)
  expect_equal(unname(refit), drop(linear_predictor_matrix(parametric, newdata) %*% mixture_coefficients(parametric)),
               tolerance = 1e-3)
})

test_that("unsupported input gives an error", {
  newdata = data.frame(t = 1)
  expect_error(mixture_ci(parametric, newdata, level = 95), "between 0 and 1")
  expect_error(mixture_ci(parametric, newdata, cluster = "herd"), "name of a column")
  expect_error(mixture_ci(parametric, newdata, contrast = TRUE), "at least one row")
  reduced = parametric
  reduced$fixed_side = "RC"
  expect_error(mixture_ci(reduced, newdata), "approach = 'full'")
  failed = parametric
  failed$converge = "NO"
  expect_error(mixture_ci(failed, newdata), "did not converge")
  expect_error(mixture_ci(parametric, data.frame(t = NA_real_)), "missing values")
  repeated = parametric
  repeated$possible_data$obs_id[repeated$possible_data$obs_id == 2] = 1
  expect_error(mixture_ci(repeated, newdata), "exactly once")
  stopped = parametric
  stopped$converge = "iterations"
  expect_warning(mixture_ci(stopped, newdata), "before converging")
})

test_that("plot_fm() bands use the corrected standard errors", {
  bands = get_two_comp_ci(spline)
  ci = mixture_ci(spline, data.frame(t = unique(bands$t)))
  expect_equal(bands$c1pred_se[1:300], ci$se[1:300])
  expect_equal(unname(bands$c2pred_ub[1:300]), ci$estimate[301:600] + 1.96 * ci$se[301:600])
  expect_s3_class(suppressMessages(plot_fm(spline)), "patchwork")
})

test_that("plot bands fall back to the last M step with a warning", {
  newdata = data.frame(t = c(1, 5, 9))
  failed = spline
  failed$converge = "NO"
  expect_warning(se <- plot_standard_errors(failed, newdata), "too narrow")
  expect_equal(unname(unlist(se)), unname(last_m_step_se(spline, newdata)))
  # a reduced model has no mixture intervals, so only the weight SE is returned
  reduced = spline
  reduced$fixed_side = "RC"
  expect_no_warning(se <- plot_standard_errors(reduced, newdata))
  expect_length(se$pi_2, 3)
})
