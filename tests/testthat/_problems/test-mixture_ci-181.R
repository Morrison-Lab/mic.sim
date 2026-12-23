# Extracted from test-mixture_ci.R:181

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "mic.sim", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
fit_overlapping = function(seed = 3, n = 300, ...){
  data = sim_two_component_data(n = n, seed = seed)
  data$farm = rep(seq_len(n / 10), 10)
  fit_EM(visible_data = data, max_it = 2000, verbose = 0, initial_weighting = 1, ...)
}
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

# test -------------------------------------------------------------------------
bands = get_two_comp_ci(spline)
ci = mixture_ci(spline, data.frame(t = unique(bands$t)))
expect_equal(bands$c1pred_se[1:300], ci$se[1:300])
expect_equal(bands$c2pred_ub[1:300], ci$estimate[301:600] + 1.96 * ci$se[301:600])
