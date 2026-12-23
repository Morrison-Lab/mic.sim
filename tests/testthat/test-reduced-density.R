reduced_fit = function(data, ..., max_it = 500){
  suppressWarnings(suppressMessages(
    fit_EM(model = "polynomial", approach = "reduced", pre_set_degrees = 1,
           visible_data = data, pi_formula = c == "2" ~ t,
           initial_weighting = 1, max_it = max_it, verbose = 0, ...)
  ))
}

settings = list(
  list(fixed_side = "RC"),
  list(fixed_side = "LC"),
  list(fixed_side = "RC", extra_row = TRUE),
  list(fixed_side = "LC", extra_row = TRUE),
  list(fixed_side = "RC", ecoff = 2),
  list(fixed_side = "LC", ecoff = 2)
)

test_that("the fixed component's probabilities sum to 1 within each tested range", {
  dat = dplyr::bind_rows(
    sim_two_component_data(n = 150, seed = 1),
    sim_two_component_data(n = 150, seed = 2) %>% dplyr::mutate(low_con = -4)
  ) %>% dplyr::select(-dplyr::any_of("obs_id"))
  attr(dat, "scale") = "log"

  for(setting in settings){
    fit = do.call(reduced_fit, c(list(dat, max_it = 5), setting))
    totals = fit$fixed_mass %>%
      dplyr::summarize(.by = c(low_con, high_con), total = sum(mass))
    expect_equal(totals$total, rep(1, nrow(totals)))
  }
})

test_that("the log-likelihood of a reduced fit does not decrease", {
  for(setting in settings[c(1, 3, 5)]){
    fit = do.call(reduced_fit, c(list(sim_two_component_data(n = 400)), setting))
    expect_equal(fit$converge, "YES")
    expect_gt(min(diff(fit$likelihood$loglikelihood)), -1e-6)
  }
})

test_that("the fixed mass matches a hand computation", {
  possible_data = tibble::tibble(
    c = rep(c("1", "2"), 4),
    left_bound = rep(c(0, 1, 2, 2), each = 2),
    right_bound = rep(c(1, 2, Inf, Inf), each = 2),
    low_con = -1, high_con = 2,
    `P(C=c|y,t)` = c(1, 0, 0.7, 0.3, 0.1, 0.9, 0.2, 0.8)
  )
  mass = fixed_component_mass(possible_data, "RC", FALSE, ECOFF = 1)

  expect_equal(mass$left_bound, c(1, 2))
  expect_equal(mass$mass, c(0.3, 1.7) / 2)
})

test_that("estimates with an ecoff are close to the truth", {
  fits = purrr::map(1:8, ~ reduced_fit(sim_two_component_data(n = 500, seed = .x),
                                       fixed_side = "RC", ecoff = 2))
  sigma = purrr::map_dbl(fits, ~ .x$mu_model[[1]]$scale)
  weight = purrr::map_dbl(fits, ~ predict(.x$pi_model, tibble::tibble(t = 5), type = "response"))

  expect_equal(mean(sigma), 1, tolerance = 0.05)
  expect_equal(mean(weight), 0.4, tolerance = 0.05)
})

test_that("the fixed mass used for held-out data covers unseen intervals and ranges", {
  trained = tibble::tibble(low_con = -1, high_con = 3, left_bound = c(1, 3),
                           right_bound = c(2, Inf), weight = c(2, 7), mass = c(2, 7) / 9)
  # with ecoff 1 the allowed intervals are (1,2], (2,3] and (3,Inf]
  seen_range = tibble::tibble(low_con = -1, high_con = 3,
                              left_bound = c(0, 1, 2, 3), right_bound = c(1, 2, 3, Inf))
  new_range = seen_range %>% dplyr::mutate(low_con = -2)

  mass = predict_fixed_mass(seen_range, trained, "RC", FALSE, ECOFF = 1)
  expect_equal(mass$left_bound, 1:3)
  expect_equal(mass$mass, c(2.5, 0.5, 7.5) / 10.5)

  expect_equal(predict_fixed_mass(new_range, trained, "RC", FALSE, ECOFF = 1)$mass,
               rep(1 / 3, 3))
  # only the censored interval is allowed, so its probability is always 1
  expect_equal(predict_fixed_mass(new_range, trained, "RC", FALSE, ECOFF = NA)$mass, 1)
  expect_equal(n_fixed_intervals(-1, 3, "RC", TRUE, NA), 2)
  expect_equal(n_fixed_intervals(-1, 3, "LC", FALSE, 1), 3)
})

test_that("cross-validation works for a reduced model with an ecoff", {
  set.seed(1)
  fit = suppressWarnings(suppressMessages(
    fit_EM(model = "polynomial", approach = "reduced", fixed_side = "RC", ecoff = 2,
           visible_data = sim_two_component_data(n = 150), max_degree = 2, nfolds = 3,
           pi_formula = c == "2" ~ t, initial_weighting = 1, max_it = 200, verbose = 0)))

  expect_equal(nrow(fit$cv_results), 2)
  expect_true(all(is.finite(fit$cv_results$log_likelihood)))
})
