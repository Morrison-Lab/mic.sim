# Regression tests for two bugs that #2 found and left unfixed.

test_that("EM_algorithm_reduced() returns when the first M step fails to converge", {
  dat <- sim_two_component_data(n = 150)
  # Force the "mu model did not converge" exit on the first iteration, which
  # used to leave pi_model_new undefined at the return().
  testthat::local_mocked_bindings(check_mu_models_convergence = function(...) TRUE)

  res <- suppressMessages(suppressWarnings(
    EM_algorithm_reduced(
      fixed_side = "RC", visible_data = dat, max_it = 5, verbose = 0
    )
  ))

  expect_equal(res$converge, "NO")
  expect_equal(res$steps, 1)
  expect_null(res$pi_model)
})

test_that("log_reg(data_type = 'import') splits raw MICs at the ecoff", {
  mics <- c("<=0.25", "0.5", "1", "2", "4", ">8", "0.5", "1", "2", "4", "8", ">8")
  dat <- data.frame(t = seq(0, 11), MIC = mics)

  fit <- suppressMessages(suppressWarnings(
    log_reg(dat, split_by = "ecoff", data_type = "import", drug = "MIC",
            date_col = "t", date_type = "decimal", first_year = NULL, ecoff = 1)
  ))

  expect_s3_class(fit, "gam")
  # MICs above the ecoff of 1 are non-wild-type (1); the rest are wild-type (0).
  raw <- readr::parse_number(mics)
  expect_equal(sum(fit$y), sum(raw > 1))
  expect_equal(length(fit$y), length(mics))
})

test_that("log_reg() still fits on possible_data inputs", {
  dat <- sim_two_component_data(n = 200)
  fit_em <- suppressMessages(suppressWarnings(
    fit_EM(model = "pspline", approach = "full", pre_set_degrees = c(2, 2),
           visible_data = dat, max_it = 5, verbose = 0)
  ))
  fit_pd <- suppressMessages(suppressWarnings(
    log_reg(fit_em$possible_data, split_by = "ecoff", data_type = "possible_data",
            drug = NULL, date_col = "t", date_type = "decimal",
            first_year = NULL, ecoff = 2)
  ))
  expect_s3_class(fit_pd, "gam")
})
