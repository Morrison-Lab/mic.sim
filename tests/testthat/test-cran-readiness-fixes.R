quiet = function(x) suppressWarnings(suppressMessages(x))

test_that("assign_folds() holds out every observation exactly once, in balanced folds", {
  set.seed(1)
  folded = assign_folds(tibble::tibble(x = 1:23), 10)

  expect_equal(sort(unique(folded$fold)), 1:10)
  expect_true(all(table(folded$fold) %in% 2:3))
  expect_error(assign_folds(tibble::tibble(x = 1:3), 5), "nfolds")
  expect_error(assign_folds(tibble::tibble(x = 1:3), 1), "nfolds")
  expect_error(assign_folds(tibble::tibble(x = 1:5), 2.9), "whole number")
})

test_that("single_cv_all() uses one fold assignment for all folds of an attempt", {
  dat = sim_two_component_data(n = 60) %>% dplyr::mutate(row = dplyr::row_number())
  held_out = list()
  local_mocked_bindings(
    get_fold_likelihood_all_safe = function(i, visible_data, ...){
      held_out[[i]] <<- visible_data$row[visible_data$fold == i]
      0
    }
  )

  single_cv_all(degrees = c(2, 2), visible_data = dat, nfolds = 10, verbose = 0)

  expect_length(held_out, 10)
  expect_equal(sort(unlist(held_out)), 1:60)
})

test_that("fit_EM() uses non_linear_term and covariates in the initial weights", {
  dat = sim_two_component_data(n = 200) %>% dplyr::rename(yr = t)
  dat$site = rep(c(0, 1), 100)
  attr(dat, "scale") = "log"
  fit_with = function(data, term, pi_formula){
    quiet(fit_EM(model = "polynomial", pre_set_degrees = c(1, 1),
                 visible_data = data, non_linear_term = term,
                 covariates = "site", pi_formula = pi_formula,
                 max_it = 300, verbose = 0))
  }

  fit_yr = fit_with(dat, "yr", c == "2" ~ yr)
  fit_t = fit_with(dplyr::rename(dat, t = yr), "t", c == "2" ~ t)

  expect_equal(fit_yr$converge, "YES")
  expect_equal(unname(coef(fit_yr$mu_model[[1]])), unname(coef(fit_t$mu_model[[1]])))
  # the covariate also has to reach the first E step
  seen = NULL
  local_mocked_bindings(
    first_E_step = function(..., non_linear_term, covariates){stop("unused")},
    EM_algorithm = function(..., non_linear_term, covariates){
      seen <<- list(non_linear_term, covariates)
      list()
    }
  )
  fit_with(dat, "yr", c == "2" ~ yr)
  expect_equal(seen, list("yr", "site"))
})

test_that("fit_EM() checks approach and fixed_side before cross-validation", {
  dat = sim_two_component_data(n = 50)
  local_mocked_bindings(full_cv = function(...) stop("cross-validation started"))

  expect_error(fit_EM(visible_data = dat, approach = "reduced"), "fixed_side")
  expect_error(fit_EM(visible_data = dat, approach = "reduced", fixed_side = "UC"),
               "fixed_side")
  expect_error(fit_EM(visible_data = dat, approach = "partial"), "approach")
})

test_that("fit_EM() warns when cross-validation fails for every degree set", {
  dat = sim_two_component_data(n = 50)
  local_mocked_bindings(get_fold_likelihood_all_safe = function(...) NaN)

  local_mocked_bindings(EM_algorithm = function(...) list())

  expect_warning(
    fit <- fit_EM(visible_data = dat, max_degree = 3, nfolds = 2, verbose = 0),
    "Cross-validation failed for every degree set")
  expect_true(all(is.na(fit$cv_results$log_likelihood)))
})

test_that("EM_algorithm() returns when the first M step fails", {
  local_mocked_bindings(check_mu_models_convergence = function(...) TRUE)
  res = quiet(EM_algorithm(sim_two_component_data(n = 100), max_it = 5, verbose = 0))

  expect_equal(res$converge, "NO")
  expect_null(res$pi_model)
})

test_that("a failure in the last allowed iteration is reported as a failure", {
  real_check = check_mu_models_convergence
  for(fit in list(
    function(d) EM_algorithm(d, max_it = 2, verbose = 0),
    function(d) EM_algorithm_reduced("RC", visible_data = d, max_it = 2, verbose = 0)
  )){
    calls = 0
    local_mocked_bindings(check_mu_models_convergence = function(...){
      calls <<- calls + 1
      if(calls == 2) TRUE else real_check(...)
    })
    expect_equal(quiet(fit(sim_two_component_data(n = 100)))$converge, "NO")
  }
})

test_that("running out of iterations is reported as 'iterations'", {
  dat = sim_two_component_data(n = 100)
  for(max_it in 1:2){
    expect_equal(quiet(EM_algorithm(dat, max_it = max_it, verbose = 0))$converge,
                 "iterations")
  }
})

test_that("fitting and cross-validation place the ecoff at the same log2 cutoff", {
  expect_equal(ecoff_to_log2("<=0.12"), -3)
  expect_equal(ecoff_to_log2(0.12), -3)
  expect_equal(ecoff_to_log2(8), 3)
  expect_true(is.na(ecoff_to_log2(NA)))

  seen = NULL
  local_mocked_bindings(calculate_fold_likelihood.reduced = function(..., ECOFF){
    seen <<- ECOFF
    0
  })
  calculate_fold_likelihood_all(NULL, NULL, NULL, approach = "reduced",
                                fixed_side = "RC", ecoff = "0.12", converge = "YES")
  expect_equal(seen, -3)
})

test_that("initial_weighting_reduced() rejects an invalid fixed_side", {
  expect_error(
    initial_weighting_reduced(sim_two_component_data(n = 20), "XX", FALSE, NA),
    "fixed_side must be")
})

test_that("concentration_by_covariate is matched and put on the scale of the data", {
  raw = tibble::tibble(
    mic = c("<=1", "2", ">4", "<=2", "4", ">8"),
    lab = rep(c("a", "b"), each = 3)
  )
  limits = tibble::tibble(lab = c("a", "b"), low_con = c(1, 2), high_con = c(4, 8))

  on_log = import_mics_with_metadata(raw, "mic", "lab",
                                     concentration_by_covariate = limits)
  on_mic = import_mics_with_metadata(raw, "mic", "lab", scale = "MIC",
                                     concentration_by_covariate = limits)

  expect_equal(on_log$low_con, rep(c(0, 1), each = 3))
  expect_equal(on_log$high_con, rep(c(2, 3), each = 3))
  expect_equal(on_mic$low_con, rep(c(1, 2), each = 3))
  expect_equal(attr(on_log, "scale"), "log")
})

test_that("log_reg() splits honour strict and rounded breakpoints", {
  below = function(split) log2(c(4, 8, 16)) <= log2_upper_limit(split)
  above = function(split) log2(c(4, 8, 16)) >= log2_lower_limit(split)

  expect_equal(below("<=8"), c(TRUE, TRUE, FALSE))
  expect_equal(below(8), c(TRUE, TRUE, FALSE))
  expect_equal(below("<8"), c(TRUE, FALSE, FALSE))
  expect_equal(above(">=8"), c(FALSE, TRUE, TRUE))
  expect_equal(above(">8"), c(FALSE, FALSE, TRUE))
  # rounded labels, for data imported with and without round = TRUE
  for(label in c(0.25, 0.12, 0.06, 0.03, 0.016, 0.015, 0.008)){
    for(mic in list(log2(label), round(log2(label)))){
      expect_true(mic <= log2_upper_limit(label))
      expect_true(mic + 1 > log2_upper_limit(label))
      expect_true(mic >= log2_lower_limit(label))
      expect_true(mic - 1 < log2_lower_limit(label))
      expect_false(mic <= log2_upper_limit(paste0("<", label)))
      expect_false(mic >= log2_lower_limit(paste0(">", label)))
    }
  }
})

test_that("log_reg(data_type = 'import') accepts a separate column of signs", {
  set.seed(1)
  raw = data.frame(mic = sample(c(1, 2, 4, 8), 100, replace = TRUE), t = runif(100, 0, 5))
  raw$sign = ifelse(raw$mic == 8, ">", ifelse(raw$mic == 1, "<=", "="))
  raw$combined = paste0(ifelse(raw$sign == "=", "", raw$sign), raw$mic)
  fit = function(drug){
    log_reg(raw, data_type = "import", drug = drug, date_col = "t",
            date_type = "decimal", ecoff = "8")
  }

  # ">8" is above an ecoff of 8
  expect_equal(fit(c("mic", "sign"))$y, as.numeric(raw$mic == 8))
  expect_equal(fit(c("mic", "sign"))$y, fit("combined")$y)
})

test_that("log_reg() rejects a missing split", {
  raw = data.frame(mic = c("1", "2"), t = 1:2)
  for(split_by in c("ecoff", "visual_split", "s_breakpoint", "r_breakpoint")){
    expect_error(
      log_reg(raw, split_by = split_by, data_type = "import", drug = "mic",
              date_col = "t", date_type = "decimal", ecoff = NA, visual_split = NA,
              s_breakpoint = NA, r_breakpoint = NA),
      paste("no", split_by, "provided"))
  }
})

test_that("preview_data() colors a covariate with two or more levels", {
  dat = sim_two_component_data(n = 60)
  for(n_levels in 2:4){
    dat$site = rep_len(letters[seq_len(n_levels)], nrow(dat))
    built = quiet(ggplot2::ggplot_build(preview_data(dat, covariate = "site")))
    drawn = unique(unlist(lapply(built$data, function(layer) layer$colour)))
    expect_length(drawn, n_levels)
  }
  expect_error(preview_data(dat, covariate = "ward"), "name of a column")
})
