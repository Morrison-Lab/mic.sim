#' @noRd
single_cv_all = function(model = "surv",
                         approach = "full",
                         degrees,
                         visible_data,
                         nfolds,
                         non_linear_term = "t",
                         covariates = NULL,
                         pi_formula = c == "2" ~ s(t),
                         fixed_side = NULL,
                         extra_row = FALSE,
                         ecoff = NA,
                         max_it = 3000,
                         ncomp = 2,
                         tol_ll = 1e-6,
                         pi_link = "logit",
                         verbose = 3,
                         model_coefficient_tolerance = 0.00001,
                         maxiter_survreg = 30,
                         initial_weighting = 3,
                         sd_initial = 0.2,
                         scale = NULL,
                         reruns_allowed = 3,
                         max_out_break = FALSE) {
  for(i in 1:(1+reruns_allowed)){
    if(verbose > 0){
      message("CV for degrees ", paste(degrees, collapse = ", "), "; attempt ", i)
    }

    # one assignment per attempt, so that every observation is held out exactly once
    folded_data = assign_folds(visible_data, nfolds)

    placeholder = matrix(data = NaN, nrow = nfolds, ncol = 1)

    for(j in 1:nfolds){
     fold_likelihood_j = get_fold_likelihood_all_safe(#_safe_single_output(
        model = model,
        approach = approach,
        i = j,
        visible_data = folded_data,
        degrees,
        non_linear_term = non_linear_term,
        covariates = covariates,
        pi_formula = pi_formula,
        fixed_side = fixed_side,
        extra_row = extra_row,
        ecoff = ecoff,
        max_it = max_it,
        ncomp = ncomp,
        tol_ll = tol_ll,
        pi_link = pi_link,
        verbose = verbose,
        model_coefficient_tolerance = model_coefficient_tolerance,
        maxiter_survreg = maxiter_survreg,
        initial_weighting = initial_weighting,
        sd_initial = sd_initial,
        scale = scale,
        max_out_break = max_out_break
      )

     if(is.nan(fold_likelihood_j) | is.na(fold_likelihood_j)){
       if(verbose > 0){
         message("likelihood not found, moving to next repeat if available")
       }
       break
     }else{
       placeholder[j,] = fold_likelihood_j
     }

    }

    fold_output = tibble(fold_likelihood = as.vector(placeholder))

    rep = i - 1

    if((fold_output %>% filter(is.nan(fold_likelihood) | is.na(fold_likelihood)) %>% nrow()) == 0){
      break
    }

  }

  tibble(fold_output, add_all_degrees_to_fold_likelihood(fold_output, degrees, nfolds)) %>%
    mutate(repeats = rep) %>%
    return()
}


add_single_degree_to_fold_likelihood = function(df, i, j, nfolds){
  tibble(!!paste0("degree_", i) := rep(j,nfolds))
}

add_all_degrees_to_fold_likelihood = function(df, degrees, nfolds){
  map2_dfc(1:length(degrees), degrees, ~add_single_degree_to_fold_likelihood(df, .x, .y, nfolds))
}

# Balanced random assignment: fold sizes differ by at most one observation.
assign_folds = function(visible_data, nfolds){
  n_obs = nrow(visible_data)
  if(length(nfolds) != 1 || is.na(nfolds) || nfolds %% 1 != 0 || nfolds < 2 || nfolds > n_obs){
    stop("nfolds must be a single whole number between 2 and the number of observations", call. = FALSE)
  }
  visible_data %>%
    ungroup() %>%
    mutate(fold = sample(rep_len(seq_len(nfolds), n_obs))) %>%
    return()
}
