#' @noRd
fit_all_mu_models = function(possible_data, ncomp, mu_formula, approach = NULL, fixed_side = NULL, maxiter_survreg = 30){
  fitted_comp = if(identical(approach, "full")){
    seq_len(ncomp)
  }else{
    fitted_components(ncomp, fixed_side)
  }
  if(!is.list(mu_formula)){
    mu_formula = list(mu_formula)
  }
  if(length(mu_formula) < length(fitted_comp) && ((length(fitted_comp) %% length(mu_formula)) %% length(mu_formula)) == 0){
    # a single formula is reused for every component
    mu_formula = rep(mu_formula, (length(fitted_comp) / length(mu_formula)) )
  }

  if(is.list(mu_formula) && length(mu_formula) == length(fitted_comp)){

    if(attr(possible_data, "model") %in% c("surv", "polynomial")){
      mu_models_new = purrr::map2(fitted_comp, mu_formula, ~fit_mu_model_safe_formatted(possible_data = possible_data, pred_comp = .x, mu_formula = .y, maxiter_survreg = maxiter_survreg))
      mu_models_new = purrr::map(mu_models_new, ~set_model_attr(.x, possible_data))
      attr(mu_models_new, "model") <- attr(possible_data, "model")
    }else if(attr(possible_data, "model") == "mgcv"){
      mu_models_new = purrr::map2(fitted_comp, mu_formula, ~fit_mu_model.mgcv(possible_data = possible_data, pred_comp = .x, mu_formula = .y))
      mu_models_new = purrr::map(mu_models_new, ~set_model_attr(.x, possible_data))
      attr(mu_models_new, "model") <- attr(possible_data, "model")
    }else{
      stop("model must be 'surv', 'polynomial', or 'mgcv'", call. = FALSE)
    }

  }else{
    stop("mu_formula should be a list of formulas equal to the number of component means being estimated or a single formula to be repeated for all the components", call. = FALSE)
  }

  attr(mu_models_new, "fixed_side") <- fixed_side
  return(mu_models_new)
}


set_model_attr = function(model, possible_data){attr(model, "model")  = attr(possible_data, "model")
return(model)}

fit_all_mu_models.mgcv = function(possible_data, ncomp, mu_formula){
  mu_models_new = purrr::map(1:ncomp, ~fit_mu_model.mgcv(possible_data = possible_data, pred_comp = .x, mu_formula = mu_formula))
  mu_models_new = purrr::map(mu_models_new, ~set_model_attr(.x, possible_data))
  attr(mu_models_new, "model") <- attr(possible_data, "model")
  return(mu_models_new)
}

fit_all_mu_models.polynomial = function(possible_data, ncomp, mu_formula, maxiter_survreg = 30){
  mu_models_new = purrr::map2(1:ncomp, mu_formula, ~fit_mu_model(possible_data = possible_data, pred_comp = .x, mu_formula = .y, maxiter_survreg = maxiter_survreg))
  mu_models_new = purrr::map(mu_models_new, ~set_model_attr(.x, possible_data))
  attr(mu_models_new, "model") <- attr(possible_data, "model")
  return(mu_models_new)
}

fit_all_mu_models.surv.split = function(possible_data, ncomp, mu_formula, maxiter_survreg){
  mu_models_new = purrr::map2(1:ncomp, mu_formula, ~fit_mu_model(possible_data = possible_data, pred_comp = .x, mu_formula = .y, maxiter_survreg = maxiter_survreg))
  mu_models_new = purrr::map(mu_models_new, ~set_model_attr(.x, possible_data))
  attr(mu_models_new, "model") <- attr(possible_data, "model")
  return(mu_models_new)
} ##note is identical to fit_all_mu_models.polynomial

# fit_all_mu_models = function(possible_data, ncomp, mu_formula, maxiter_survreg = 30){
#   if(attr(possible_data, "model") == "mgcv"){
#     fit_all_mu_models.mgcv(possible_data, ncomp, mu_formula) %>% return()
#   }else if(attr(possible_data, "model") == "polynomial"){
#     fit_all_mu_models.polynomial(possible_data, ncomp, mu_formula, maxiter_survreg) %>% return()
#   }else if(attr(possible_data, "model") == "surv" & is.list(mu_formula) && length(mu_formula) == ncomp){
#     fit_all_mu_models.surv.split(possible_data, ncomp, mu_formula, maxiter_survreg) %>% return()
#   }else {
#     fit_all_mu_models.surv(possible_data, ncomp, mu_formula, maxiter_survreg) %>% return()
#   }
# }

# Which components have their mean estimated: all of them, or the one that is
# not on the fixed side in a reduced model.
fitted_components = function(ncomp, fixed_side = NULL){
  if(is.null(fixed_side)){
    return(seq_len(ncomp))
  }
  if(!fixed_side %in% c("LC", "RC")){
    stop("Invalid value of fixed side, use 'LC', 'RC', or 'NULL'", call. = FALSE)
  }
  if(fixed_side == "LC") 2 else 1
}
