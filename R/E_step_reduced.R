#' @noRd
E_step_reduced = function(possible_data, mu_models, pi_model, fixed_side, extra_row, ECOFF){
  fixed_mass = fixed_component_mass(possible_data, fixed_side, extra_row, ECOFF)
  possible_data %<>% calculate_density_obs_reduced(., mu_models, fixed_side, extra_row, ECOFF, fixed_mass) %>%
    pi_model_predictions(., pi_model) %>%
    calculate_new_weights() %>% return()
}



# P(Y|t,c) for both components. The fixed component has no Gaussian model: it is a
# discrete distribution (fixed_mass) over the intervals it is allowed to produce.
calculate_density_obs_reduced = function(possible_data, mu_models, fixed_side, extra_row, ECOFF, fixed_mass){
  calculate_support_reduced(possible_data, mu_models, fixed_side, extra_row, ECOFF) %>%
    left_join(fixed_mass, by = fixed_mass_keys) %>%
    mutate(
      `P(Y|t,c)` = if_else(c == fixed_component(fixed_side),
                           `P(Y|t,c)` * coalesce(mass, 0),
                           `P(Y|t,c)`)
    ) %>%
    select(-mass) %>%
    return()
}

fixed_component = function(fixed_side){
  if(fixed_side == "RC") "2" else "1"
}

# The intervals an observation can fall in depend on the tested range, so the
# distribution is estimated, and sums to 1, within each tested range.
fixed_mass_keys = c("low_con", "high_con", "left_bound", "right_bound")

# M step for the fixed component: its probability of each allowed interval is that
# interval's share of the component's posterior weight.
fixed_component_mass = function(possible_data, fixed_side, extra_row, ECOFF){
  possible_data %>%
    filter(c == fixed_component(fixed_side),
           is_fixed_support(left_bound, right_bound, low_con, high_con, fixed_side, extra_row, ECOFF)) %>%
    summarize(.by = all_of(fixed_mass_keys), weight = sum(`P(C=c|y,t)`)) %>%
    mutate(.by = c(low_con, high_con),
           # if the component has no weight at all, spread it evenly
           mass = if(sum(weight) > 0) weight / sum(weight) else 1 / n()) %>%
    return()
}

# The fixed component's distribution for new data. A held-out fold can contain an
# interval or a tested range that the training folds do not, so half an observation
# is added to each interval the component can produce.
predict_fixed_mass = function(new_data, trained_mass, fixed_side, extra_row, ECOFF){
  range_totals = trained_mass %>%
    summarize(.by = c(low_con, high_con), range_weight = sum(weight))

  new_data %>%
    distinct(pick(all_of(fixed_mass_keys))) %>%
    filter(is_fixed_support(left_bound, right_bound, low_con, high_con, fixed_side, extra_row, ECOFF)) %>%
    left_join(trained_mass, by = fixed_mass_keys) %>%
    left_join(range_totals, by = c("low_con", "high_con")) %>%
    mutate(
      n_intervals = n_fixed_intervals(low_con, high_con, fixed_side, extra_row, ECOFF),
      mass = (coalesce(weight, 0) + 0.5) / (coalesce(range_weight, 0) + 0.5 * n_intervals)
    ) %>%
    select(all_of(fixed_mass_keys), mass) %>%
    return()
}

# Number of intervals the fixed component can produce: the censored one, plus the
# two-fold dilution steps between the cutoff and the end of the tested range.
n_fixed_intervals = function(low_con, high_con, fixed_side, extra_row, ECOFF){
  steps = if(!is.na(ECOFF)){
    if(fixed_side == "RC") high_con - ECOFF else ECOFF - low_con
  }else{
    as.numeric(extra_row)
  }
  1 + pmin(pmax(round(steps), 0), round(high_con - low_con))
}

is_fixed_support = function(left_bound, right_bound, low_con, high_con, fixed_side, extra_row, ECOFF){
  if(!is.na(ECOFF)){
    if(fixed_side == "RC") right_bound == Inf | left_bound >= ECOFF else left_bound == -Inf | right_bound <= ECOFF
  }else if(fixed_side == "RC"){
    right_bound == Inf | (extra_row & right_bound == high_con)
  }else{
    left_bound == -Inf | (extra_row & left_bound == low_con)
  }
}

# The Gaussian density of the estimated component, and an indicator of the allowed
# intervals for the fixed one.
calculate_support_reduced = function(possible_data, mu_models, fixed_side, extra_row, ECOFF){
  if(is.na(ECOFF)){
  if(fixed_side == "RC" & !extra_row){
    possible_data %>%
      mutate(
        `E[Y|t,c]` = if_else(c == 1, predict(mu_models[[1]], newdata = possible_data), NA_real_),
        `sd[Y|t,c]` = if_else(c == 1, get_scale(mu_models[[1]]), NA_real_),
        `P(Y|t,c)` = case_when(
          c == 1 & left_bound == right_bound ~ dnorm(x = left_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`),
          c == 1 & left_bound <= `E[Y|t,c]` ~ pnorm(right_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`) -
            pnorm(left_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`),
          c == 1 ~ pnorm(left_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`, lower.tail = FALSE) -
            pnorm(right_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`, lower.tail = FALSE),
          TRUE ~ (right_bound == Inf) %>% as.numeric()
        )
      )
  }else if(fixed_side == "LC" & !extra_row){
    possible_data %>%
      mutate(
        `E[Y|t,c]` = if_else(c == 2, predict(mu_models[[1]], newdata = possible_data), NA_real_),
        `sd[Y|t,c]` = if_else(c == 2, get_scale(mu_models[[1]]), NA_real_),
        `P(Y|t,c)` = case_when(
          c == 2 & left_bound == right_bound ~ dnorm(x = left_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`),
          c == 2 & left_bound <= `E[Y|t,c]` ~ pnorm(right_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`) -
            pnorm(left_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`),
          c == 2 ~ pnorm(left_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`, lower.tail = FALSE) -
            pnorm(right_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`, lower.tail = FALSE),
          TRUE ~ (left_bound == -Inf ) %>% as.numeric()
        )
      )
  }else if(fixed_side == "RC" & extra_row){
    possible_data %>%
      mutate(
        `E[Y|t,c]` = if_else(c == 1, predict(mu_models[[1]], newdata = possible_data), NA_real_),
        `sd[Y|t,c]` = if_else(c == 1, get_scale(mu_models[[1]]), NA_real_),
        `P(Y|t,c)` = case_when(
          c == 1 & left_bound == right_bound ~ dnorm(x = left_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`),
          c == 1 & left_bound <= `E[Y|t,c]` ~ pnorm(right_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`) -
            pnorm(left_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`),
          c == 1 ~ pnorm(left_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`, lower.tail = FALSE) -
            pnorm(right_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`, lower.tail = FALSE),
          TRUE ~ (right_bound == Inf | right_bound == high_con) %>% as.numeric()
        )
      )
  }else if(fixed_side == "LC" & extra_row){
    possible_data %>%
      mutate(
        `E[Y|t,c]` = if_else(c == 2, predict(mu_models[[1]], newdata = possible_data), NA_real_),
        `sd[Y|t,c]` = if_else(c == 2, get_scale(mu_models[[1]]), NA_real_),
        `P(Y|t,c)` = case_when(
          c == 2 & left_bound == right_bound ~ dnorm(x = left_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`),
          c == 2 & left_bound <= `E[Y|t,c]` ~ pnorm(right_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`) -
            pnorm(left_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`),
          c == 2 ~ pnorm(left_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`, lower.tail = FALSE) -
            pnorm(right_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`, lower.tail = FALSE),
          TRUE ~ (left_bound == -Inf | left_bound == low_con) %>% as.numeric()
        )
      )
  }else{
    stop("Invalid value for either fixed_side or extra_row", call. = FALSE)
  }
  }else{
    if(fixed_side == "RC"){
      possible_data %>%
        mutate(
          `E[Y|t,c]` = if_else(c == 1, predict(mu_models[[1]], newdata = possible_data), NA_real_),
          `sd[Y|t,c]` = if_else(c == 1, get_scale(mu_models[[1]]), NA_real_),
          `P(Y|t,c)` = case_when(
            c == 1 & left_bound == right_bound ~ dnorm(x = left_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`),
            c == 1 & left_bound <= `E[Y|t,c]` ~ pnorm(right_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`) -
              pnorm(left_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`),
            c == 1 ~ pnorm(left_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`, lower.tail = FALSE) -
              pnorm(right_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`, lower.tail = FALSE),
            TRUE ~ (right_bound == Inf | left_bound >= ECOFF) %>% as.numeric()
          )
        )
    }else if(fixed_side == "LC"){
      possible_data %>%
        mutate(
          `E[Y|t,c]` = if_else(c == 2, predict(mu_models[[1]], newdata = possible_data), NA_real_),
          `sd[Y|t,c]` = if_else(c == 2, get_scale(mu_models[[1]]), NA_real_),
          `P(Y|t,c)` = case_when(
            c == 2 & left_bound == right_bound ~ dnorm(x = left_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`),
            c == 2 & left_bound <= `E[Y|t,c]` ~ pnorm(right_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`) -
              pnorm(left_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`),
            c == 2 ~ pnorm(left_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`, lower.tail = FALSE) -
              pnorm(right_bound, mean = `E[Y|t,c]`, sd =  `sd[Y|t,c]`, lower.tail = FALSE),
            TRUE ~ (left_bound == -Inf | right_bound <= ECOFF) %>% as.numeric()
          )
        )
    }else{
      stop("Invalid value for either fixed_side or extra_row", call. = FALSE)
    }
  }

}

