audit_probabilities <- function(model, outcome_name) {
  
  # Retrieve actual observations used in model
  dat <- model.frame(model)
  
  # Create all combinations of risk group and initial plan
  grid <- expand.grid(
    risk_group = levels(dat$risk_group),
    initial_plan = levels(dat$initial_plan)
  )
  
  grid$risk_group <- factor(
    grid$risk_group,
    levels = levels(dat$risk_group)
  )
  
  grid$initial_plan <- factor(
    grid$initial_plan,
    levels = levels(dat$initial_plan)
  )
  
  # Predictions conditional on zero random effects
  grid$eta <- predict(
    model,
    newdata = grid,
    type = "link",
    re.form = NA
  )
  
  grid$conditional_prob <- plogis(grid$eta)
  
  # Combined variance of the independent random intercepts
  random_variance <- sum(
    as.data.frame(VarCorr(model))$vcov
  )
  
  random_sd <- sqrt(random_variance)
  
  # Integrate over the random effects distribution
  grid$marginal_prob <- vapply(
    grid$eta,
    function(eta) {
      integrate(
        function(z) {
          plogis(eta + random_sd * z) * dnorm(z)
        },
        lower = -Inf,
        upper = Inf,
        rel.tol = 1e-9
      )$value
    },
    numeric(1)
  )
  
  # Common weights across all eligible observations
  common_weights <- dat %>%
    count(initial_plan, name = "common_n") %>%
    mutate(
      common_weight = common_n / sum(common_n)
    )
  
  # Risk-specific initial-plan weights
  risk_weights <- dat %>%
    count(risk_group, initial_plan, name = "risk_n") %>%
    group_by(risk_group) %>%
    mutate(
      risk_weight = risk_n / sum(risk_n)
    ) %>%
    ungroup()
  
  grid %>%
    left_join(common_weights, by = "initial_plan") %>%
    left_join(
      risk_weights,
      by = c("risk_group", "initial_plan")
    ) %>%
    mutate(
      risk_weight = coalesce(risk_weight, 0)
    ) %>%
    group_by(risk_group) %>%
    summarise(
      
      # Original emmeans method
      Original_logit_average =
        100 * plogis(sum(eta * common_weight)),
      
      # Conditional probabilities, common weights
      Conditional_common =
        100 * sum(conditional_prob * common_weight),
      
      # Conditional probabilities, risk-specific weights
      Conditional_risk_specific =
        100 * sum(conditional_prob * risk_weight),
      
      # Population-averaged probabilities, common weights
      Marginal_common =
        100 * sum(marginal_prob * common_weight),
      
      # Population-averaged probabilities, risk-specific weights
      Marginal_risk_specific =
        100 * sum(marginal_prob * risk_weight),
      
      .groups = "drop"
    ) %>%
    mutate(Outcome = outcome_name, .before = 1)
}
standardized_statistic <- function(model) {
  
  result <- audit_probabilities(
    model,
    "Bootstrap"
  )
  
  setNames(
    result$Marginal_common,
    as.character(result$risk_group)
  )
}
bootstrap_statistic_diagnostic <- function(model) {
  
  conv <- model@optinfo$conv
  
  c(
    standardized_statistic(model),
    
    Convergence_flag = as.integer(
      !isTRUE(conv$opt == 0) ||
        length(conv$lme4$messages) > 0
    ),
    
    Singular = as.integer(
      isSingular(model)
    )
  )
}

fit_glmm <- function(formula, dat, optimizer="bobyqa", start=NULL) {
  # Explicit optimizer in the saved call is necessary for bootMer refits.
  m <- glmer(formula, data=dat, family=binomial, nAGQ=1, start=start,
    control=glmerControl(optimizer=optimizer,optCtrl=list(maxfun=200000)))
  m@call$control <- if (optimizer=="bobyqa") quote(lme4::glmerControl(optimizer="bobyqa",optCtrl=list(maxfun=200000))) else quote(lme4::glmerControl(optimizer="Nelder_Mead",optCtrl=list(maxfun=200000)))
  m
}
wald <- function(m, term, scale=1) {
  co <- summary(m)$coefficients[term,]
  tibble(N=nobs(m),OR=exp(co[1]*scale),Lower_CI=exp((co[1]-1.96*co[2])*scale),Upper_CI=exp((co[1]+1.96*co[2])*scale),P=co[4])
}
