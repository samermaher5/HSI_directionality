continuous_data_corrected <- analysis_paired %>%
  mutate(
    hsi_prob_10 = prediction_number / 0.10,
    
    initial_plan = factor(
      pre_decision,
      levels = 1:4,
      labels = c(
        "Discharge",
        "Repeat ultrasound",
        "Diuretic renogram",
        "Surgical referral"
      )
    ),
    
    escalation = as.integer(post_decision > pre_decision),
    de_escalation = as.integer(post_decision < pre_decision),
    
    transition_to_surgery = as.integer(
      post_decision == 4 & pre_decision != 4
    ),
    
    transition_to_discharge = as.integer(
      post_decision == 1 & pre_decision != 1
    )
  )

continuous_populations <- list(
  Escalation = continuous_data_corrected %>%
    filter(pre_decision < 4) %>% droplevels(),
  
  Deescalation = continuous_data_corrected %>%
    filter(pre_decision > 1) %>% droplevels(),
  
  Surgery = continuous_data_corrected %>%
    filter(pre_decision %in% c(2, 3)) %>% droplevels(),
  
  Discharge = continuous_data_corrected %>%
    filter(pre_decision == 2) %>% droplevels()
)

sapply(continuous_populations, nrow)


outcome_variables <- c(
  Escalation = "escalation",
  Deescalation = "de_escalation",
  Surgery = "transition_to_surgery",
  Discharge = "transition_to_discharge"
)

# Final categorical models, adjusted for initial recommendation.
# Fit escalation using the exact direct, two-stage call verified in R 4.2.1.
# The preliminary nAGQ=0 fit supplies starting values only.
message("Fitting categorical model: Escalation")
new_dat <- continuous_populations$Escalation
f <- escalation ~ risk_group + initial_plan +
  (1 | clinician_id) + (1 | presentation_id)
preliminary_fit <- glmer(
  f, data = new_dat, family = binomial, nAGQ = 0,
  control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000))
)
model_escalation_cat_corrected <- glmer(
  f, data = new_dat, family = binomial, nAGQ = 1,
  start = list(theta = getME(preliminary_fit, "theta"),
               fixef = fixef(preliminary_fit)),
  control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000))
)

message("Fitting categorical model: Deescalation")
model_deescalation_cat_corrected <- glmer(
  de_escalation ~ risk_group + initial_plan +
    (1 | clinician_id) + (1 | presentation_id),
  data = continuous_populations$Deescalation,
  family = binomial, nAGQ = 1,
  control = glmerControl(optimizer = "Nelder_Mead", optCtrl = list(maxfun = 200000))
)

message("Fitting categorical model: Surgery")
model_surgery_cat_corrected <- glmer(
  transition_to_surgery ~ risk_group + initial_plan +
    (1 | clinician_id) + (1 | presentation_id),
  data = continuous_populations$Surgery,
  family = binomial, nAGQ = 1,
  control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000))
)

# Preserve literal optimizer settings for parametric bootstrap refits.
model_escalation_cat_corrected@call$control <- quote(
  lme4::glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000)))
model_deescalation_cat_corrected@call$control <- quote(
  lme4::glmerControl(optimizer = "Nelder_Mead", optCtrl = list(maxfun = 200000)))
model_surgery_cat_corrected@call$control <- quote(
  lme4::glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000)))

corrected_cat_models <- list(
  Escalation = model_escalation_cat_corrected,
  Deescalation = model_deescalation_cat_corrected,
  Surgery = model_surgery_cat_corrected
)
for (name in names(corrected_cat_models)) {
  m <- corrected_cat_models[[name]]
  stopifnot(isTRUE(m@optinfo$conv$opt == 0),
            length(m@optinfo$conv$lme4$messages) == 0L,
            !isSingular(m))
}
print(bind_rows(lapply(names(corrected_cat_models), function(name) {
  m <- corrected_cat_models[[name]]
  vc <- as.data.frame(VarCorr(m))
  tibble(Outcome = name, N = nobs(m), LogLik = as.numeric(logLik(m)),
         Clinician_variance = vc$vcov[match("clinician_id", vc$grp)],
         Presentation_variance = vc$vcov[match("presentation_id", vc$grp)],
         Convergence = m@optinfo$conv$opt, Singular = isSingular(m))
})), n = Inf, width = Inf)
corrected_probabilities <- bind_rows(lapply(names(corrected_cat_models),function(name) audit_probabilities(corrected_cat_models[[name]],name)))
print(corrected_probabilities, n = Inf, width = Inf)

# Optional diagnostic run: stop after successful categorical fits, before bootstrap.
# Default (unset or any value other than 1) executes the complete script.
if (identical(Sys.getenv("HSI_CATEGORICAL_CHECK_ONLY"), "1")) {
  message("Categorical fits complete; bootstrap and other models intentionally skipped.")
} else {
# 1,000 parametric bootstrap draws per outcome, no seed reset between outcomes.
set.seed(2026)
message("Bootstrapping escalation (1,000 replicates)")
boot_esc_corrected <- bootMer(model_escalation_cat_corrected,FUN=bootstrap_statistic_diagnostic,nsim=1000,type="parametric",use.u=FALSE)
message("Bootstrapping de-escalation (1,000 replicates)")
boot_deesc_corrected <- bootMer(model_deescalation_cat_corrected,FUN=bootstrap_statistic_diagnostic,nsim=1000,type="parametric",use.u=FALSE)
message("Bootstrapping surgical referral (1,000 replicates)")
boot_surg_corrected <- bootMer(model_surgery_cat_corrected,FUN=bootstrap_statistic_diagnostic,nsim=1000,type="parametric",use.u=FALSE)
# Audit function returns percentages; do not multiply by 100 a second time.
summarise_corrected_boot <- function(b,outcome) {
 draws <- as.data.frame(b$t)
 valid <- apply(draws[,c("Green","Yellow","Red")],1,function(x) all(is.finite(x)))
 clean <- valid & !is.na(draws$Convergence_flag) & !is.na(draws$Singular) & draws$Convergence_flag==0 & draws$Singular==0
 stopifnot(any(valid),any(clean))
 bind_rows(lapply(c("Green","Yellow","Red"),function(g) tibble(Outcome=outcome,Risk=g,Probability=unname(b$t0[g]),Lower_CI=unname(quantile(draws[[g]][valid],.025)),Upper_CI=unname(quantile(draws[[g]][valid],.975)),Clean_Lower_CI=unname(quantile(draws[[g]][clean],.025)),Clean_Upper_CI=unname(quantile(draws[[g]][clean],.975)),Valid=sum(valid),Convergence_flagged=sum(draws$Convergence_flag==1,na.rm=TRUE),Singular=sum(draws$Singular==1,na.rm=TRUE),Clean=sum(clean))))
}
table4_corrected <- bind_rows(summarise_corrected_boot(boot_esc_corrected,"Escalation"),summarise_corrected_boot(boot_deesc_corrected,"De-escalation"),summarise_corrected_boot(boot_surg_corrected,"Transition to surgical referral"))
observed_table4 <- bind_rows(lapply(names(corrected_cat_models),function(name) {
  m <- corrected_cat_models[[name]]
  dat <- model.frame(m)
  dat$event <- model.response(dat)
  lab <- switch(name,Escalation="Escalation",Deescalation="De-escalation",Surgery="Transition to surgical referral")
  dat %>% group_by(risk_group) %>% summarise(Eligible_N=n(),Events=sum(event),Observed_pct=100*mean(event),.groups="drop") %>% mutate(Outcome=lab,Risk=as.character(risk_group)) %>% select(-risk_group)
}))
table4_corrected <- left_join(table4_corrected,observed_table4,by=c("Outcome","Risk"))
write_result(table4_corrected,"table4_and_tableD")
write_result(corrected_probabilities,"standardization_audit")
corrected_lrt <- bind_rows(
  lapply(names(corrected_cat_models), function(name) {
    
    m <- corrected_cat_models[[name]]
    dat <- model.frame(m)
    
    reduced <- glmer(
      update(formula(m), . ~ . - risk_group),
      data = dat,
      family = binomial,
      nAGQ = 1,
      control = glmerControl(
        optimizer = m@optinfo$optimizer,
        optCtrl = list(maxfun = 200000)
      )
    )
    
    # Verify identical observations and outcomes
    stopifnot(
      nobs(m) == nobs(reduced),
      identical(
        rownames(model.frame(m)),
        rownames(model.frame(reduced))
      ),
      identical(
        model.response(model.frame(m)),
        model.response(model.frame(reduced))
      )
    )
    
    ll_full <- logLik(m)
    ll_reduced <- logLik(reduced)
    
    LR <- 2 * as.numeric(ll_full - ll_reduced)
    df <- attr(ll_full, "df") - attr(ll_reduced, "df")
    
    stopifnot(LR >= 0, df == 2)
    
    tibble(
      Outcome = name,
      Chi_square = LR,
      DF = df,
      P = pchisq(LR, df, lower.tail = FALSE),
      Reduced_convergence = reduced@optinfo$conv$opt,
      Messages = paste(
        reduced@optinfo$conv$lme4$messages,
        collapse = "; "
      ),
      Singular = isSingular(reduced)
    )
  })
)

write_result(corrected_lrt,"table4_lrt")
# Linear continuous score models (OR per 0.10); discharge uses standardized predictor.
message("Fitting continuous-score models")
risk_stats_corrected <- analysis_paired %>% distinct(presentation_id,prediction_number) %>% summarise(Mean=mean(prediction_number),SD=sd(prediction_number))
continuous_models_corrected <- list(); univariable_models_corrected <- list()
for (name in names(continuous_populations)) {
 message("Fitting continuous-score models: ", name)
 dat <- continuous_populations[[name]]
 if(name=="Discharge") {
   dat <- dat %>% mutate(hsi_risk_scaled=(prediction_number-risk_stats_corrected$Mean)/risk_stats_corrected$SD)
   f <- transition_to_discharge ~ hsi_risk_scaled + (1 | clinician_id) + (1 | presentation_id)
   m <- fit_glmm(f,dat)
   m_nm <- fit_glmm(f,dat,"Nelder_Mead")
   write_result(bind_rows(mutate(wald(m,"hsi_risk_scaled",.10/risk_stats_corrected$SD),Optimizer="bobyqa"),mutate(wald(m_nm,"hsi_risk_scaled",.10/risk_stats_corrected$SD),Optimizer="Nelder_Mead")),"discharge_optimizer_check")
   continuous_models_corrected[[name]] <- univariable_models_corrected[[name]] <- m
 } else {
   f <- as.formula(paste(outcome_variables[[name]],"~ hsi_prob_10 + (1 | clinician_id) + (1 | presentation_id)"))
   univariable_models_corrected[[name]] <- fit_glmm(f,dat)
   continuous_models_corrected[[name]] <- fit_glmm(update(f,.~.+initial_plan),dat)
 }
}
extract_table5 <- function(models,type) bind_rows(lapply(names(models),function(name) {
 term <- if(name=="Discharge") "hsi_risk_scaled" else "hsi_prob_10"
 scale <- if(name=="Discharge") .10/risk_stats_corrected$SD else 1
 mutate(wald(models[[name]],term,scale),Outcome=name,Model=type,.before=1)
}))
table5_corrected <- bind_rows(extract_table5(univariable_models_corrected,"Univariable"),extract_table5(continuous_models_corrected,"Adjusted"))
write_result(table5_corrected,"table5")
message("Fitting any-revision model")
model_any_change_corrected <- fit_glmm(changed ~ risk_group + (1 | clinician_id) + (1 | presentation_id), analysis_paired)
write_result(bind_rows(lapply(c("risk_groupYellow","risk_groupRed"),function(term) mutate(wald(model_any_change_corrected,term),Term=term,.before=1))),"any_revision_OR")
message("Fitting spline models")
model_escalation_spline_corrected <- fit_glmm(escalation ~ splines::ns(prediction_number,df=3)+initial_plan+(1 | clinician_id)+(1 | presentation_id),continuous_populations$Escalation)
model_deescalation_spline_corrected <- fit_glmm(de_escalation ~ splines::ns(prediction_number,df=3)+initial_plan+(1 | clinician_id)+(1 | presentation_id),continuous_populations$Deescalation,"Nelder_Mead")
corrected_spline_models <- list(Escalation=model_escalation_spline_corrected,Deescalation=model_deescalation_spline_corrected)
# These objects contain study data and are never public.
saveRDS(list(categorical=corrected_cat_models,bootstrap=list(boot_esc_corrected,boot_deesc_corrected,boot_surg_corrected),univariable=univariable_models_corrected,adjusted=continuous_models_corrected,spline=corrected_spline_models,table4=table4_corrected),file.path(derived_dir,"final_model_objects.rds"))

message("Model script complete.")
}
