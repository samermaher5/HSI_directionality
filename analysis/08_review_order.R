session_roster <- analysis_paired %>%
  distinct(presentation_order) %>%
  arrange(presentation_order) %>%
  mutate(session_number = ntile(presentation_order, 7))

concordance_data <- analysis_paired %>%
  left_join(session_roster, by = "presentation_order") %>%
  mutate(
    session_c = session_number - 1,
    
    pre_hsi_concordant = case_when(
      risk_group == "Green" & pre_decision %in% c(1, 2) ~ 1L,
      risk_group == "Yellow" & pre_decision %in% c(2, 3) ~ 1L,
      risk_group == "Red" & pre_decision %in% c(3, 4) ~ 1L,
      TRUE ~ 0L
    ),
    
    post_hsi_concordant = case_when(
      risk_group == "Green" & post_decision %in% c(1, 2) ~ 1L,
      risk_group == "Yellow" & post_decision %in% c(2, 3) ~ 1L,
      risk_group == "Red" & post_decision %in% c(3, 4) ~ 1L,
      TRUE ~ 0L
    ),
    
    became_concordant = as.integer(
      pre_hsi_concordant == 0 & post_hsi_concordant == 1
    )
  )

stopifnot(
  !anyNA(concordance_data$session_c),
  all(concordance_data$risk_group %in% c("Green", "Yellow", "Red")),
  all(concordance_data$pre_decision %in% 1:4),
  all(concordance_data$post_decision %in% 1:4)
)

concordance_data %>%
  summarise(
    observations = n(),
    clinicians = n_distinct(clinician_id),
    presentations = n_distinct(presentation_id),
    blocks = n_distinct(session_number)
  )

review_control <- glmerControl(
  optimizer = "bobyqa",
  optCtrl = list(maxfun = 200000)
)

model_review_pre_corrected <- glmer(
  pre_hsi_concordant ~ session_c + risk_group +
    (1 | clinician_id) + (1 | presentation_id),
  data = concordance_data,
  family = binomial,
  control = review_control
)

model_review_post_corrected <- glmer(
  post_hsi_concordant ~ session_c + risk_group +
    (1 | clinician_id) + (1 | presentation_id),
  data = concordance_data,
  family = binomial,
  control = review_control
)

model_review_revision_corrected <- glmer(
  became_concordant ~ session_c + risk_group +
    (1 | clinician_id) + (1 | presentation_id),
  data = filter(concordance_data, pre_hsi_concordant == 0),
  family = binomial,
  control = review_control
)

extract_review_results <- function(model, label) {
  
  co <- summary(model)$coefficients
  beta <- co["session_c", "Estimate"]
  se <- co["session_c", "Std. Error"]
  
  tibble(
    Outcome = label,
    N = nobs(model),
    OR = exp(beta),
    Lower_CI = exp(beta - 1.96 * se),
    Upper_CI = exp(beta + 1.96 * se),
    P = co["session_c", "Pr(>|z|)"],
    Optimizer_code = model@optinfo$conv$opt,
    Convergence_messages = paste(
      model@optinfo$conv$lme4$messages,
      collapse = "; "
    ),
    Singular = isSingular(model)
  )
}

main_session_models <- bind_rows(
  extract_review_results(model_review_pre_corrected, "Pre-HSI concordance"),
  extract_review_results(model_review_post_corrected, "Post-HSI concordance"),
  extract_review_results(model_review_revision_corrected, "Revision toward concordance")
)

write_result(main_session_models,"review_order")
