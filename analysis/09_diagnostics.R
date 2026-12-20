models_E_corrected <- c(
  list("Any revision" = model_any_change_corrected),
  
  setNames(
    corrected_cat_models,
    paste("Categorical -", names(corrected_cat_models))
  ),
  
  setNames(
    univariable_models_corrected,
    paste("Univariable -", names(univariable_models_corrected))
  ),
  
  setNames(
    continuous_models_corrected,
    paste("Adjusted -", names(continuous_models_corrected))
  ),
  
  setNames(
    corrected_spline_models,
    paste("Spline -", names(corrected_spline_models))
  ),
  
  list(
    "Review order - Pre-HSI" = model_review_pre_corrected,
    "Review order - Post-HSI" = model_review_post_corrected,
    "Review order - Revision" = model_review_revision_corrected
  )
)

# Extract model diagnostics

extract_model_diagnostics <- function(m, label) {
  
  vc <- as.data.frame(VarCorr(m))
  
  tibble(
    Model = label,
    N = nobs(m),
    Clinicians = unname(ngrps(m)["clinician_id"]),
    Presentations = unname(ngrps(m)["presentation_id"]),
    
    Clinician_variance = vc$vcov[
      match("clinician_id", vc$grp)
    ],
    
    Presentation_variance = vc$vcov[
      match("presentation_id", vc$grp)
    ],
    
    Optimizer = m@optinfo$optimizer,
    Convergence_code = m@optinfo$conv$opt,
    
    Convergence_messages = paste(
      m@optinfo$conv$lme4$messages,
      collapse = "; "
    ),
    
    Singular = isSingular(m)
  )
}

tableE_corrected <- bind_rows(
  lapply(names(models_E_corrected), function(name) {
    extract_model_diagnostics(
      models_E_corrected[[name]], name
    )
  })
)

write_result(tableE_corrected,"tableE")
