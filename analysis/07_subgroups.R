# Table B. Run after step 05 or the local restore script, from the project root.
# Only subgroup models are fitted. RDS files contain restricted data and stay local.
stopifnot(requireNamespace("lme4", quietly = TRUE),
          requireNamespace("emmeans", quietly = TRUE),
          requireNamespace("tibble", quietly = TRUE))
if (!exists("continuous_data_corrected") || !exists("clinician_raw") ||
    !exists("risk_stats_corrected") || !exists("outcome_variables")) {
  stop("Restore the completed step 05 session before running step 07.", call. = FALSE)
}

clinician_lookup_corrected <- clinician_raw %>%
  transmute(
    clinician_id = as.character(clinician_id),

    specialty = case_when(
      specialty_uro_1_neph_2 == 1 ~ "Pediatric urology",
      specialty_uro_1_neph_2 == 2 ~ "Pediatric nephrology"
    ),

    experience_group = case_when(
      as.character(designation) %in% c("1", "3") ~
        "Resident/novice APP",
      as.character(designation) == "2" ~
        "Fellow",
      as.character(designation) %in% c("4", "5") ~
        "Staff/expert APP"
    )
  ) %>%
  distinct()

stopifnot(
  !anyDuplicated(clinician_lookup_corrected$clinician_id)
)

subgroup_data_corrected <- continuous_data_corrected %>%
  select(-any_of(c("specialty", "experience_group"))) %>%
  mutate(clinician_id = as.character(clinician_id)) %>%
  left_join(clinician_lookup_corrected, by = "clinician_id") %>%
  mutate(
    specialty = factor(specialty),
    experience_group = factor(
      experience_group,
      levels = c(
        "Resident/novice APP",
        "Fellow",
        "Staff/expert APP"
      )
    )
  )

stopifnot(
  nrow(subgroup_data_corrected) == N_PAIRED_ROWS_EXPECTED,
  !anyNA(subgroup_data_corrected$specialty),
  !anyNA(subgroup_data_corrected$experience_group)
)

subgroup_populations <- list(
  Escalation = subgroup_data_corrected %>%
    filter(pre_decision < 4) %>% droplevels(),

  Deescalation = subgroup_data_corrected %>%
    filter(pre_decision > 1) %>% droplevels(),

  Surgery = subgroup_data_corrected %>%
    filter(pre_decision %in% c(2, 3)) %>% droplevels()
)

# Rebuild subgroup populations with a standardized predictor

subgroup_populations <- lapply(
  subgroup_populations,
  function(dat) {
    dat %>%
      mutate(
        hsi_z = (prediction_number -
                   risk_stats_corrected$Mean) /
          risk_stats_corrected$SD
      )
  }
)
stopifnot(all(vapply(subgroup_populations, nrow, integer(1)) == c(5316, 6335, 4918)),
          is.finite(risk_stats_corrected$SD), risk_stats_corrected$SD > 0)

# Check rows and design before reusing a fit left in memory by an earlier attempt.
sg_valid <- function(m, f, dat) {
  if (is.null(m) || !inherits(m, "glmerMod")) return(FALSE)
  tryCatch({
    info <- m@optinfo
    mf <- model.frame(m)
    X <- lme4::getME(m, "X")
    expected <- model.matrix(lme4::nobars(f), dat)
    same <- vapply(all.vars(f), function(nm) {
      if (is.null(mf[[nm]])) return(FALSE)
      if (is.numeric(dat[[nm]])) return(identical(as.numeric(mf[[nm]]), as.numeric(dat[[nm]])))
      identical(as.character(mf[[nm]]), as.character(dat[[nm]]))
    }, logical(1))
    isTRUE(all(same) && nobs(m) == nrow(dat) &&
      identical(all.vars(formula(m)), all.vars(f)) &&
      identical(as.character(formula(m)), as.character(f)) &&
      identical(colnames(X), colnames(expected)) && all(X == expected) &&
      is.null(attr(X, "col.dropped")) && family(m)$family == "binomial" &&
      family(m)$link == "logit" && lme4::getME(m, "devcomp")$dims["nAGQ"] == 1 &&
      info$conv$opt == 0 && length(info$conv$lme4$messages) == 0 &&
      (is.null(info$conv$lme4$code) || all(info$conv$lme4$code == 0)) &&
      !length(info$warnings) && !lme4::isSingular(m) &&
      is.finite(as.numeric(logLik(m))) && all(is.finite(lme4::fixef(m))) &&
      all(is.finite(lme4::getME(m, "theta"))) &&
      all(is.finite(info$derivs$gradient)) && all(is.finite(info$derivs$Hessian)) &&
      length(info$derivs$gradient) > 0L && length(info$derivs$Hessian) > 0L &&
      all(is.finite(chol(info$derivs$Hessian))))
  }, error = function(e) {
    message("    fit validation failed - ", conditionMessage(e))
    FALSE
  })
}

# A failed attempt never replaces a good fit. Record the reason and move on.
sg_attempt <- function(f, dat, opt, start = NULL, preliminary = FALSE,
                       direct = FALSE) {
  options_opt <- switch(opt,
    bobyqa = list(maxfun = 200000),
    Nelder_Mead = list(maxfun = 200000, FtolAbs = 1e-8, XtolRel = 1e-8),
    nloptwrap = list(maxeval = 200000, ftol_abs = 1e-9, xtol_abs = 1e-8))
  tryCatch({
    ctl <- lme4::glmerControl(optimizer = opt, optCtrl = options_opt,
                               calc.derivs = TRUE)
    if (direct && "nAGQ0initStep" %in% names(ctl)) ctl$nAGQ0initStep <- FALSE
    m <- lme4::glmer(f, data = dat, family = binomial(link = "logit"),
                     nAGQ = if (preliminary) 0L else 1L, start = start,
                     na.action = na.fail, control = ctl)
    if (preliminary) {
      # Values from this fit are used only for initialization.
      if (!all(is.finite(c(lme4::getME(m, "theta"), lme4::fixef(m))))) return(NULL)
      return(list(theta = lme4::getME(m, "theta"), fixef = lme4::fixef(m)))
    }
    if (!sg_valid(m, f, dat)) {
      info <- m@optinfo
      message("    rejected ", opt, " (optimizer code ", info$conv$opt,
              ", singular ", lme4::isSingular(m), ") ",
              paste(c(info$conv$lme4$messages, unlist(info$warnings)), collapse = " | "))
      return(NULL)
    }
    m
  }, error = function(e) {
    message("    ", opt, " failed - ", conditionMessage(e))
    NULL
  })
}

sg_fit <- function(f, dat, previous, reduced = NULL) {
  if (sg_valid(previous, f, dat)) {
    message("    reused validated ", previous@optinfo$optimizer, " fit")
    return(previous)
  }
  X <- model.matrix(lme4::nobars(f), dat)
  if (nrow(X) != nrow(dat) || qr(X)$rank != ncol(X) || any(!is.finite(X))) {
    stop("Incomplete or rank-deficient subgroup design. Check the input data.")
  }
  # A nested reduced fit gives a finite starting point with the new terms at zero.
  init <- NULL
  if (!is.null(reduced)) {
    b <- lme4::fixef(reduced)
    beta <- setNames(numeric(ncol(X)), colnames(X))
    stopifnot(all(names(b) %in% names(beta)))
    beta[names(b)] <- b
    init <- list(theta = lme4::getME(reduced, "theta"), fixef = beta)
  }
  # Keep the same formula, data, link, random effects and Laplace fit throughout.
  # Use the supplied start directly when the installed lme4 supports it.
  starts <- if (is.null(init)) "default" else c("reduced", "default")
  for (method in c(starts, "preliminary", "alternate")) {
    direct <- method == "reduced"
    start <- switch(method, reduced = init, default = NULL, alternate = init,
      preliminary = sg_attempt(f, dat, "bobyqa", preliminary = TRUE))
    if (method == "preliminary" && is.null(start)) next
    opts <- if (method == "alternate") c("nloptwrap", "Nelder_Mead") else "bobyqa"
    for (opt in opts) {
      message("    trying ", opt, " (", method, " start)")
      m <- sg_attempt(f, dat, opt, start, direct = direct)
      if (!is.null(m)) {
        message("    validated ", opt, " fit")
        return(m)
      }
    }
  }
  # Relabel the two grouping factors in order of appearance. This changes only
  # the column order of the random-intercept design, not the cluster membership.
  for (nm in c("clinician_id", "presentation_id")) {
    ids <- as.character(dat[[nm]])
    dat[[nm]] <- factor(ids, levels = unique(ids))
  }
  for (opt in c("bobyqa", "nloptwrap")) {
    message("    trying ", opt, " (grouping factors in first-observed order)")
    m <- sg_attempt(f, dat, opt, init, direct = !is.null(init))
    if (!is.null(m)) {
      message("    validated ", opt, " fit")
      return(m)
    }
  }
  NULL
}

if (!exists("subgroup_models_corrected", inherits = FALSE) ||
    !is.list(subgroup_models_corrected)) subgroup_models_corrected <- list()
sg_keys <- character()
sg_failed <- character()
for (outcome in names(subgroup_populations)) {
  for (group in c("specialty", "experience_group")) {
    key <- paste(outcome, group, sep = "_")
    sg_keys <- c(sg_keys, key)
    message("\n", key)
    response <- outcome_variables[[outcome]]
    fields <- c(response, "hsi_z", group, "initial_plan",
                if (group == "experience_group") "specialty",
                "clinician_id", "presentation_id")
    dat <- as.data.frame(subgroup_populations[[outcome]][, fields, drop = FALSE])
    stopifnot(!anyNA(dat), all(dat[[response]] %in% c(0, 1)),
              all(is.finite(dat$hsi_z)))
    extra <- if (group == "experience_group") " + specialty" else ""
    rhs <- paste0(group, " + initial_plan", extra, " + (1 | clinician_id) + (1 | presentation_id)")
    f0 <- as.formula(paste(response, "~ hsi_z +", rhs))
    f1 <- as.formula(paste(response, "~ hsi_z *", rhs))
    old <- subgroup_models_corrected[[key]]
    message("  Reduced")
    reduced <- sg_fit(f0, dat, old$reduced)
    message("  Full")
    full <- if (is.null(reduced)) NULL else sg_fit(f1, dat, old$full, reduced)
    subgroup_models_corrected[[key]] <- list(full = full, reduced = reduced, group = group)
    if (is.null(full) || is.null(reduced)) sg_failed <- c(sg_failed, key)
  }
}
if (length(sg_failed)) {
  stop("Step 07 incomplete. No new table was written. Unresolved comparisons: ",
       paste(sg_failed, collapse = ", "), call. = FALSE)
}
subgroup_models_corrected <- subgroup_models_corrected[sg_keys]

# Use each fit's own data, including for emtrends. Do not depend on the last
# value of 'dat' from the model loop.
sg_rows <- function(key) {
  pair <- subgroup_models_corrected[[key]]
  full <- pair$full
  reduced <- pair$reduced
  group <- pair$group
  mf <- model.frame(full)
  mr <- model.frame(reduced)
  stopifnot(nobs(full) == nobs(reduced), identical(rownames(mf), rownames(mr)),
            identical(model.response(mf), model.response(mr)),
            all(vapply(c("clinician_id", "presentation_id"), function(nm)
              identical(as.character(mf[[nm]]), as.character(mr[[nm]])), logical(1))))
  lf <- logLik(full)
  lr <- logLik(reduced)
  stat <- 2 * (as.numeric(lf) - as.numeric(lr))
  df <- attr(lf, "df") - attr(lr, "df")
  if (!is.finite(stat) || stat < 0 || df != nlevels(mf[[group]]) - 1L) {
    stop("Check nested model likelihoods or degrees of freedom for ", key)
  }
  tr <- emmeans::emtrends(full, specs = group, var = "hsi_z", data = mf)
  slopes <- as.data.frame(summary(tr, infer = c(TRUE, TRUE), level = 0.95, adjust = "none"))
  stopifnot(nrow(slopes) == nlevels(mf[[group]]), !anyDuplicated(slopes[[group]]),
            setequal(as.character(slopes[[group]]), levels(mf[[group]])),
            all(c("hsi_z.trend", "asymp.LCL", "asymp.UCL", "p.value") %in% names(slopes)))
  s <- 0.10 / risk_stats_corrected$SD
  counts <- t(vapply(as.character(slopes[[group]]), function(g) {
    rows <- mf[[group]] == g
    c(Clinicians = length(unique(mf$clinician_id[rows])),
      Presentations = length(unique(mf$presentation_id[rows])), Observations = sum(rows))
  }, numeric(3)))
  stopifnot(sum(counts[, "Observations"]) == nobs(full))
  data.frame(Model = key, Subgroup = as.character(slopes[[group]]),
    OR = exp(slopes$hsi_z.trend * s), Lower_CI = exp(slopes$asymp.LCL * s),
    Upper_CI = exp(slopes$asymp.UCL * s), P = slopes$p.value,
    Interaction_P = pchisq(stat, df, lower.tail = FALSE),
    Full_optimizer = full@optinfo$optimizer, Reduced_optimizer = reduced@optinfo$optimizer,
    Full_convergence = full@optinfo$conv$opt, Reduced_convergence = reduced@optinfo$conv$opt,
    Full_messages = paste(full@optinfo$conv$lme4$messages, collapse = " | "),
    Reduced_messages = paste(reduced@optinfo$conv$lme4$messages, collapse = " | "),
    Full_singular = lme4::isSingular(full), Reduced_singular = lme4::isSingular(reduced),
    counts, row.names = NULL, stringsAsFactors = FALSE)
}
sg_table <- tibble::as_tibble(do.call(rbind, lapply(sg_keys, sg_rows)))
stopifnot(length(sg_keys) == 6L, nrow(sg_table) == 15L,
          !anyDuplicated(sg_table[c("Model", "Subgroup")]),
          all(is.finite(as.matrix(sg_table[c("OR", "Lower_CI", "Upper_CI", "P", "Interaction_P")]))),
          all(sg_table$Lower_CI > 0 & sg_table$Lower_CI <= sg_table$OR &
                sg_table$OR <= sg_table$Upper_CI))
tableB_corrected <- sg_table
tableB_sample_sizes <- tableB_corrected[c("Model", "Subgroup", "Clinicians",
                                         "Presentations", "Observations")]
saveRDS(subgroup_models_corrected, file.path(derived_dir, "subgroup_model_objects.rds"))
write_result(tableB_corrected, "tableB")
message("Step 07 complete. All 6 model pairs passed diagnostics. Table B has 15 rows.")
print(as.data.frame(tableB_corrected[c("Model","Subgroup","OR","Lower_CI","Upper_CI",
                                      "Interaction_P","Clinicians","Presentations","Observations")]),
      digits = 6, row.names = FALSE)
