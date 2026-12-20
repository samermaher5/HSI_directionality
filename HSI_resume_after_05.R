# Resume the completed HSI model run in a fresh R session.
# From the folder containing analysis/, derived/ and output/, source this file.
# Reads local results only. No model is fitted and no file is written on restore.

local({
  paths <- c("derived/analysis_objects.rds", "derived/final_model_objects.rds")
  if (!all(file.exists(paths))) {
    stop("Current folder: ", getwd(), "\nMissing here: ",
         paste(paths[!file.exists(paths)], collapse = ", "),
         "\nCheck the original project folder before rerunning anything. ",
         "The saved tables may still be in output/tables/.", call. = FALSE)
  }
  suppressPackageStartupMessages({
    library(lme4)
    library(dplyr)
    library(tibble)
  })
  dat <- readRDS(paths[1])
  fit <- readRDS(paths[2])
  stopifnot(all(c("analysis_paired", "analysis_all", "clinician_raw") %in% names(dat)),
            all(c("bootstrap", "table4", "spline", "categorical",
                  "adjusted", "univariable") %in% names(fit)))
  a <- dat$analysis_paired
  tab <- fit$table4
  bs <- fit$bootstrap
  labels <- c("Escalation", "De-escalation", "Transition to surgical referral")
  groups <- c("Green", "Yellow", "Red")
  stopifnot(nrow(a) == 6733L, sum(a$changed) == 1322L,
            length(unique(a$clinician_id)) == 23L,
            nrow(tab) == 9L, length(bs) == 3L)

  # Step 05 saved the three bootMer objects in the same order as labels.
  # Recompute only the percentiles from saved draws and compare with Table 4.
  for (j in seq_along(labels)) {
    b <- bs[[j]]
    rows <- tab[tab$Outcome == labels[j], , drop = FALSE]
    stopifnot(nrow(rows) == 3L, setequal(as.character(rows$Risk), groups),
              nrow(b$t) == 1000L, all(groups %in% colnames(b$t)),
              all(groups %in% names(b$t0)))
    draws <- b$t[, groups, drop = FALSE]
    ok <- rowSums(is.finite(draws)) == 3L
    stopifnot(any(ok), all(rows$Valid == sum(ok)))
    for (g in groups) {
      r <- rows[rows$Risk == g, , drop = FALSE]
      ci <- quantile(draws[ok, g], c(.025, .975), names = FALSE)
      stopifnot(abs(r$Probability - b$t0[[g]]) < 1e-7,
                max(abs(c(r$Lower_CI, r$Upper_CI) - ci)) < 1e-7)
    }
    message(labels[j], " - ", nrow(draws), " saved draws, ", sum(ok),
            " with finite estimates, ", rows$Clean[1], " without fit flags.")
  }

  # Recreate the in-memory variables used by the figure and subgroup scripts.
  a$escalation <- as.integer(a$post_decision > a$pre_decision)
  a$de_escalation <- as.integer(a$post_decision < a$pre_decision)
  a$transition_to_surgery <- as.integer(a$post_decision == 4 & a$pre_decision != 4)
  a$transition_to_discharge <- as.integer(a$post_decision == 1 & a$pre_decision != 1)
  outcomes <- c(Escalation = "escalation", Deescalation = "de_escalation",
                Surgery = "transition_to_surgery", Discharge = "transition_to_discharge")
  keep <- list(Escalation = a$pre_decision < 4, Deescalation = a$pre_decision > 1,
               Surgery = a$pre_decision %in% c(2,3), Discharge = a$pre_decision == 2)
  pops <- lapply(keep, function(i) droplevels(a[i, , drop = FALSE]))
  scores <- unique(a[, c("presentation_id", "prediction_number")])
  stopifnot(nrow(scores) == 293L, !anyDuplicated(scores$presentation_id),
            all(vapply(pops, nrow, integer(1)) == c(5316, 6335, 4918, 3094)))
  for (k in names(outcomes)) {
    p <- pops[[k]]
    mf <- model.frame(fit$adjusted[[k]])
    stopifnot(nrow(mf) == nrow(p),
              all(as.character(mf$presentation_id) == as.character(p$presentation_id)),
              all(as.character(mf$clinician_id) == as.character(p$clinician_id)),
              all(mf[[outcomes[[k]]]] == p[[outcomes[[k]]]]))
    if (k != "Discharge") {
      cm <- model.frame(fit$categorical[[k]])
      stopifnot(all(as.character(cm$risk_group) == as.character(p$risk_group)),
                all(as.character(cm$initial_plan) == as.character(p$initial_plan)),
                max(abs(mf$hsi_prob_10 - p$prediction_number / .10)) < 1e-9)
    }
  }
  restored <- c(dat, list(
    derived_dir = "derived", table_dir = "output/tables", figure_dir = "output/figures",
    N_PAIRED_ROWS_EXPECTED = 6733L,
    continuous_data_corrected = a, continuous_populations = pops, outcome_variables = outcomes,
    risk_stats_corrected = data.frame(Mean = mean(scores$prediction_number),
                                      SD = sd(scores$prediction_number)),
    table4_corrected = tab, boot_esc_corrected = bs[[1]], boot_deesc_corrected = bs[[2]],
    boot_surg_corrected = bs[[3]], corrected_cat_models = fit$categorical,
    univariable_models_corrected = fit$univariable, continuous_models_corrected = fit$adjusted,
    corrected_spline_models = fit$spline,
    model_escalation_spline_corrected = fit$spline$Escalation,
    model_deescalation_spline_corrected = fit$spline$Deescalation
  ))
  stopifnot(!is.null(fit$spline$Escalation), !is.null(fit$spline$Deescalation))
  csvs <- c(table5_corrected = "table5", corrected_lrt = "table4_lrt",
            change_rate_results = "overall_revision_bootstrap",
            management_shift_results = "management_shift_bootstrap",
            global_shift_test = "global_shift_test")
  for (key in names(csvs)) {
    path <- file.path("output/tables", paste0(csvs[[key]], ".csv"))
    if (file.exists(path)) {
      restored[[key]] <- tibble::as_tibble(read.csv(path, stringsAsFactors = FALSE))
    } else message("Optional summary missing: ", path)
  }
  list2env(restored, envir = .GlobalEnv)
  message("Restored all 3,000 bootstrap draws. Table 4 estimates and confidence intervals match.")
  message('Ready for source("analysis/06_figure2.R"). No models were refitted.')
  invisible(NULL)
})

# Helpers used later. The any-revision model was omitted from the original RDS.
# Only before step 09, run restore_any_revision() once for that single model.
write_result <- function(x, name) {
  write.csv(x, file.path(table_dir, paste0(name, ".csv")), row.names = FALSE)
}
restore_any_revision <- function() {
  model_any_change_corrected <<- lme4::glmer(
    changed ~ risk_group + (1 | clinician_id) + (1 | presentation_id),
    data = analysis_paired, family = binomial, nAGQ = 1,
    control = lme4::glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000))
  )
  invisible(NULL)
}
