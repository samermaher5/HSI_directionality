# Aggregate checks for the revised manuscript. Run after step 09.
# Uses the active session from a full run or HSI_resume_after_05.R.
# No model fitting, resampling, source workbook access or participant data export.
local({
  needed <- c("analysis_all", "analysis_paired", "continuous_populations",
              "table4_corrected", "table5_corrected", "tableB_corrected",
              "main_session_models", "tableE_corrected", "table_dir")
  absent <- needed[!vapply(needed, exists, logical(1), envir = environment(), inherits = TRUE)]
  if (length(absent)) stop("Missing analysis objects: ", paste(absent, collapse = ", "))
  a <- analysis_paired
  roster <- analysis_all[!duplicated(analysis_all$presentation_id), , drop = FALSE]
  risks <- c("Green", "Yellow", "Red")
  roster_groups <- factor(roster$risk_colour, levels = 1:3, labels = risks)
  stopifnot(nrow(analysis_all) == 6739L, nrow(a) == 6733L, nrow(roster) == 293L,
            length(unique(a$clinician_id)) == 23L, length(unique(a$presentation_id)) == 293L,
            !anyDuplicated(a[c("clinician_id","presentation_id")]),
            sum(a$changed) == 1322L, all(a$changed == (a$pre_decision != a$post_decision)),
            all(table(roster_groups) == c(75,109,109)),
            all(table(factor(a$risk_group, levels = risks)) == c(1724,2503,2506)))
  # Within each risk group, each column contains the four pre-HSI counts for
  # one post-HSI recommendation. R fills arrays column by column.
  expected <- array(c(
    306,249,0,0, 3,1022,86,1, 0,4,49,2, 0,2,0,0,
    24,0,0,0, 60,1284,33,65, 0,112,765,66, 0,0,5,89,
    5,1,0,0, 0,156,1,1, 0,134,518,0, 0,130,367,1193
  ), dim = c(4,4,3))
  actual <- with(a, table(factor(pre_decision, levels = 1:4),
                          factor(post_decision, levels = 1:4),
                          factor(risk_group, levels = risks)))
  totals <- c(Escalation = 5316L, Deescalation = 6335L, Surgery = 4918L, Discharge = 3094L)
  stopifnot(all(actual == expected),
            all(vapply(continuous_populations[names(totals)], nrow, integer(1)) == totals))
  b <- tableB_corrected
  group_n <- c("Pediatric nephrology"=6, "Pediatric urology"=17,
               "Resident/novice APP"=7, "Fellow"=6, "Staff/expert APP"=10)
  model_names <- as.vector(outer(names(totals)[1:3], c("specialty","experience_group"), paste, sep="_"))
  stopifnot(nrow(b)==15L, !anyDuplicated(b[c("Model","Subgroup")]),
            setequal(b$Model, model_names), all(b$Clinicians == group_n[as.character(b$Subgroup)]),
            all(b$Full_convergence == 0), all(b$Reduced_convergence == 0),
            all(b$Full_messages == ""), all(b$Reduced_messages == ""),
            !any(b$Full_singular), !any(b$Reduced_singular))
  for (k in model_names) {
    g <- b[b$Model == k, , drop=FALSE]
    labels <- names(group_n)[if (endsWith(k,"_specialty")) 1:2 else 3:5]
    stopifnot(setequal(as.character(g$Subgroup), labels),
              sum(g$Observations) == totals[[sub("_.*","",k)]])
  }
  e <- tableE_corrected
  stopifnot(nrow(e)==17L, !anyDuplicated(e$Model), all(e$Clinicians==23L),
            all(e$Convergence_code==0), all(e$Convergence_messages==""), !any(e$Singular),
            all(e$N == c(6733, totals[1:3], totals, totals, totals[1:2], 6733,6733,868)),
            all(e$Presentations == c(rep(293,7),253,rep(293,3),253,rep(293,4),190)))
  r <- main_session_models
  stopifnot(nrow(r)==3L, all(r$N==c(6733,6733,868)), all(r$Optimizer_code==0),
            all(r$Convergence_messages==""), !any(r$Singular))
  message("Passed cohort, transition, eligibility, subgroup count and fit checks.")

  # Match by keys before comparing. Use the primary intervals from all finite
  # bootstrap estimates. Round the raw percentages directly at each precision.
  align_rows <- function(tbl, observed, wanted) {
    stopifnot(nrow(tbl) == length(wanted), !anyDuplicated(observed), setequal(observed, wanted))
    tbl[match(wanted, observed), , drop = FALSE]
  }
  t4 <- table4_corrected
  keys4 <- paste(rep(c("Escalation", "De-escalation", "Transition to surgical referral"),
                       each = 3), rep(risks, 3))
  t4 <- align_rows(t4, paste(t4$Outcome, t4$Risk), keys4)
  stopifnot(all(t4$Eligible_N == c(1721,2283,1312,1415,2419,2501,1412,2199,1307)),
            all(t4$Events == c(9,177,631,338,164,3,2,5,497)),
            all(t4$Probability >= 0 & t4$Probability <= 100),
            all(t4$Lower_CI >= 0 & t4$Upper_CI <= 100 & t4$Upper_CI >= t4$Lower_CI))
  t4$Reported <- c(.33,10.9,61.9,53.9,16.5,.05,.22,.29,36.9)
  t4$Reported_Lower <- c(.10,7.2,53.1,47.3,13.1,NA,NA,.05,26.5)
  t4$Reported_Upper <- c(.67,15.2,70.0,60.4,19.9,.15,.71,.74,47.9)
  digits4 <- c(2,1,1,1,1,2,2,2,1)
  t4$Matches <- round(t4$Probability,digits4) == t4$Reported &
    ifelse(is.na(t4$Reported_Lower), t4$Lower_CI < .01,
           round(t4$Lower_CI,digits4) == t4$Reported_Lower) &
    round(t4$Upper_CI,digits4) == t4$Reported_Upper
  t5 <- table5_corrected
  keys5 <- paste(rep(names(totals), 2), rep(c("Univariable","Adjusted"), each = 4))
  t5 <- align_rows(t5, paste(t5$Outcome,t5$Model), keys5)
  t5$Reported_OR <- c(1.67,.51,2.48,.26,2.23,.17,2.38,.26)
  t5$Reported_Lower <- c(1.59,.44,2.23,.13,2.06,.13,2.13,.13)
  t5$Reported_Upper <- c(1.76,.59,2.77,.55,2.41,.22,2.65,.55)
  t5$Matches <- round(t5$OR,2) == t5$Reported_OR & round(t5$Lower_CI,2) == t5$Reported_Lower &
    round(t5$Upper_CI,2) == t5$Reported_Upper & t5$N == rep(totals,2) & t5$P < .001
  r$Matches <- round(r$OR,2)==c(.97,.91,.93) & round(r$Lower_CI,2)==c(.87,.81,.85) &
    round(r$Upper_CI,2)==c(1.08,1.03,1.03) & round(r$P,3)==c(.607,.149,.177)
  e$Matches <- signif(e$Clinician_variance,3) ==
    c(.620,1.98,1.99,2.47,.972,.722,2.45,4.16,1.85,2.05,2.71,4.16,1.92,2.07,.281,.814,1.71) &
    signif(e$Presentation_variance,3) ==
    c(.468,.290,.758,.514,1.11,2.21,1.56,11.5,1.84,8.58,1.42,11.5,1.51,8.47,2.77,2.37,.417)
  comparisons <- list(table4=t4, table5=t5, review_order=r, tableE=e)
  dir.create(table_dir, recursive=TRUE, showWarnings=FALSE)
  for (nm in names(comparisons)) {
    tab <- comparisons[[nm]]
    write.csv(tab, file.path(table_dir, paste0("check_",nm,"_reported.csv")), row.names=FALSE)
    message(nm, " - ", sum(tab$Matches %in% TRUE), "/", nrow(tab), " match at reported precision.")
    if (!all(tab$Matches %in% TRUE)) warning("Inspect the comparison for ", nm, call.=FALSE)
  }
  if (!"sex_label" %in% names(roster) || anyNA(roster$sex_label)) {
    message("Table 1 sex counts UNVERIFIED. No complete, verified mapping was supplied.")
  } else {
    sx <- table(factor(roster$sex_label,levels=c("Female","Male")), roster_groups)
    stopifnot(all(sx["Female",]==c(12,22,25)), all(sx["Male",]==c(63,87,84)))
    message("Table 1 sex counts match the supplied mapping.")
  }
})
