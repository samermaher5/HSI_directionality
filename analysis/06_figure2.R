# HSI Figure 2: corrected transcription-error analysis
# Run in the existing session after refitting spline models and Table 4.
# Preserves earlier figures; no model refitting or parametric bootstrap.
library(dplyr)
library(ggplot2)
library(patchwork)

stopifnot(exists("model_escalation_spline_corrected"),
          exists("model_deescalation_spline_corrected"),
          exists("continuous_populations"), exists("table4_corrected"))

# Gaussian quadrature for the sum of independent normal random intercepts.
normal_quadrature <- function(n = 40L) {
  J <- matrix(0, n, n)
  for (i in seq_len(n - 1L)) {
    J[i, i + 1L] <- J[i + 1L, i] <- sqrt(i)
  }
  e <- eigen(J, symmetric = TRUE)
  list(nodes = e$values, weights = e$vectors[1, ]^2)
}

integrate_logistic <- function(eta, sd, quadrature) {
  out <- eta * 0
  for (i in seq_along(quadrature$nodes)) {
    out <- out + quadrature$weights[i] *
      plogis(eta + sd * quadrature$nodes[i])
  }
  out
}

make_marginal_curve <- function(model, model_data, outcome,
                                n_grid = 200L, n_draws = 2000L,
                                seed = 2026L) {
  mf <- model.frame(model)
  stopifnot(nrow(mf) == nrow(model_data))
  plan <- droplevels(mf$initial_plan)
  weights <- prop.table(table(plan))
  grid <- expand.grid(
    prediction_number = seq(min(model_data$prediction_number),
                            max(model_data$prediction_number),
                            length.out = n_grid),
    initial_plan = names(weights),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  grid$initial_plan <- factor(grid$initial_plan, levels = levels(plan))
  grid$weight <- as.numeric(weights[as.character(grid$initial_plan)])

  # Preserve the fitted natural spline basis and contrasts.
  fixed_terms <- stats::delete.response(stats::terms(model, fixed.only = TRUE))
  X <- stats::model.matrix(fixed_terms, data = grid,
    contrasts.arg = attr(lme4::getME(model, "X"), "contrasts"))
  beta <- lme4::fixef(model)
  X <- X[, names(beta), drop = FALSE]
  eta <- drop(X %*% beta)
  eta_check <- predict(model, newdata = grid, type = "link", re.form = NA)
  stopifnot(max(abs(eta - eta_check)) < 1e-7)

  sd_re <- sqrt(sum(as.data.frame(lme4::VarCorr(model))$vcov))
  q <- normal_quadrature(80L)
  point <- integrate_logistic(eta, sd_re, q)
  exact <- vapply(eta, function(a) {
    integrate(function(z) plogis(a + sd_re * z) * dnorm(z),
              -Inf, Inf, rel.tol = 1e-9)$value
  }, numeric(1))
  stopifnot(max(abs(point - exact)) < 1e-5)

  # Pointwise approximate confidence intervals: fixed-effect uncertainty only.
  set.seed(seed)
  draws <- MASS::mvrnorm(n_draws, mu = beta,
                         Sigma = as.matrix(stats::vcov(model)))
  sim_prob <- integrate_logistic(X %*% t(draws), sd_re, q)
  scores <- sort(unique(grid$prediction_number))
  result <- lapply(scores, function(score) {
    ix <- which(grid$prediction_number == score)
    w <- grid$weight[ix]
    stopifnot(abs(sum(w) - 1) < 1e-10)
    sim <- colSums(sweep(sim_prob[ix, , drop = FALSE], 1, w, "*"))
    ci <- quantile(sim, c(0.025, 0.975), names = FALSE)
    data.frame(prediction_number = score,
               adjusted_probability = sum(point[ix] * w),
               ci_lower = ci[1], ci_upper = ci[2], Outcome = outcome)
  })
  do.call(rbind, result)
}

# Panel A: corrected model fits and matching analysis populations.
corrected_panelA <- rbind(
  make_marginal_curve(model_escalation_spline_corrected,
                      continuous_populations$Escalation,
                      "Escalation", seed = 2026L),
  make_marginal_curve(model_deescalation_spline_corrected,
                      continuous_populations$Deescalation,
                      "De-escalation", seed = 2027L)
)

# Confirm that Table 4 has been corrected to percentages, not 100x percentages.
stopifnot(all(is.finite(table4_corrected$Probability)),
          all(table4_corrected$Probability >= 0 & table4_corrected$Probability <= 100),
          all(table4_corrected$Lower_CI >= 0),
          all(table4_corrected$Upper_CI <= 100))
# Verify exact agreement with the saved bootstrap estimates (already percentages).
boot_lookup <- list(Escalation = boot_esc_corrected,
                    `De-escalation` = boot_deesc_corrected,
                    `Transition to surgical referral` = boot_surg_corrected)
for (outcome in names(boot_lookup)) {
  b <- boot_lookup[[outcome]]
  t4 <- table4_corrected[table4_corrected$Outcome == outcome, ]
  stopifnot(nrow(t4) == 3L,
            max(abs(t4$Probability - unname(b$t0[as.character(t4$Risk)]))) < 1e-7)
  for (i in seq_len(nrow(t4))) {
    g <- as.character(t4$Risk[i])
    valid <- apply(b$t[, c("Green", "Yellow", "Red"), drop = FALSE], 1,
                   function(x) all(is.finite(x)))
    ci <- quantile(b$t[valid, g], c(0.025, 0.975), names = FALSE)
    stopifnot(max(abs(c(t4$Lower_CI[i], t4$Upper_CI[i]) - ci)) < 1e-7)
  }
}

corrected_panelB <- table4_corrected %>%
  filter(Outcome %in% c("Escalation", "De-escalation")) %>%
  transmute(
    Outcome = factor(Outcome, levels = c("Escalation", "De-escalation")),
    risk_group = factor(Risk, levels = c("Green", "Yellow", "Red")),
    probability = Probability / 100,
    ci_lower = Lower_CI / 100,
    ci_upper = Upper_CI / 100,
    x_num = as.integer(risk_group)
  )
corrected_panelA$Outcome <- factor(corrected_panelA$Outcome,
                                   levels = c("Escalation", "De-escalation"))
stopifnot(nrow(corrected_panelB) == 6L,
          all(is.finite(corrected_panelB$probability)),
          all(corrected_panelB$ci_lower >= 0),
          all(corrected_panelB$ci_upper <= 1))

# One corrected score per presentation for the rug.
presentation_scores_corrected <- analysis_paired %>%
  distinct(presentation_id, prediction_number)
stopifnot(nrow(presentation_scores_corrected) == 293L,
          !anyDuplicated(presentation_scores_corrected$presentation_id))

cols <- c("Escalation" = "#D55E00", "De-escalation" = "#0072B2")
prob_axis <- function() scale_y_continuous(
  labels = scales::percent_format(accuracy = 1),
  breaks = seq(0, 1, 0.25), limits = c(0, 1),
  expand = expansion(mult = c(0.02, 0.03)))
common_theme <- theme_minimal(base_size = 12.5) + theme(
  panel.grid.minor = element_blank(),
  plot.title = element_text(face = "bold", size = 12),
  legend.position = "top", legend.title = element_blank())
ylab <- "Standardized probability of management revision"

corrected_plotA <- ggplot(corrected_panelA,
  aes(x = prediction_number, y = adjusted_probability, colour = Outcome)) +
  geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper, fill = Outcome),
              alpha = 0.16, colour = NA, show.legend = FALSE) +
  geom_line(linewidth = 1.2) +
  geom_rug(data = presentation_scores_corrected, aes(x = prediction_number),
           inherit.aes = FALSE, sides = "b", alpha = 0.18, colour = "grey35") +
  scale_colour_manual(values = cols) + scale_fill_manual(values = cols) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1),
                     breaks = seq(0.1, 0.8, 0.1)) +
  prob_axis() + common_theme +
  labs(title = "A. Continuous HSI model-predicted surgical risk",
       x = "Displayed HSI-predicted probability of surgery", y = ylab)

corrected_plotB <- ggplot(corrected_panelB,
  aes(x = x_num, y = probability, colour = Outcome, group = Outcome)) +
  annotate("rect", xmin = 0.5, xmax = 1.5, ymin = -Inf, ymax = Inf,
           fill = "#D9F2D9", alpha = 0.35) +
  annotate("rect", xmin = 1.5, xmax = 2.5, ymin = -Inf, ymax = Inf,
           fill = "#FFF4CC", alpha = 0.35) +
  annotate("rect", xmin = 2.5, xmax = 3.5, ymin = -Inf, ymax = Inf,
           fill = "#F9D6D5", alpha = 0.35) +
  geom_line(linewidth = 1.1, show.legend = FALSE) +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper),
                width = 0.07, linewidth = 0.85, show.legend = FALSE) +
  geom_point(size = 3, show.legend = FALSE) +
  scale_colour_manual(values = cols) +
  scale_x_continuous(breaks = 1:3, labels = c("Green", "Yellow", "Red"),
                     limits = c(0.5, 3.5)) +
  prob_axis() + common_theme +
  labs(title = "B. Standardized probabilities by HSI risk category",
       x = "HSI risk category", y = ylab)

corrected_figure2 <- patchwork::wrap_plots(
  corrected_plotA, corrected_plotB, widths = c(1, 1), guides = "collect"
) & theme(legend.position = "top")
print(corrected_figure2)
print(corrected_panelB)

corrected_figure_dir <- figure_dir
dir.create(corrected_figure_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(corrected_figure_dir, "Figure 2 - Corrected.png"),
       corrected_figure2, width = 13.5, height = 7.2, dpi = 600, bg = "white")
ggsave(file.path(corrected_figure_dir, "Figure 2 - Corrected.pdf"),
       corrected_figure2, width = 13.5, height = 7.2, bg = "white")
write.csv(corrected_panelA, file.path(corrected_figure_dir, "Panel A data.csv"),
          row.names = FALSE)
write.csv(corrected_panelB, file.path(corrected_figure_dir, "Panel B data.csv"),
          row.names = FALSE)
saveRDS(list(panelA = corrected_panelA, panelB = corrected_panelB,
             spline_models = corrected_spline_models,
             presentation_scores = presentation_scores_corrected),
        file.path(derived_dir, "Corrected_Figure2_Data.rds"))
cat("\nCorrected Figure 2 saved to:\n", corrected_figure_dir, "\n")
