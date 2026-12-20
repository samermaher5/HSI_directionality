bootstrap_data <- analysis_paired %>%
  mutate(
    changed = as.integer(pre_decision != post_decision),
    clinician_index = as.integer(factor(clinician_id)),
    case_index = as.integer(factor(presentation_id))
  )

n_clinicians <- n_distinct(bootstrap_data$clinician_id)
n_cases <- n_distinct(bootstrap_data$presentation_id)

set.seed(2026)

B <- 10000

boot_change <- replicate(B, {
  
  clinician_weights <- tabulate(
    sample.int(n_clinicians, n_clinicians, replace = TRUE),
    nbins = n_clinicians
  )
  
  case_weights <- tabulate(
    sample.int(n_cases, n_cases, replace = TRUE),
    nbins = n_cases
  )
  
  weights <-
    clinician_weights[bootstrap_data$clinician_index] *
    case_weights[bootstrap_data$case_index]
  
  weighted.mean(bootstrap_data$changed, weights)
})

change_rate_results <- tibble(
  Observations = nrow(bootstrap_data),
  Clinicians = n_clinicians,
  Presentations = n_cases,
  Changed = sum(bootstrap_data$changed),
  Percent = 100 * mean(bootstrap_data$changed),
  Lower_CI = 100 * quantile(boot_change, 0.025),
  Upper_CI = 100 * quantile(boot_change, 0.975),
  Bootstrap_SE = 100 * sd(boot_change)
)

print(change_rate_results, width = Inf)


# Management categories
plan_labels <- c(
  "Discharge",
  "Repeat ultrasound",
  "Diuretic renogram",
  "Surgical referral"
)

# Within-pair changes in category membership
delta <- sapply(1:4, function(k) {
  as.integer(bootstrap_data$post_decision == k) -
    as.integer(bootstrap_data$pre_decision == k)
})

colnames(delta) <- plan_labels

observed_delta <- colMeans(delta)

# Two-way cluster bootstrap
set.seed(2026)

B <- 10000

boot_delta <- t(replicate(B, {
  
  clinician_weights <- tabulate(
    sample.int(n_clinicians, n_clinicians, replace = TRUE),
    nbins = n_clinicians
  )
  
  case_weights <- tabulate(
    sample.int(n_cases, n_cases, replace = TRUE),
    nbins = n_cases
  )
  
  weights <-
    clinician_weights[bootstrap_data$clinician_index] *
    case_weights[bootstrap_data$case_index]
  
  as.numeric(crossprod(weights, delta)) / sum(weights)
}))

colnames(boot_delta) <- plan_labels

# Category-specific percentage-point changes
management_shift_results <- tibble(
  Recommendation = plan_labels,
  
  Pre_percent = 100 * sapply(1:4, function(k) {
    mean(bootstrap_data$pre_decision == k)
  }),
  
  Post_percent = 100 * sapply(1:4, function(k) {
    mean(bootstrap_data$post_decision == k)
  }),
  
  Change_pp = 100 * observed_delta,
  
  Lower_CI = 100 * apply(
    boot_delta, 2, quantile, probs = 0.025
  ),
  
  Upper_CI = 100 * apply(
    boot_delta, 2, quantile, probs = 0.975
  )
)

print(management_shift_results, width = Inf)

# Use three categories because changes across
# all four categories sum to zero

d <- observed_delta[1:3]

V <- cov(boot_delta[, 1:3])

# Check covariance matrix
print(eigen(V, symmetric = TRUE)$values)

wald_statistic <- as.numeric(
  t(d) %*% solve(V, d)
)

global_shift_test <- tibble(
  Test = "Two-way cluster bootstrap covariance Wald test",
  Statistic = wald_statistic,
  DF = 3,
  P_value = pchisq(
    wald_statistic,
    df = 3,
    lower.tail = FALSE
  )
)

write_result(change_rate_results,"overall_revision_bootstrap")
write_result(management_shift_results,"management_shift_bootstrap")
write_result(global_shift_test,"global_shift_test")
