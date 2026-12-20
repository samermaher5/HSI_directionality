# Statistical model specifications

## Descriptive analyses

Paired pre/post recommendations are analyzed as ordered categories 1–4 for directional changes, with exact individual transition matrices reported separately without imposing the ordering. All 293 presentations are retained after the original no-output exclusion; 6,733 complete paired observations. The two verified display transcription corrections are applied before analysis; displayed traffic-light categories are retained rather than re-derived from numerical thresholds.

The proportion revised and category-specific post-minus-pre percentage-point changes use a two-way cluster (pigeonhole) bootstrap: independently sample clinician and presentation clusters with replacement, multiply their multiplicity weights for each paired observation, and recompute weighted means. 10,000 replicates, seed 2026 for each resampling calculation. The study used Mersenne-Twister, Inversion and the legacy Rounding sampler to reproduce its original random-number stream. Percentile 95% CIs. Global Wald statistic uses the bootstrap covariance of the first three category differences (the fourth is redundant); conventional Stuart–Maxwell marginal homogeneity test is complementary. Reference: Owen AB. The pigeonhole bootstrap. Ann Appl Stat. 2007;1:386–411. doi:10.1214/07-AOAS122.

## Mixed-effects logistic models

All models use binomial logit, maximum likelihood with Laplace approximation (nAGQ=1), crossed clinician and presentation random intercepts, and outcome-specific eligibility. Formula notation `(1|clinician_id)+(1|presentation_id)` is abbreviated as `RE` below.

| Outcome | Eligible pre-decision | Model |
|---|---|---|
| Any revision | All | `changed ~ risk_group + RE` |
| Escalation | 1,2,3 | `escalation ~ risk_group + initial_plan + RE` |
| De-escalation | 2,3,4 | `de_escalation ~ risk_group + initial_plan + RE` |
| Transition to surgical referral | 2,3 | `transition_to_surgery ~ risk_group + initial_plan + RE` |
| Continuous-score models | As above | replace `risk_group` with `hsi_prob_10`; univariable omits `initial_plan` |
| Transition to discharge | 2 | `transition_to_discharge ~ hsi_risk_scaled + RE`; univariable and adjusted identical |
| Splines | Escalation/de-escalation eligibility | `outcome ~ splines::ns(prediction_number,df=3) + initial_plan + RE` |

Most models use BOBYQA (maxfun=200000). Categorical and spline de-escalation use Nelder–Mead. For categorical escalation, a preliminary nAGQ=0 fit supplies starting values to the final nAGQ=1 fit. Discharge optimizer comparison uses both with the centered/scaled predictor, retaining BOBYQA. Wald OR intervals exponentiate beta ± 1.96 SE. Centered/scaled predictors are rescaled on the log-odds scale by 0.10/SD. Random intercept variances, convergence codes/messages and singularity are recorded.

## Standardized probabilities (Table 4; Table D; Fig 2B)

For each categorical outcome fit, construct the cross-product of risk category and eligible initial plans. Compute fixed-effect linear predictors (random effects set to zero) and integrate the logistic transformation over the normal distribution of the sum of the independent clinician and presentation random intercepts, variance equal to the sum of estimated variances. Average the resulting probabilities using the **same pooled eligible initial-plan proportions for every risk category**, rather than risk-specific weights. These are population-averaged model-based probabilities, not observed event proportions. Numerical integration uses `integrate` over the standard normal distribution with relative tolerance 1e-9. The helper outputs percentages.

`bootMer` uses 1,000 parametric refits per outcome with `use.u=FALSE`, seed 2026 before the three sequential runs. Primary percentile CIs use all finite returns; sensitivity CIs exclude refits flagged for convergence or singularity. Overall risk-category associations are likelihood-ratio tests comparing full versus reduced models without risk category (2 df), using identical outcome-specific data.

## Figure 2A

Natural cubic spline mixed models (3 df), population averaging over independent normal random intercepts and common eligible initial-plan weights. An 80-node Gaussian quadrature rule is checked against direct integration. 2,000 multivariate normal draws of the fixed-effect coefficient vector from its estimated covariance matrix; random-effect variances fixed. Pointwise approximate 95% intervals, not simultaneous confidence bands. Seeds 2026 (escalation), 2027 (de-escalation). Rug marks represent one displayed score per presentation and are therefore kept in restricted outputs.

## Exploratory interactions (Table B)

For escalation, de-escalation and surgical referral, fit a full model with `hsi_z * specialty + initial_plan + RE` or `hsi_z * experience_group + initial_plan + specialty + RE`. Reduced models omit only the interaction term. For each comparison the script checks the reduced model first. It reuses an in-memory model only after checking the formula, ordered data, design matrix and fit diagnostics. Full models start with the reduced estimates and zero interaction coefficients. If needed, the script tries default and preliminary starts with BOBYQA, then nloptwrap and Nelder–Mead. The final fallback orders the grouping-factor levels by first appearance while retaining cluster membership. A preliminary nAGQ=0 fit can supply starting values only. Every retained fit uses nAGQ=1. The script checks convergence messages, optimizer codes, singularity, design rank and curvature. It stops before writing a new Table B if any comparison remains unresolved. The verified stepwise run used Nelder–Mead for the full escalation-by-experience model and BOBYQA for the other retained subgroup fits. The optimizer columns in the result identify the actual choices in each run. Estimate subgroup slopes using `emmeans::emtrends`, asymptotic Wald intervals and transformation to OR per 0.10 increase. Likelihood-ratio interaction tests are exploratory; no claim of confirmatory evidence. Counts of clinicians, distinct eligible presentations, and eligible clinician-presentation observations are computed from the full model frame.

## Exploratory review order

Common case sequence divided with `ntile(presentation_order,7)`, with the block centered to 0–6. Three models: pre-HSI concordance, post-HSI concordance, and becoming concordant among initially discordant recommendations, each with `session_c + risk_group + RE`. Wald OR per block. This cannot distinguish learning, fatigue or temporal adaptation from case-order effects.

All tests are two-sided where applicable, with P < 0.05 as described in the manuscript; outcomes and interactions are complementary/exploratory rather than independent confirmatory hypotheses.
