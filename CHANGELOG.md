# Changelog

## v2.0.0 — Revised manuscript analysis

- Applied the two verified display corrections through a restricted local mapping. Retained the categories that clinicians saw and kept distinct presentations separate.
- Used two-way clinician and presentation resampling for confidence intervals on overall revision and management shifts. Added the global Wald test.
- Standardized probabilities over a common distribution of eligible initial recommendations and integrated over both random intercepts. Added 1,000 parametric bootstrap draws per outcome and sensitivity intervals after excluding flagged refits.
- Reported continuous associations per 10 percentage points of displayed predicted risk. Added eligibility counts, interaction model diagnostics, individual transitions, seven-block review-order analyses and revised Figure 2.
- Included recovery from the saved bootstrap fits and validation of subgroup fits before reuse. The launcher runs the ten current analysis scripts by name.
- Added aggregate comparisons against the revised tables, including direct rounding of the full-precision estimates. The verification script reports unavailable Table 1 sex counts separately.
- Added the data dictionary, specifications, R environment and a fictional example for public use.

## v1.0.1

The earlier analysis was archived on [Zenodo](https://doi.org/10.5281/zenodo.22310793).
