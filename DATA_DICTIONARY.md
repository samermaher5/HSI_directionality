# Data dictionary

## Restricted source workbook

Column names below are the names **after** `janitor::clean_names()`. The actual workbook is not distributed.

| Sheet | Variable | Definition / coding |
|---|---|---|
| Decision Making Data | `clinician_id` | Study-assigned clinician identifier, not a name |
| Decision Making Data | `patient_case_id` | Original source case identifier; may repeat across distinct presentations |
| Decision Making Data | `initial_decision`, `post_model_decision` | 1 discharge; 2 repeat ultrasound; 3 diuretic renogram; 4 surgical referral. `?`, `(Not on ppt)`, blank or non-numeric annotations are treated as missing in the relevant decision field. |
| Patient Variables | `patient_case_id` | Original case identifier, used with occurrence order to match presentations |
| Patient Variables | `prediction_number` | HSI-predicted probability of surgery displayed to clinician, proportion 0–1; unmodified model probabilities unavailable |
| Patient Variables | `colour_1_green_2_yellow_3_red` | Displayed traffic-light category: 1 green, 2 yellow, 3 red; not recalculated from numerical score |
| Patient Variables | `age` | Age at baseline, months |
| Patient Variables | `apd_us1` | Baseline ultrasound anteroposterior diameter, mm |
| Patient Variables | `sfu_us1` | Society for Fetal Urology grade, integer 1–4 |
| Patient Variables | `renal_scan` | 1 renal scan performed; other nonmissing codes represent no scan in the source summary; confirm original coding locally |
| Patient Variables | `surgery` | 1 actual surgery during follow-up; other nonmissing codes represent no surgery in the source summary; confirm original coding locally |
| Patient Variables | sex (local mapping) | Female/Male; original variable name and coding not present in the supplied R script. Provide verified `sex_column` and `sex_codes` or a presentation-keyed lookup locally. |
| Demographic | `clinician_id` | Study-assigned clinician identifier |
| Demographic | `specialty_uro_1_neph_2` | 1 pediatric urology; 2 pediatric nephrology |
| Demographic | `designation` | 1 and 3 → resident/novice APP; 2 → fellow; 4 and 5 → staff/expert APP |

Other source columns (e.g. confidence ratings, duplicate annotation, years of experience) are not required for the primary models. No patient identifiers, clinician names or original case-level data should be published.

## Derived variables

| Variable | Definition |
|---|---|
| `raw_decision_row`, `raw_patient_row` | Original worksheet row order after import, excluding header |
| `presentation_order` | Common review sequence after removing the presentation without a displayed HSI output |
| `occurrence_within_case` | Sequence number among repeated original identifiers |
| `presentation_id` | Presentation-level cluster; repeated original identifiers receive occurrence suffixes. Do not collapse distinct presentations. |
| `risk_colour`, `risk_group` | Retained displayed risk category, corrected where source verification identified a transcription error |
| `pre_decision`, `post_decision` | Integer initial and post-HSI recommendation codes, 1–4 |
| `initial_plan`, `post_plan` | Factor versions of management codes |
| `changed` | 1 if post differs from pre, otherwise 0 |
| `decision_change` | Post minus pre; sign indicates direction under the analytical ordering |
| `step_size` | Absolute decision change |
| `change_direction` | Escalation, de-escalation, no change |
| `hsi_prob_10` | Displayed probability / 0.10; one unit is 10 percentage points |
| `hsi_z`, `hsi_risk_scaled` | Centered and scaled using mean and SD of displayed probabilities across distinct presentations; transform slope back using 0.10/SD |
| `escalation` | 1 when post > pre; eligible only when pre < 4 |
| `de_escalation` | 1 when post < pre; eligible only when pre > 1 |
| `transition_to_surgery` | Code name for transition to **surgical referral**, not actual surgery; eligible only when pre is 2 or 3 |
| `transition_to_discharge` | 1 if post is 1; eligible only when pre is 2 |
| `specialty`, `experience_group` | Clinician-level grouped labels |
| `session_number`, `session_c` | Seven approximately equal ordered blocks (1–7, centered to 0–6); not verified exact session boundaries |
| `pre_hsi_concordant`, `post_hsi_concordant` | Green: recommendation 1/2; yellow: 2/3; red: 3/4 |
| `became_concordant` | Initially discordant, post-HSI concordant; modeled only among initially discordant observations |

## Missingness and denominators

The presentation roster contains 293 presentations and 23 clinicians; 6,739 eligible review rows, of which 6,733 are complete pairs. Six incomplete paired responses were excluded; no imputation. Displayed probability and category are also required. Descriptive risk summaries use all complete pairs within risk groups. Table 1 uses one row per presentation; actual surgery percentages use nonmissing surgery observations. Transition matrices use row-specific denominators. Model eligibility is defined above. The number of eligible presentations in a subgroup counts distinct presentations represented by at least one eligible observation, not the number of events.

## Public synthetic example

`examples/synthetic_example.csv` contains fictional identifiers `SYN_C*` and `SYN_P*`, displayed probabilities, risk categories, initial/post recommendations, and presentation order. Values were generated from an illustrative probabilistic mechanism, not from real records, and are not fitted to manuscript estimates. The example is intentionally smaller and has different probabilities and transitions.
