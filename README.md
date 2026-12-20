# HSI directionality analysis

R code for **Shifts in clinician management decisions following exposure to an AI model validated to assess hydronephrosis severity: A simulated pre-deployment study**.

The study compared management recommendations before and after clinicians saw the Hydronephrosis Severity Index (HSI) output. The analysis used 6,733 complete pairs of recommendations from 23 clinicians reviewing 293 case presentations. The fourth recommendation was **surgical referral**. The HSI score estimates the probability of future surgery. The study had no control group and did not establish a benefit for patients.

## Run the public example

From the repository root, use R with dplyr, tidyr, tibble and lme4 installed.

```sh
Rscript examples/example_analysis.R
```

The example uses 1,728 fictional observations with identifiers beginning with `SYN_`. It prints a transition matrix, a two-way bootstrap revision estimate, a mixed-effects odds ratio, standardized probabilities and ten illustrative parametric bootstrap draws. It requires no private files. The small example can produce singular fits. The diagnostic flags are part of the demonstration. Its estimates and ten draws have no clinical interpretation.

## Run the study analysis on an authorized system

The workbook, case mappings, fitted models and generated outputs are restricted. Keep them on approved systems. The fitted models contain individual observations and the Figure 2 data include presentation-level scores. The public example is the only row-level dataset distributed here.

1. Start a fresh R session in the repository root. See [package versions](PACKAGE_VERSIONS.md) for the study environment and dependencies.
2. Supply the authorized workbook at `data/Silent Trial Data.xlsx` or set `HSI_DATA_PATH`. See the [data dictionary](DATA_DICTIONARY.md) for sheet and column names.
3. Copy `data/private_config.example.R` to `data/private_config.R` and fill the verified exclusion and two corrections from the source records. Alternatively, point `HSI_CONFIG_PATH` at the completed local configuration. Keep these mappings private.
4. Use a verified sex variable and code mapping or the authorized `data/private_sex_lookup.csv` if available. Without a complete verified mapping, Table 1 sex rows remain missing and the check labels them **unverified**. The other analyses can proceed.
5. Run the following command from the repository root.

```sh
Rscript run_all.R
```

The launcher runs steps 00 through 09 in order and checks the results. The 3,000 parametric refits in step 05 can take considerable time. For a full run, leave `HSI_CATEGORICAL_CHECK_ONLY` unset. In an interactive diagnostic session, setting it to `1` before sourcing step 05 stops that script after the categorical models.

## Resume a completed step 05 after an R restart

Use a fresh R session in the original project folder. Use this route only if the input data, mappings and models are unchanged and both `derived/analysis_objects.rds` and `derived/final_model_objects.rds` come from the same completed analysis. Keep the corresponding CSV summaries in `output/tables/`.

```r
source("HSI_resume_after_05.R")
source("analysis/06_figure2.R")
source("analysis/07_subgroups.R")
source("analysis/08_review_order.R")
restore_any_revision()
source("analysis/09_diagnostics.R")
source("checks/check_reported_counts.R")
```

The recovery script checks eligibility, model rows, bootstrap draw counts, Table 4 estimates and primary percentile intervals. It does not repeat the bootstraps. The separate `restore_any_revision()` call refits the single any-revision model omitted from the saved list. Skip this call during a normal full run.

## Outputs and checks

| File or folder | Purpose |
|---|---|
| `analysis/00_setup.R`, `01_prepare_data.R` | Packages, study configuration, presentation alignment and paired data |
| `analysis/02_descriptive_tables.R` | Tables 1–3 and S1 Tables A, C and F, including management transitions |
| `analysis/03_cluster_bootstrap.R` | Revision proportion, paired category shifts and global Wald test |
| `analysis/04_model_helpers.R`, `05_models.R` | Mixed models, standardization, Tables 4–5 and S1 Table D |
| `analysis/06_figure2.R` | Figure 2 and checks against the stored bootstrap estimates |
| `analysis/07_subgroups.R` | Exploratory interactions and eligible counts for S1 Table B |
| `analysis/08_review_order.R`, `09_diagnostics.R` | Review-order models and S1 Table E |
| `checks/check_reported_counts.R` | Count checks and numerical comparisons at reported precision |
| `output/tables/`, `output/figures/` | Local CSV tables and plots |
| `derived/` | Restricted datasets, model objects and full-run session information |

When the analysis objects are in memory after step 09, `source("checks/check_reported_counts.R")` runs the comparisons without fitting models. Inspect the four `check_*_reported.csv` files and any warnings. A displayed lower limit of <0.01% is checked as an inequality. Rounding uses the original numbers directly. Differences between platforms, optimizers and package versions can affect the last reported digit.

See [model specifications](MODEL_SPECIFICATIONS.md) for denominators, model formulas, uncertainty calculations and diagnostics. All 293 presentations are retained as presentation-level clusters. Repeated source identifiers do not establish that these are 293 distinct patients. Figure 1 and S1 Figures A and B are study illustrations. The case-screening flowchart draws on a separate institutional export outside this workflow.

## Version history

The [previous Zenodo archive](https://doi.org/10.5281/zenodo.22310793) corresponds to v1.0.1. The [changelog](CHANGELOG.md) describes the revised analyses. The repository contains the analysis code and synthetic example only. It does not redistribute the HSI neural network or its training data.
