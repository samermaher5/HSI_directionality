# Copy to data/private_config.R and fill from the authorized study records.
excluded_case_ids <- numeric(0)
probability_corrections <- setNames(numeric(0),character(0))
risk_corrections <- setNames(integer(0),character(0))
# Optional verified sex variable: specify exact cleaned column name and actual codes.
sex_column <- NULL
# sex_codes <- c("actual_female_code"="Female", "actual_male_code"="Male")
