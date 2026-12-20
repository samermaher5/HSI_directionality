# Restricted input directory

Never commit the study workbook or private mapping/configuration files. Supply the workbook on an authorized institutional system, either in this directory or by `HSI_DATA_PATH`. See the root README and data dictionary. The public example uses only fictional data in `examples/`.

Copy `private_config.example.R` to `private_config.R` locally and fill the verified mappings. The original workbook must include the correct occurrence order for repeated identifiers in both sheets; verify this against original presentation material. The two HSI corrections must be applied using the verified source records. A local sex lookup, if necessary, must contain one row per presentation with `presentation_id,sex_label` and confirmed Female/Male coding. Do not commit the lookup.
