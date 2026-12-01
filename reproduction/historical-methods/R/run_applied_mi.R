# Compatibility entry point. Multiple imputation is inapplicable after the
# DHS universe correction; structural absences must not be imputed.
source('R/run_missingness_audit.R')
