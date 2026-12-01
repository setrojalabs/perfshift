# Historical methods-study reproduction

This directory preserves the analysis scripts underlying the original
72,000-dataset study, its 4,000-dataset design comparison and Nigerian application.
It is separate from the native perfshift 0.2.0 experiment in the parent directory.
Only scripts and aggregate tables are included. No restricted microdata or
derived participant-level analysis files are distributed.

Run from this directory. See R/run_all.R for the complete dependency list and
stage order. Start with `Rscript --vanilla R/run_all.R tests`. The full historical
simulation is `Rscript --vanilla R/run_all.R simulation`; it is computationally
substantial. Existing aggregate files do not substitute for simulation batches.

For authorized DHS users, set environment variables NDHS_BR_2018 and
NDHS_BR_2024 to the locally held birth-recode files, then run
`Rscript --vanilla R/run_all.R applied`. The workflow writes local derived data
under data/local, which is excluded from Git. Outcome instruments differ across
surveys; read Appendix C before interpreting the outcome-mechanism component.
The historical intervals condition on successful replicates as explicitly
documented in the methods paper. Current native-package inference instead
withholds intervals if a required replicate fails.

These scripts were not re-executed in full during the native software extension;
the archived aggregate results retain their original provenance. Public NHANES,
MIMIC demo and PBC scripts provide empirical reproduction without DHS access.
