# Executed validation for perfshift 0.2.0

* R 4.4.2 on Windows: R CMD build and R CMD check --no-manual, Status: OK;
  zero errors, warnings or notes; 62 test assertions passed without warnings.
* CPython 3.12.14, Windows x64: source distribution built into a wheel, then
  installed in a fresh environment. All 13 Python tests passed.
* Polars conversion agreed with pandas; a weighted scikit-learn callback
  completed a foldwise point fit and nine full-refit bootstrap replicates.
* Matched native R/Python cell difference <=5.56e-16, component difference
  <=5.28e-16 and uniform-stream difference <=4.45e-16.
* Three-factor experiment: 1,000 distinct datasets, 199,000 variance
  replicates, no failed fits. Both-correct AUC component coverage 92.8-96.8%,
  maximum Monte Carlo SE 2.31 percentage points.
* NHANES: 499 replicates; MIMIC-IV demo: 199; paired PBC: 499. None failed.

The R check used the locally available Rtools45 GCC 14.3 with R 4.4.2, which was
built with GCC 13.3. These successful local checks are not a substitute for
testing the officially matched toolchain and other operating systems. The
current remote CI results are available at https://github.com/setrojalabs/perfshift/actions. CRAN incoming checks, registry
acceptance, registry namespace availability and acceptance are not claimed.

The original 72,000-dataset methods study and 6,000-analysis software experiment
are retained as historical evidence and were not re-executed in full during
this extension. Their failure conventions and computational engines are labeled.
This experiment does not validate every learner, projection, overlap target
or theoretical extension. See capabilities.md for implementation boundaries.
