# perfshift

**Doubly robust decomposition and joint inference for prediction performance under distribution and design shift**

perfshift separates changes in prediction performance into case-mix,
outcome-mechanism and, optionally, prediction-rule contributions. R and Python
call a shared C++17 core. Attribution is descriptive conditional on the declared
covariates and target populations; it does not by itself identify causal effects.

Version 0.2.0 is available from this GitHub repository under GPL-3.
CRAN and PyPI publication are not claimed.

## Install

Install the R package directly from GitHub:

```r
install.packages("remotes")  # once
remotes::install_github("setrojalabs/perfshift", subdir = "r-pkg")
library(perfshift)
```

Install the native Python package directly from GitHub:

```sh
python -m pip install "git+https://github.com/setrojalabs/perfshift.git#subdirectory=python-pkg"
```

Source installation needs a C++17 compiler; the Python Git URL also needs Git.
On Windows, use Rtools matching your R version for R, and Microsoft C++ Build
Tools for a Python source build. A CPython 3.12 Windows x64 wheel and standalone
source archives are provided on the [Releases page](https://github.com/setrojalabs/perfshift/releases).
Download the matching wheel and install it with `python -m pip install <wheel-file>`
to avoid local compilation. R dependencies include Rcpp and survey; Python needs
Python 3.10+, NumPy, pandas and SciPy. Installation resolves these dependencies.
Native Python does not need R or rpy2.

From a downloaded and extracted repository, you can instead run
`R CMD INSTALL r-pkg` or `python -m pip install ./python-pkg`.
For a reproducible study, pin a release tag or commit and record package versions.

## R example

```r
library(perfshift)
d <- perfshift_example(seed=11)
pair <- perfshift_cohort(d[[1]], d[[2]], psu="psu", strata="strata", weights="weight")
fit <- perfshift_fit(pair, score=~risk, outcome=~y, casemix=~x, folds=1)
result <- perfshift_decompose(fit, metrics=c("auc", "brier"))
uncertainty <- perfshift_infer(result, method="bootstrap", B=199, seed=21)
summary(uncertainty)
coef(result)
vcov(uncertainty)
```

For a second independently trained rule, include its predictions in both data
frames and pass `score1=~updated_risk` to `perfshift_decompose`.

## Python example

```python
import pandas as pd
from perfshift import SurveyPair, decompose, infer, contrast
wave0 = pd.read_csv("r-pkg/inst/extdata/wave0.csv")
wave1 = pd.read_csv("r-pkg/inst/extdata/wave1.csv")
pair = SurveyPair(wave0, wave1, weights="weight", psu="psu", strata="strata")
result = decompose(pair, "y", "risk", ["x"], folds=1)
uncertainty = infer(result, B=199, seed=21)
print(result.components)
print(contrast(uncertainty, {"case_mix:auc": 1, "outcome:auc": -1}))
```

`score1="updated_risk"` enables eight-cell, three-factor attribution. Pandas and
Polars frames are accepted; Polars is optional. `sklearn_learner(estimator)`
clones a classifier and passes sample weights on each fit. The estimator must
support weighted fitting and binary probability predictions. Configure its
intercept appropriately because perfshift supplies an intercept column.
Callbacks must return one probability per prediction row and refit afresh.
Arbitrary learner inference requires additional rate and regularity conditions.

## Sampling contracts and failure reporting

* Independent samples keep period-specific strata and covariance contributions.
* Linked ordinary samples require the same observed PSU frame and strata,
  common folds and multipliers, and the stated first-stage sampling approximation.
* Partial overlap requires a justified supplied joint replicate plan, including
  scales, centering and degrees of freedom. Matching identifiers alone is insufficient.
* Omitted weights mean unit weights. Omitted PSU identifiers declare independent
  rows, which is inappropriate for repeated observations on a participant.
* Every variance replicate refits nuisances. Failures remain in the result and
  withhold intervals. Zero-variance contrasts are flagged rather than assigned Wald p-values.

Signed measures can yield inadmissible metrics. Optional nonnegative projection
matches the complete requested metric basis and preserves those metrics when
feasible; it cannot repair an incompatible target moment while preserving it.
`overlap_weight=True` (R: `TRUE`) uses an estimated common e(1-e) tilt. It changes
the target and additionally depends on the membership model.

## Evidence and reproducibility

Four applications are documented in [reproduction](../reproduction/README.md):
Nigeria DHS (original, access-controlled microdata), public NHANES, the open
MIMIC-IV demo, and public longitudinal PBC measurements. The latter three have
executed scripts and aggregate results; no patient-level data are bundled.
The MIMIC demo is a small workflow example, not clinical validation. PBC targets
observed paired follow-up, without correcting informative attrition.

A 1,000-dataset experiment completed 199,000 variance replicates without
failures. Both-correct AUC component coverage ranged from 92.8% to 96.8%
(maximum Monte Carlo SE 2.31 percentage points). This evaluates the specified
default parametric workflow, not every extension. Historical simulations
are labeled separately. Matched R/Python point estimates agreed within 1e-10.

See [capabilities](../docs/capabilities.md), [statistical contracts](../docs/statistical-contracts.md),
[validation](../docs/validation.md), and the [JOSS source](../paper/paper.md).

## Development and citation

The canonical header is `core-cpp/include/perfshift_core.hpp`; synchronized
copies ship in each standalone source package. Run `python tools/check_headers.py`
after changes. Python tests: `python -m unittest discover -s python-pkg/tests -v`.
R tests and examples run through `R CMD build r-pkg` and `R CMD check perfshift_0.2.0.tar.gz`.
See [GitHub Actions](https://github.com/setrojalabs/perfshift/actions) for checks on the published commit.

Authors: Sunday A. Adetunji and Oluwatimileyin C. Adetunji. See `CITATION.cff`.
Contact: sundayadetunjisa@gmail.com. Contributions and reproducible issue reports
are welcome under [CONTRIBUTING.md](CONTRIBUTING.md).
