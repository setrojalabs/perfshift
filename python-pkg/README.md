# perfshift native Python interface

Doubly robust decomposition and joint inference for prediction performance under distribution and design shift.

Install from this directory using `python -m pip install .`; a C++17 compiler is
required for a source build. R is not required. Version 0.2.0, GPL-3.0-only.

```python
from perfshift import SurveyPair, decompose, infer
pair = SurveyPair(wave0, wave1, weights="weight", psu="psu", strata="strata")
result = decompose(pair, "y", "risk", ["x"])
uncertainty = infer(result, B=499)
```

Both inputs are pandas or Polars data frames. Scores must be fixed independently
of evaluation outcomes and lie in (0,1). Add `score1="updated_risk"` to evaluate
both fixed rules on both samples and separate the rule contribution.

Independent, common-frame linked and explicitly supplied joint-replicate
designs have different contracts. Every replicate refits nuisances; failures
withhold intervals. The repository documentation explains these contracts,
projection feasibility, changed-target overlap sensitivity, custom learners,
equivalence contrasts and validation. This is descriptive attribution, not
automatic causal identification. Continuous finite-moment point estimation is
available separately; general censored-outcome estimation is not implemented.
