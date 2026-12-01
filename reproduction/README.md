# Reproducing the applications

The project has four applications: the original Nigerian DHS analysis and three
additional examples that reviewers can obtain without credentialed MIMIC access.
No application identifies a causal effect of time or a clinical intervention.

| Application | Evaluation sample | Dependence and purpose |
|---|---|---|
| Nigeria DHS 2018 and 2024 | 10,456 and 27,337 births in the original analysis | Complex repeated cross-sections; original substantive application |
| NHANES 2009–2010 and 2017–2018 | 5,729 and 4,932 complete-case adults | Public survey weights, strata and PSUs; independently trained baseline and updated prediction rules |
| MIMIC-IV Clinical Database Demo 2.2 | 130 admissions from 98 patients | Unit admission weights and patient clusters; small EHR workflow demonstration |
| Mayo Clinic PBC follow-up | 250 paired participants | Shared participant clusters; baseline and approximately one-year laboratory measurements |

## Public examples

Install the native Python package from `python-pkg`, then run from the repository
root, choosing directories outside the source tree for downloaded data:

```bash
python reproduction/nhanes_public.py --data ../public-data/nhanes --output ../results/nhanes --replicates 499
python reproduction/mimic_demo.py --data ../public-data/mimic-demo --output ../results/mimic-demo --replicates 199
```

After installing the R package from `r-pkg`, run:

```r
source("reproduction/pbc_longitudinal.R")
```

The NHANES script downloads official CDC demographic, blood-pressure and body-
measurement XPT files. It records source URLs and SHA-256 hashes. Models are
trained in 2007–2008 and 2013–2014 and held fixed during evaluation. Its endpoint
is elevated measured blood pressure, not a hypertension diagnosis. The target
is the weighted complete-case adult examination domain; it does not extrapolate
to participants with missing measurements. All full-frame PSUs are checked to
remain represented after domain restriction. Period labels keep independent
survey strata separate.

The MIMIC script downloads only the open 100-patient demo. Restricting admissions
to the patient's shifted anchor year makes the documented anchor-year interval
usable for the early-versus-late comparison. This yields 98 patients in the analysis.
The illustrative rules are specified independently of outcomes. This small
example is a reproducibility check, not evidence of clinical generalizability.
The demo uses the Open Data Commons Open Database License v1.0; the downloader
retains its license and verifies official checksums. Its license is distinct from the software's GPL-3 license.

The PBC script uses `survival::pbcseq` and selects the visit nearest day 365
within days 270–540. Only subjects observed with complete required measurements
at both visits enter the paired target. The source documents potentially
informative missingness. Linking subjects does not correct that selection,
and this clinical follow-up sample is not a population aging study.

The initial executed runs had no failed nuisance-refitting replicates: 499 for
NHANES, 199 for MIMIC demo and 499 for PBC. This is a result of those runs, not
a guarantee that every dataset or random seed will yield an admissible fit.

## Original Nigerian application

The original DHS results are preserved as historical evidence. DHS participant
records are not bundled with this public software. Reproduction requires the
appropriate data access and the original harmonization and import workflow.
The three open examples allow installation and empirical workflow review
without obtaining those records.

## Sources

- CDC NHANES public files: <https://wwwn.cdc.gov/nchs/nhanes/Search/DataPage.aspx>
- MIMIC-IV demo 2.2: <https://physionet.org/content/mimic-iv-demo/2.2/>
- MIMIC date documentation: <https://mimic.mit.edu/docs/iv/modules/hosp/patients.html>
- PBC sequential data documentation: <https://stat.ethz.ch/R-manual/R-devel/library/survival/html/pbcseq.html>

Raw credentialed MIMIC data are not needed for these examples and must not be
uploaded through online services without a verified arrangement meeting the
applicable data-use agreement.
