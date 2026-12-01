---
title: 'perfshift: Doubly robust decomposition and joint inference for prediction performance under distribution and design shift'
tags:
  - R
  - Python
  - C++
  - complex surveys
  - longitudinal data
  - prediction performance
authors:
  - name: Sunday A. Adetunji
    orcid: 0000-0001-9321-9957
    corresponding: true
    affiliation: '1, 3'
  - name: Oluwatimileyin C. Adetunji
    orcid: 0009-0003-4779-9286
    affiliation: '2, 3'
affiliations:
  - name: Department of Biostatistics, SNPH, College of Health, Oregon State University, OR, USA
    index: 1
  - name: Department of Economics, Faculty of Social Sciences, Bowen University, Iwo, Nigeria
    index: 2
  - name: SetrojaLab
    index: 3
date: 30 November 2026
bibliography: paper.bib
---

# Summary

Prediction models can perform differently across populations or over time.
An observed difference may reflect changing patient or population composition,
a changing relationship between predictors and outcomes, a model update, or
sampling variation. `perfshift` estimates separate contributions and their
joint uncertainty. It serves researchers working with probability surveys,
independent cohorts and linked follow-up samples. Native R and Python interfaces
share a C++17 numerical core; Python users do not need an R session. The package
retains intermediate estimates and diagnostic information so that attribution
can be inspected rather than reduced to a single headline percentage.

# Statement of need

A difference in prediction performance does not identify its source. Nonlinear
measures, including area under the receiver operating characteristic curve
(AUC), depend on the full evaluation distribution. Population shifts and model
updates can offset one another. In addition, observations sampled within the same primary sampling unit (PSU), or repeatedly from the same participant,
cannot generally be treated as independent for inference.

The package implements the companion hybrid-population method [@methods2026].
Four population laws combine each sample's covariate distribution with either
conditional outcome mechanism. Augmented case and control measures estimate
these laws, and the complete performance metric is evaluated on each one.
Shapley averages over replacement orders give additive contributions
[@shorrocks2013]. Two independently trained fixed prediction rules extend the
calculation to eight cells and distinguish changes due to the prediction rule.
Under overlap and the metric's regularity conditions, either a correct risk
model or a correct density-ratio model gives consistent hybrid metrics.
This does not protect against simultaneous misspecification, incorrect sampling
declarations, or unaccounted outcome-measurement changes. The contributions are
descriptive standardizations; they are not causal effects of time or an
intervention.

# State of the field

`survey` provides sampling-design and replication infrastructure in R
[@lumley2004]. `svyROC` estimates survey-weighted ROC curves and AUCs
[@iparragirre2024], and `pROC` provides ROC analysis for common clinical
applications [@robin2011]. Prediction-performance transport methods address
evaluation in a different target population [@li2023; @morrison2024]. These
are complementary contributions rather than interchangeable estimators.

The distinct software task is coordinated estimation of several hybrid laws,
all requested metrics and their attribution contrasts under a common
replication scheme. A replicate must refit nuisance models, rebuild each law
and recompute every contrast together. Single-population metric functions do
not by themselves supply that contract. `perfshift` therefore reuses established
survey design conventions while providing a separate law-construction and
metric engine. A shared numerical implementation also allows researchers to
check R and Python results at identical inputs, without maintaining two
independent versions of the core formulas.

# Software design

The architecture separates design declaration, nuisance fitting, law
construction, metric evaluation, replication and reporting. Rcpp and pybind11
expose the same C++17 kernels for grouped-rank AUC and its gradients, calibration
feasibility and solution, weighted regressions, Shapley contrasts, cluster
covariance, deterministic bootstrap multipliers and nonnegative projection.
The AUC calculation handles ties exactly and takes $O(n\log n)$ time.
The frontends retain their native data structures: R accepts `survey` designs
and Python accepts data frames with explicit weights and dependence identifiers.
Omitted weights declare a unit-weight cohort; they do not declare independence
among repeated records.

Independent survey replicate schemes retain their variance scaling and
centering conventions. Linked ordinary samples require a common observed PSU
frame and strata, with common cluster folds and multipliers. Partially
overlapping designs require valid supplied joint replicate weights and explicit
variance metadata. Matching identifiers or replicate column numbers alone is
not treated as proof of a joint design. Nuisances are refitted within every
replicate, and failures are retained. The default reporting rule withholds
intervals when a required replicate fails, rather than conditioning silently
on successful fits.

Weighted logistic nuisance models provide a transparent default. Custom
weighted learner callbacks can replace them and are called afresh in each
training fold and replicate. The software does not turn an arbitrary callback
into a valid asymptotic procedure: the required learning rates and replication
conditions remain substantive assumptions. A foldwise option evaluates complete
metrics within held-out PSU folds, including within-fold rank pairs.

Binary metrics include discrimination, loss, calibration, prevalence and
threshold-specific benefit. The Python interface additionally evaluates a
declared finite vector of augmented continuous-outcome moments; this does not
assert a general conditional outcome distribution. Signed augmented masses
can make particular metrics inadmissible. An optional KL projection matches
the complete requested case-moment basis while preserving the covariate
marginal. A certified feasible projection preserves those metrics, but cannot
repair an incompatible moment while retaining it exactly. Failure is exposed,
not replaced with an unconverged iterate. Estimated overlap tilting is reported
as a changed-target sensitivity analysis with an additional membership-model
condition.

# Research impact statement

The research workflow includes four applications. The original Nigerian DHS
analysis evaluates neonatal prediction in repeated complex surveys; its
participant records are not distributed with the software. Three additional
public-data examples allow reviewers to reproduce the empirical workflows
without obtaining credentialed MIMIC data or DHS records.

The NHANES example evaluates 5,729 and 4,932 complete-case adults in 2009–2010
and 2017–2018, using scores trained in separate survey cycles. It checks
survey weights and masked variance units and demonstrates prediction-rule
updates [@nhanespublic]. The openly licensed MIMIC-IV demo example uses 130 admissions from
98 patients and clusters inference by patient [@mimicdemo2023]. It is a small
workflow demonstration, not a clinical validation study. The public PBC example
uses 250 paired participants at baseline and approximately one year, retaining
cross-period dependence [@therneau2000]. Its target conditions on observed
follow-up and does not correct informative attrition. The executed bootstrap
runs contained no failed replicates: 499 for NHANES, 199 for MIMIC demo and 499
for PBC.

Verification includes pair-enumerated tied-score AUC, numerical gradients,
exact two- and three-factor additivity, null-rule invariance, projection
constraints, failure behavior and identical-wave covariance. At identical
numerical inputs, the tested R and Python three-factor estimates differed by
less than $10^{-10}$. Reproduction scripts record dataset provenance, seeds,
model specifications and failures. A further experiment completed 1,000 datasets
and 199,000 fully refitted variance replicates without failures; both-correct
AUC component coverage ranged from 92.8% to 96.8% (maximum Monte Carlo standard
error 2.31 percentage points). These materials support independent review; external adoption, registry acceptance and uniformly nominal
coverage are not asserted.

# AI usage disclosure

OpenAI Codex assisted with implementation, mathematical drafting, tests,
documentation and manuscript preparation. Verification used explicit algebraic
identities, numerical counterchecks, R/Python comparisons and executable
reproduction scripts. The authors remain responsible for reviewing the
statistical arguments, code, data-use conditions and final manuscript before
submission. AI assistance is not treated as independent mathematical peer review.

# Acknowledgements

This work was supported by SetrojaLab. No specific external grant funding was received. We acknowledge the maintainers and contributors of the R and Python
dependencies and the public data resources used for reproducibility.

# References
