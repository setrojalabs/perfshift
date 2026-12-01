# Implemented scope in version 0.2.0

| Capability | R | Python |
|---|---|---|
| Binary hybrid laws and fixed-rule two-factor attribution | Yes | Yes |
| Eight-cell prediction-rule updates | Yes | Yes |
| Ordinary independent and identical-frame linked samples | Yes | Yes |
| Agency-supplied independent replicate schemes | Native survey objects | Supply a justified combined plan |
| Supplied joint replicate weights for dependent samples | Yes | Yes |
| Full nuisance-refitting uncertainty | Jackknife and bootstrap | Bootstrap and supplied plans |
| Whole-PSU folds and complete foldwise metrics | Yes | Yes |
| Weighted learner callbacks | Yes | Yes, plus a scikit-learn clone adapter |
| Optional metric-preserving KL projection and estimated overlap sensitivity | Yes | Yes |
| Conditional covariate-defined domain frontend | Analyst-prepared valid design | Explicit domain argument |
| Continuous finite-moment metrics | Not implemented | Point estimation only |
| Generic user-defined Shapley game | Yes | Yes |
| Equivalence and joint linear contrasts | Equivalence helper / full covariance | Contrast helper with optional TOST |
| Holm and Bonferroni family reporting | Analyst uses returned joint covariance | Included for all returned estimands |

The current release does not implement automatic fitted covariate-block games,
automatic mechanism-feature games, general censoring and competing-risk estimators,
ICI, multiple-imputation pooling, learned-score uncertainty or a general analytic
ML sandwich. The supplement develops conditions and distinctions relevant to
extensions; theoretical discussion is not a claim that each algorithm exists.
No namespace reservation, registry acceptance or external submission is claimed.
