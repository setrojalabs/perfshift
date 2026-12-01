# Copyright (C) 2026 Sunday A. Adetunji and Oluwatimileyin C. Adetunji
# SPDX-License-Identifier: GPL-3.0-only
"""Native Python interface. No R process or rpy2 installation is required."""
from dataclasses import dataclass, field
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import linprog
from . import _core


def _array(x):
    z = np.asarray(x, dtype=float)
    if not np.all(np.isfinite(z)):
        raise ValueError("Non-finite numerical input; resolve missingness explicitly")
    return z


def _matrix(data, columns):
    if len(set(columns)) != len(columns):
        raise ValueError("Duplicate model columns")
    return np.column_stack([np.ones(len(data)), _array(data[list(columns)])])


def _predict(X, y, w, newX, logistic=True):
    b = _core.regression(X.ravel().tolist(), y.tolist(), w.tolist(), X.shape[1], logistic)
    return np.array(_core.predict(newX.ravel().tolist(), b, logistic))


def _ids(values):
    return pd.factorize(pd.Series(values, dtype=object), sort=True)[0].astype(int)


@dataclass
class SurveyPair:
    """Two weighted samples and their first-stage dependence structure.

    ``weights=None`` assigns unit weights. ``psu=None`` declares independent
    rows, which is inappropriate for repeated records on the same person.
    ``relation='linked'`` requires the same observed PSU/stratum frame in both
    periods. Partial overlap instead requires a justified joint replicate plan
    supplied to :func:`infer`; merely matching some identifiers is insufficient.
    For joint replicates, ``psu`` must be a globally unique dependence-unit key
    across strata and periods, so one unit cannot enter different training folds.
    Covariates must already have a common, finite numeric encoding.
    """
    wave0: pd.DataFrame
    wave1: pd.DataFrame
    weights: str | None = None
    psu: str | None = None
    strata: str | None = None
    relation: str = "independent"
    _frames: list = field(init=False, repr=False)

    def __post_init__(self):
        if self.relation not in ("independent", "linked", "joint_replicates"):
            raise ValueError("relation must be independent, linked or joint_replicates")
        if self.relation != "independent" and self.psu is None:
            raise ValueError("Dependent designs require explicit PSU identifiers")
        # Polars is optional: its record conversion avoids a pyarrow dependency.
        self.wave0, self.wave1 = [f.copy() if isinstance(f, pd.DataFrame)
                                 else pd.DataFrame(f.to_dicts())
                                 for f in (self.wave0, self.wave1)]
        self.data = pd.concat([self.wave0, self.wave1], ignore_index=True)
        self.n = (len(self.wave0), len(self.wave1))
        if min(self.n) < 2:
            raise ValueError("Each sample must contain at least two observations")
        self.period = np.repeat([0, 1], self.n)
        self.w = np.ones(sum(self.n)) if self.weights is None else _array(self.data[self.weights])
        if np.any(self.w <= 0):
            raise ValueError("Full-sample weights must be positive")
        frames = []
        for t, frame in enumerate((self.wave0, self.wave1)):
            s = np.repeat("one", len(frame)) if self.strata is None else frame[self.strata].astype(str).values
            c = np.arange(len(frame)).astype(str) if self.psu is None else frame[self.psu].astype(str).values
            if ((self.strata and frame[self.strata].isna().any()) or
                    (self.psu and frame[self.psu].isna().any())):
                raise ValueError("Missing design identifiers")
            prefix = str(t) if self.relation == "independent" else "joint"
            frames.append([(prefix, "global" if self.relation == "joint_replicates" else a, b)
                           for a, b in zip(s, c)])
        if self.relation == "linked" and set(frames[0]) != set(frames[1]):
            raise ValueError("Linked inference requires identical observed PSU frames; supply valid joint replicates for partial overlap")
        self._frames = frames
        keys = frames[0] + frames[1]
        self.cluster = _ids(keys)
        self.stratum = _ids([k[:2] for k in keys])

    def folds(self, k, seed):
        if not isinstance(k, int) or k < 1:
            raise ValueError("folds must be a positive integer")
        if k == 1:
            return np.zeros(len(self.data), dtype=int)
        result = np.zeros(len(self.data), dtype=int)
        periods = [None] if self.relation != "independent" else [0, 1]
        for t in periods:
            selected = np.ones(len(result), bool) if t is None else self.period == t
            unique = np.unique(self.cluster[selected])
            if len(unique) < 2 * k:
                raise ValueError("At least twice as many PSUs as folds are required per sample")
            u = np.array(_core.uniform(int(seed), 0 if t is None else t, len(unique)))
            assign = dict(zip(unique[np.argsort(u, kind="stable")], np.arange(len(unique)) % k))
            result[selected] = [assign[v] for v in self.cluster[selected]]
        if any(not np.any((result == j) & (self.period == t)) for j in range(k) for t in (0, 1)):
            raise ValueError("A fold contains no observations in one sample")
        return result


def _nuisance(pair, outcome, covariates, ratio_covariates, folds, w, risk_learner=None, ratio_learner=None):
    data = pair.data
    X, Z = _matrix(data, covariates), _matrix(data, ratio_covariates)
    y = _array(data[outcome]); n = len(data)
    if not np.isin(y, [0, 1]).all():
        raise ValueError("Binary decomposition requires outcomes in {0,1}")
    m, e = np.empty((2, n)), np.empty(n)
    k = len(np.unique(folds))
    for f in np.unique(folds):
        test = folds == f
        training = np.ones(n, bool) if k == 1 else ~test
        tw = w * training
        for b in (0, 1):
            ix = training & (pair.period == b)
            if tw[ix].sum() <= 0:
                raise ValueError("Empty nuisance training sample")
            tw[ix] /= tw[ix].sum()
            fit_risk = _predict if risk_learner is None else risk_learner
            predicted = _array(fit_risk(X[ix], y[ix], tw[ix], X[test]))
            if predicted.shape != (int(test.sum()),):
                raise ValueError("Risk learner must return one probability per prediction row")
            m[b, test] = predicted
        fit_ratio = _predict if ratio_learner is None else ratio_learner
        predicted = _array(fit_ratio(Z[training], pair.period[training].astype(float), tw[training], Z[test]))
        if predicted.shape != (int(test.sum()),):
            raise ValueError("Ratio learner must return one probability per prediction row")
        e[test] = predicted
    if np.any((m < 0) | (m > 1)):
        raise ValueError("Risk learner predictions must lie in [0,1]")
    if np.any((e <= 0) | (e >= 1)):
        raise ValueError("Non-finite density odds; diagnose overlap or model separation")
    return y, m, e


def metric(score, cases, controls, name="auc"):
    """Evaluate a declared binary metric; invalid signed laws raise errors.

    PR-AUC is stepwise average precision. ``partial_auc:0.1`` is unstandardized
    ROC area up to FPR=0.1. Threshold metrics use names such as ``nb:0.2``.
    """
    p, a, b = map(_array, (score, cases, controls))
    if p.ndim != 1 or p.shape != a.shape or p.shape != b.shape:
        raise ValueError("Metric vectors must have matching lengths")
    if np.any((p <= 0) | (p >= 1)) or a.sum() <= 0 or b.sum() <= 0:
        raise ValueError("Scores must lie in (0,1) and both class masses must be positive")
    total = (a + b).sum(); a, b = a / total, b / total
    mu = a.sum(); P = a + b
    if name == "auc": return float(_core.auc(p.tolist(), a.tolist(), b.tolist())[0])
    if name == "prevalence": return float(mu)
    if name == "brier": return float(a @ (1-p)**2 + b @ p**2)
    if name == "scaled_brier": return 1 - metric(p, a, b, "brier") / (mu * (1-mu))
    if name == "logloss": return float(-a @ np.log(p) - b @ np.log1p(-p))
    if name == "oe": return float(mu / (P @ p))
    if name in ("citl", "cal_intercept", "cal_slope"):
        z = _core.calibration(p.tolist(), a.tolist(), b.tolist(), name == "citl")
        return float(z[name == "cal_slope"])
    if name == "pr_auc": return float(_core.pr_auc(p.tolist(), a.tolist(), b.tolist()))
    if name.startswith("partial_auc:"):
        return float(_core.partial_auc(p.tolist(), a.tolist(), b.tolist(), float(name.split(":")[1])))
    kind, sep, value = name.partition(":")
    if sep and kind in ("nb", "tpr", "fpr", "ppv"):
        t = float(value)
        if not 0 < t < 1: raise ValueError("Threshold must lie in (0,1)")
        tp, fp = a[p >= t].sum(), b[p >= t].sum()
        if kind == "nb": return float(tp - t / (1-t) * fp)
        if kind == "tpr": return float(tp / mu)
        if kind == "fpr": return float(fp / (1-mu))
        if tp + fp <= 0: raise ValueError("No positive predicted mass for PPV")
        return float(tp / (tp + fp))
    raise ValueError("Unknown metric: " + name)


def _basis(scores, mass, metrics):
    basis = [np.ones(len(mass))]
    for p in scores:
        if "auc" in metrics:
            order = np.argsort(p, kind="stable"); vals, inverse = np.unique(p, return_inverse=True)
            grouped = np.bincount(inverse, weights=mass, minlength=len(vals))
            basis.append((np.cumsum(grouped) - grouped / 2)[inverse])
        if set(metrics) & {"brier", "scaled_brier"}: basis.append(p)
        if set(metrics) & {"logloss", "cal_intercept", "cal_slope"}: basis.append(np.log(p/(1-p)))
        for name in metrics:
            if name.split(":")[0] in ("nb", "tpr", "fpr", "ppv"):
                basis.append((p >= float(name.split(":")[1])).astype(float))
        if "pr_auc" in metrics or any(v.startswith("partial_auc:") for v in metrics):
            basis.extend((p == v).astype(float) for v in np.unique(p)[:-1])
    return np.column_stack(basis)


def project_measure(mass, baseline, cases, basis, tolerance=1e-9):
    """KL projection with an explicit feasibility check; never silently repairs moments.

    The target-support mass may be zero on donor-only records. All requested
    moments must be matched, including those contributed by these records.
    A failed or boundary-only solve returns a diagnostic and no usable law.
    """
    p, q, a, phi = map(_array, (mass, baseline, cases, basis))
    if p.shape != q.shape or p.shape != a.shape or phi.shape[0] != len(p):
        raise ValueError("Projection dimensions differ")
    target = a @ phi
    # HiGHS first checks the closed moment polytope, including dependent columns.
    check = linprog(np.zeros(len(p)), A_eq=phi.T, b_eq=target,
                    bounds=list(zip(np.zeros(len(p)), p)), method="highs")
    if not check.success:
        return {"converged": False, "status": "infeasible_moments" if check.status == 2 else "feasibility_unresolved",
                "solver_message": check.message, "cases": None, "controls": None}
    out = dict(_core.project(p.tolist(), q.tolist(), phi.ravel().tolist(), target.tolist(), 200, tolerance))
    if not out["converged"]:
        out["cases"] = out["controls"] = None
    return out


def shapley(game):
    """Exact Shapley values for a user-defined game in integer bit-mask order."""
    return np.array(_core.shapley(_array(game).tolist()))


@dataclass
class Decomposition:
    cells: pd.DataFrame
    components: pd.DataFrame
    diagnostics: dict
    pair: SurveyPair = field(repr=False)
    settings: dict = field(repr=False)
    folds: np.ndarray = field(repr=False)
    laws: dict = field(repr=False)

    def vector(self):
        return np.r_[self.cells.to_numpy().ravel(), self.components.to_numpy().ravel()]

    def labels(self):
        return [f"{a}:{b}" for frame in (self.cells, self.components) for a in frame.index for b in frame.columns]


def decompose(pair, outcome, score, covariates=(), *, score1=None,
              ratio_covariates=None, metrics=("auc", "brier"), folds=1, seed=1,
              overlap_weight=False, project_nonnegative=False, foldwise=False,
              risk_learner=None, ratio_learner=None, domain=None,
              _weights=None, _fold_assignment=None):
    """Fit four hybrid laws and two- or three-factor attribution.

    ``score1`` names an updated fixed rule evaluated in BOTH samples. Numeric
    covariates are used by unpenalized weighted logistic nuisance models.
    ``overlap_weight=True`` uses the common tilt e(V)(1-e(V)); its estimand
    depends on the fitted membership model. It is not a model-free cure for
    positivity violations. ``foldwise=True`` averages complete held-out-fold
    metrics, retaining only within-fold rank pairs, for the foldwise CLT.
    Custom learners are callables ``(X, y, weights, newX) -> probabilities``;
    X includes an intercept. Each call must fit afresh using the supplied
    weights. Replicate refitting does not automatically prove validity for
    every learner. ``domain`` names a binary indicator determined by V; its
    conditional laws retain the entire original PSU frame for uncertainty.
    """
    if not isinstance(pair, SurveyPair): raise TypeError("Use SurveyPair first")
    metrics = tuple(metrics)
    if not metrics or len(set(metrics)) != len(metrics): raise ValueError("Metrics must be distinct")
    ratio_covariates = tuple(covariates) if ratio_covariates is None else tuple(ratio_covariates)
    w = pair.w.copy() if _weights is None else _array(_weights)
    if w.shape != pair.w.shape or np.any(w < 0): raise ValueError("Invalid replicate weights")
    assignment = pair.folds(folds, seed) if _fold_assignment is None else _fold_assignment
    y, m, e = _nuisance(pair, outcome, covariates, ratio_covariates, assignment, w, risk_learner, ratio_learner)
    scores = [_array(pair.data[score])]
    if score1 is not None: scores.append(_array(pair.data[score1]))
    if any(np.any((p <= 0) | (p >= 1)) for p in scores): raise ValueError("Fixed scores must lie in (0,1)")
    omega = e * (1-e) if overlap_weight else np.ones(len(e))
    if domain is not None:
        if domain == outcome: raise ValueError("A domain must be defined by covariates, not the outcome")
        indicator = _array(pair.data[domain])
        if not np.isin(indicator, [0,1]).all(): raise ValueError("Domain indicator must be binary")
        omega *= indicator
    groups = np.unique(assignment) if foldwise else [None]
    all_cells, diagnostics, laws = [], [], {}
    for group in groups:
        keep = np.ones(len(w), bool) if group is None else assignment == group
        norm = []
        for a in (0, 1):
            wa = w * keep * (pair.period == a)
            if wa.sum() <= 0: raise ValueError("Empty evaluation fold")
            norm.append(wa / wa.sum())
        E = []
        for a in (0, 1):
            for b in (0, 1):
                z = norm[a] @ omega
                if z <= 0: raise ValueError("No positive target mass in the declared domain/tilt")
                P = norm[a] * omega / z
                A = P * y if a == b else P * m[b] + norm[b] * omega / z * (e/(1-e) if a == 1 else (1-e)/e) * (y-m[b])
                B = P-A
                diagnostic = {"fold": group, "cell": f"{a}{b}", "negative_mass": float(-np.minimum(A, 0).sum()-np.minimum(B, 0).sum()),
                              "case_mass": float(A.sum()), "projection": "not_requested"}
                if project_nonnegative:
                    projected = project_measure(P, m[b], A, _basis(scores, P, metrics))
                    diagnostic["projection"] = projected["status"]
                    if not projected["converged"]:
                        raise ValueError(f"Projection failed in cell {a}{b}: {projected['status']}; unprojected estimates remain the benchmark")
                    A, B = np.asarray(projected["cases"]), np.asarray(projected["controls"])
                for rule,p in enumerate(scores):
                    values = [metric(p, A, B, name) for name in metrics]
                    E.append(values)
                    diagnostic[f"rule{rule}_range_violations"] = [name for name,v in zip(metrics,values)
                        if ((name in ("auc","brier","pr_auc","prevalence") or name.split(':')[0] in ('tpr','fpr','ppv')) and not 0 <= v <= 1)
                        or (name == 'logloss' and v < 0)]
                laws[(group, a, b)] = {"cases": A, "controls": B, "mass": P}
                diagnostics.append(diagnostic)
        all_cells.append(E)
    E = np.mean(all_cells, axis=0)
    if score1 is None:
        index = ["00", "01", "10", "11"]
        C = np.array([_core.contrasts(E[:, j].tolist()) for j in range(len(metrics))]).T
        rows = ["delta", "case_mix", "outcome", "interaction", "case_mix_minus_outcome"]
    else:
        index = [f"{a}{b}{c}" for a in (0, 1) for b in (0, 1) for c in (0, 1)]
        C = np.vstack([E[-1]-E[0], np.array([_core.three_factor(E[:, j].tolist()) for j in range(len(metrics))]).T])
        rows = ["delta", "case_mix", "outcome", "prediction_rule"]
    settings = dict(outcome=outcome, score=score, covariates=tuple(covariates), score1=score1,
                    ratio_covariates=ratio_covariates, metrics=metrics, folds=folds, seed=seed,
                    overlap_weight=overlap_weight, project_nonnegative=project_nonnegative, foldwise=foldwise)
    settings.update(risk_learner=risk_learner, ratio_learner=ratio_learner, domain=domain)
    return Decomposition(pd.DataFrame(E, index=index, columns=metrics), pd.DataFrame(C, index=rows, columns=metrics),
                         {"laws": diagnostics, "tilt": "estimated_e(1-e)" if overlap_weight else "none",
                          "density_odds_range": [float((e/(1-e)).min()), float((e/(1-e)).max())]},
                         pair, settings, assignment, laws)


def infer(result, *, B=499, seed=2, level=.95, replicate_weights=None,
          scale=None, rscales=None, mse=False, degrees_of_freedom=None):
    """Refit all nuisance models with joint cluster or supplied replicate weights.

    Supplied weights have shape (n_records, B) and must constitute a valid joint
    replicate plan; ``scale``, ``rscales`` and degrees of freedom are mandatory.
    Independent samples use distinct stratum labels. Failed replicates are
    retained and withhold all confidence intervals. Pointwise t intervals,
    Holm adjusted p-values and Bonferroni simultaneous intervals are returned.
    """
    if not 0 < level < 1: raise ValueError("Invalid confidence level")
    pair = result.pair
    if replicate_weights is None:
        if pair.relation == "joint_replicates": raise ValueError("Supply the justified joint replicate plan")
        if not isinstance(B, int) or B < 2: raise ValueError("B must be an integer >=2")
        W = np.column_stack([pair.w * _core.bootstrap(pair.stratum.tolist(), pair.cluster.tolist(), int(seed), b) for b in range(B)])
        rs = np.ones(B); factor = 1/(B-1); centered_at_full = False
        frame = pd.DataFrame({"s": pair.stratum, "c": pair.cluster}).drop_duplicates()
        dfs = frame.groupby("s").size()-1
        df = int(dfs.sum()) if pair.relation != "independent" else int(min(dfs[dfs.index.isin(np.unique(pair.stratum[pair.period == t]))].sum() for t in (0, 1)))
    else:
        W = _array(replicate_weights)
        if W.ndim != 2 or W.shape[0] != len(pair.w) or np.any(W < 0): raise ValueError("Invalid replicate matrix")
        B = W.shape[1]
        if scale is None or rscales is None or degrees_of_freedom is None: raise ValueError("Supplied plans require scale, rscales and degrees_of_freedom")
        rs, factor, df, centered_at_full = _array(rscales), float(scale), int(degrees_of_freedom), mse
        if len(rs) != B or B < 2 or factor <= 0 or np.any(rs < 0): raise ValueError("Invalid replicate variance metadata")
    if df <= 0: raise ValueError("Nonpositive design degrees of freedom")
    full = result.vector(); rr = np.full((B, len(full)), np.nan); failures = []
    for b in range(B):
        try:
            rr[b] = decompose(pair, **result.settings, _weights=W[:, b], _fold_assignment=result.folds).vector()
        except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            failures.append({"replicate": b+1, "message": str(exc)})
    cv = np.full((len(full), len(full)), np.nan)
    if not failures:
        centered = rr - (full if centered_at_full else rr.mean(axis=0))
        cv = factor * (centered.T * rs) @ centered
    se = np.sqrt(np.maximum(0, np.diag(cv)))
    testable = np.isfinite(se) & (se > 1e-14)
    se[~testable] = np.nan
    critical = stats.t.ppf(1-(1-level)/2, df)
    pval = 2*stats.t.sf(np.abs(full/se), df)
    adjusted = np.full(len(full), np.nan)
    ix = np.flatnonzero(testable); order = ix[np.argsort(pval[ix])]
    adjusted[order] = np.minimum(1, np.maximum.accumulate((len(order)-np.arange(len(order)))*pval[order]))
    simultaneous = stats.t.ppf(1-(1-level)/(2*max(1, len(ix))), df)
    table = pd.DataFrame({"estimate": full, "se": se, "lower": full-critical*se, "upper": full+critical*se,
                          "p_value": pval, "holm_p": adjusted, "simultaneous_lower": full-simultaneous*se,
                          "simultaneous_upper": full+simultaneous*se}, index=result.labels())
    return {"table": table, "covariance": pd.DataFrame(cv, index=result.labels(), columns=result.labels()),
            "replicates": rr, "failures": failures, "df": df, "level": level,
            "multiplicity_family": result.labels(), "status": "failed_replicates" if failures else "complete"}


def continuous_moments(pair, outcome, score, covariates=(), *, ratio_covariates=None):
    """DR finite-moment continuous-outcome metrics with linear nuisance fits.

    Separate conditional expectations are fitted for Y, Y^2, squared error,
    absolute error and score*Y. Correctness of E[Y|V] alone does not establish
    correctness of the other regressions. This function returns point estimates;
    it does not assert a general conditional distribution or censoring model.
    """
    data = pair.data; X = _matrix(data, covariates)
    Z = _matrix(data, covariates if ratio_covariates is None else ratio_covariates)
    y, p = _array(data[outcome]), _array(data[score])
    weights = [pair.w * (pair.period == t) for t in (0, 1)]
    weights = [v/v.sum() for v in weights]
    e = _predict(Z, pair.period.astype(float), weights[0]+weights[1], Z)
    if np.any((e <= 0) | (e >= 1)): raise ValueError("Non-finite density ratio")
    H = np.column_stack([y, y*y, (y-p)**2, np.abs(y-p), p*y])
    models = []
    for b in (0, 1):
        ix = pair.period == b
        models.append(np.column_stack([_predict(X[ix], H[ix, j], weights[b][ix], X, False) for j in range(H.shape[1])]))
    rows = []
    for a in (0, 1):
        for b in (0, 1):
            moments = weights[a] @ H if a == b else weights[a] @ models[b] + (weights[b]*(e/(1-e) if a == 1 else (1-e)/e)) @ (H-models[b])
            ey, ey2, mse_, mae, epy = moments
            vp = weights[a] @ p**2 - (weights[a] @ p)**2
            vy = ey2-ey**2
            if mse_ < 0 or mae < 0 or vy <= 0 or vp <= 0: raise ValueError("Inadmissible augmented continuous moments")
            slope = (epy-(weights[a] @ p)*ey)/vp
            rows.append([mse_, np.sqrt(mse_), mae, 1-mse_/vy, ey-slope*(weights[a] @ p), slope])
    cells = pd.DataFrame(rows, index=["00", "01", "10", "11"], columns=["mse", "rmse", "mae", "r_squared", "cal_intercept", "cal_slope"])
    contrasts = np.array([_core.contrasts(cells[c].tolist()) for c in cells]).T
    return {"cells": cells, "components": pd.DataFrame(contrasts, index=["delta", "case_mix", "outcome", "interaction", "case_mix_minus_outcome"], columns=cells.columns)}
