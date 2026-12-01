"""Reporting helpers; every contrast uses the full joint covariance."""
import numpy as np
import pandas as pd
from scipy import stats


def contrast(inference, weights, *, level=.95, margin=None):
    """Evaluate a prespecified linear contrast of labeled cells or components.

    ``weights`` maps labels such as ``case_mix:auc`` to coefficients. A positive
    ``margin`` additionally returns a 90% interval and TOST at size 0.05.
    It must be selected on the metric scale before inspecting the estimate.
    """
    if not 0 < level < 1 or not weights:
        raise ValueError("Supply weights and a confidence level in (0,1)")
    tab=inference['table']; cv=inference['covariance']
    missing=set(weights)-set(tab.index)
    if missing: raise KeyError(f"Unknown contrast labels: {sorted(missing)}")
    labels=list(weights); a=np.asarray(list(weights.values()),float)
    if not np.isfinite(a).all(): raise ValueError("Contrast weights must be finite")
    estimate=float(a @ tab.loc[labels,'estimate'].to_numpy())
    variance=float(a @ cv.loc[labels,labels].to_numpy() @ a)
    se=np.sqrt(max(0,variance)) if np.isfinite(variance) else np.nan
    if se <= 1e-14: se=np.nan
    df=inference['df']; q=stats.t.ppf(1-(1-level)/2,df)
    out=dict(estimate=estimate,se=se,lower=estimate-q*se,upper=estimate+q*se,
             p_value=2*stats.t.sf(abs(estimate/se),df),df=df,level=level)
    if margin is not None:
        if not np.isfinite(margin) or margin<=0: raise ValueError("Positive finite margin required")
        q90=stats.t.ppf(.95,df); lower=estimate-q90*se;upper=estimate+q90*se
        p=max(stats.t.sf((estimate+margin)/se,df),stats.t.cdf((estimate-margin)/se,df))
        out.update(margin=margin,equivalence_lower=lower,equivalence_upper=upper,
                   minimum_supported_margin=max(abs(lower),abs(upper)),tost_p=p,
                   equivalent=bool(p<.05) if np.isfinite(p) else None)
    return pd.Series(out)


def sklearn_learner(estimator):
    """Clone and fit a classifier using sample_weight on every callback.

    Requires scikit-learn. Configure the estimator to avoid a second intercept
    when appropriate: perfshift supplies an intercept column. No validity
    guarantee is implied for the chosen learner or its tuning procedure.
    """
    from sklearn.base import clone
    def fit(X,y,weights,newX):
        model=clone(estimator)
        model.fit(X,y,sample_weight=weights)
        positive=np.flatnonzero(np.asarray(model.classes_)==1)
        if len(positive)!=1: raise ValueError("Learner must fit both binary classes")
        return model.predict_proba(newX)[:,positive[0]]
    return fit


def diagnostics(result):
    """Return retained law diagnostics and explicitly defined weight summaries."""
    pair=result.pair
    summaries=[]
    for period in (0,1):
        ix=pair.period==period;w=pair.w[ix]
        summaries.append(dict(period=period,records=int(ix.sum()),
                              clusters=len(np.unique(pair.cluster[ix])),
                              survey_ess=float(w.sum()**2/(w@w))))
    return dict(laws=pd.DataFrame(result.diagnostics['laws']),
                sample_summary=pd.DataFrame(summaries),
                density_odds_range=result.diagnostics['density_odds_range'],
                tilt=result.diagnostics['tilt'],relation=pair.relation)
