"""Additional, separately identified three-factor/linked-sample experiment.

This does not add to or relabel the historical 72,000-dataset experiment.
Failures are retained and unconditional interval availability is reported.
"""
from pathlib import Path
import argparse, json, time
import numpy as np
import pandas as pd
from scipy.special import expit, ndtri
from perfshift import SurveyPair, decompose, infer, metric


def truth(grid):
    x=ndtri((np.arange(grid)+.5)/grid)
    cells=[]
    for a in (0,1):
        X=np.tile(x+.35*a,2);Z=np.repeat([0.,1.],grid)
        P=np.repeat([1-(.35+.15*a),.35+.15*a],grid)/grid
        for b in (0,1):
            risk=expit(-.9+.7*X+.8*Z+.2*b)
            for c in (0,1):
                score=expit(-.8+.65*X+.8*Z) if c==0 else expit(-.7+.5*X+1.3*Z)
                cells.append([metric(score,P*risk,P*(1-risk),m) for m in ['auc','brier','logloss']])
    from perfshift import _core
    E=np.array(cells)
    return np.vstack([E[-1]-E[0],np.array([_core.three_factor(E[:,j]) for j in range(3)]).T])


def generate(seed,linked,H=80,size=6):
    rng=np.random.default_rng(seed);frames=[]
    shared=rng.normal(size=H);uniform=rng.uniform(size=H*size)
    for t in (0,1):
        u=shared if linked or t==0 else rng.normal(size=H)
        x=np.sqrt(.4)*np.repeat(u,size)+np.sqrt(.6)*rng.normal(size=H*size)+.35*t
        z=rng.binomial(1,.35+.15*t,H*size)
        event_uniform=uniform if linked else rng.uniform(size=H*size)
        y=(event_uniform<expit(-.9+.7*x+.8*z+.2*t)).astype(int)
        frames.append(pd.DataFrame({'x':x,'z':z,'y':y,'psu':np.repeat(np.arange(H),size),
          'score0':expit(-.8+.65*x+.8*z),'score1':expit(-.7+.5*x+1.3*z)}))
    return frames


def main():
    p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path)
    p.add_argument('--datasets-per-cell',type=int,default=125);p.add_argument('--replicates',type=int,default=199)
    a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    reference=truth(100000);coarse=truth(50000);quad_error=float(np.max(np.abs(reference-coarse)))
    if quad_error>1e-4:raise ValueError('Reference integration insufficiently resolved')
    pd.DataFrame(reference,index=['delta','case_mix','outcome','prediction_rule'],columns=['auc','brier','logloss']).to_csv(a.output/'population_truth.csv')
    rows=[];failures=[];start=time.time();specs={'both':(['x','z'],['x','z']), 'risk_only':(['x','z'],['x']),
                                              'ratio_only':(['z'],['x','z']), 'neither':(['z'],['x'])}
    for linked in (False,True):
        for si,(name,(risk,ratio)) in enumerate(specs.items()):
            for j in range(a.datasets_per_cell):
                seed=20261130+100000*int(linked)+1000*si+j
                pair=SurveyPair(*generate(seed,linked),psu='psu',relation='linked' if linked else 'independent')
                base={'linked':linked,'specification':name,'dataset':j,'seed':seed}
                try:
                    d=decompose(pair,'y','score0',risk,ratio_covariates=ratio,score1='score1',metrics=['auc','brier','logloss'])
                    out=infer(d,B=a.replicates,seed=seed+300000)
                    for i,term in enumerate(['delta','case_mix','outcome','prediction_rule']):
                        for k,m in enumerate(['auc','brier','logloss']):
                            z=out['table'].loc[f'{term}:{m}'];target=reference[i,k]
                            rows.append({**base,'term':term,'metric':m,'truth':target,'estimate':z.estimate,'se':z.se,
                              'covered':float(z.lower<=target<=z.upper) if np.isfinite(z.se) else np.nan,
                              'available':bool(np.isfinite(z.se)),'failed_replicates':len(out['failures'])})
                    failures.extend({**base,**f} for f in out['failures'])
                except (ValueError,RuntimeError) as exc:
                    failures.append({**base,'replicate':0,'message':str(exc)})
                    for i,term in enumerate(['delta','case_mix','outcome','prediction_rule']):
                        for k,m in enumerate(['auc','brier','logloss']):
                            rows.append({**base,'term':term,'metric':m,'truth':reference[i,k],'estimate':np.nan,'se':np.nan,
                                         'covered':np.nan,'available':False,'failed_replicates':np.nan})
            pd.DataFrame(rows).to_csv(a.output/'replication_results.csv',index=False)
            pd.DataFrame(failures).to_csv(a.output/'failures.csv',index=False)
            print(json.dumps({'completed_datasets':len(rows)//12,'elapsed_seconds':round(time.time()-start,1)}),flush=True)
    table=pd.DataFrame(rows);table['error']=table.estimate-table.truth;table['squared_error']=table.error**2
    summary=table.groupby(['linked','specification','term','metric']).agg(datasets=('dataset','size'),point_fits=('estimate','count'),
      bias=('error','mean'),mse=('squared_error','mean'),empirical_sd=('estimate','std'),mean_se=('se','mean'),
      interval_availability=('available','mean'),conditional_coverage=('covered','mean')).reset_index()
    summary['rmse']=np.sqrt(summary.mse)
    summary['unconditional_coverage']=summary.conditional_coverage*summary.interval_availability
    summary['coverage_mcse']=np.sqrt(summary.conditional_coverage*(1-summary.conditional_coverage)/(summary.datasets*summary.interval_availability))
    summary.to_csv(a.output/'simulation_summary.csv',index=False)
    (a.output/'simulation_metadata.json').write_text(json.dumps({'datasets':8*a.datasets_per_cell,'replicates_per_dataset':a.replicates,
        'clusters_per_period':80,'records_per_cluster':6,'reference_grid':100000,'reference_grid_difference':quad_error,
        'elapsed_seconds':time.time()-start,'failure_records':len(failures),'engine':'perfshift native Python/C++17 0.2.0',
        'scope':'Three-factor fixed-rule update, parametric nuisance misspecification and independent/shared clusters. Not a validation of every planned learner or survival metric.'},indent=2),encoding='utf-8')


if __name__=='__main__':main()
