"""Open NHANES benchmark: independent surveys and externally fitted score update.

Endpoint: elevated measured blood pressure (mean SBP >=140 OR DBP >=90),
not a clinical hypertension diagnosis. The target is the complete-case adult
MEC domain. No claim about the population with missing measurements is made.
"""
from pathlib import Path
from urllib.request import urlopen
import argparse, hashlib, json
import numpy as np
import pandas as pd
from perfshift import SurveyPair, decompose, infer, _core

BASE='https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{year}/DataFiles/{file}'
CYCLES={2007:'E',2009:'F',2013:'H',2017:'J'}
FEATURES=['age20','age20_sq','male','bmi5','age_male','age_bmi']


def get_cycle(year, folder):
    letter=CYCLES[year]; files={}; meta=[]
    for component in ['DEMO','BPX','BMX']:
        name=f'{component}_{letter}.xpt'; path=folder/name
        url=BASE.format(year=year,file=name)
        if not path.exists():
            with urlopen(url,timeout=120) as response: content=response.read()
            if not content.startswith(b'HEADER RECORD'): raise ValueError('CDC did not return an XPT file: '+url)
            path.write_bytes(content)
        files[component]=pd.read_sas(path,format='xport')
        meta.append({'name':name,'source':url,'sha256':hashlib.sha256(path.read_bytes()).hexdigest()})
    d=files['DEMO'].merge(files['BPX'],on='SEQN',validate='one_to_one').merge(files['BMX'][['SEQN','BMXBMI']],on='SEQN',validate='one_to_one')
    demo=files['DEMO']
    fullframe=set(map(tuple,demo.loc[demo.WTMEC2YR.gt(0),['SDMVSTRA','SDMVPSU']].drop_duplicates().values))
    d['sbp']=d[[f'BPXSY{j}' for j in (1,2,3)]].mean(axis=1)
    d['dbp']=d[[f'BPXDI{j}' for j in (1,2,3)]].mean(axis=1)
    adults=d.loc[d.RIDAGEYR.ge(20) & d.WTMEC2YR.gt(0)].copy()
    d=adults.dropna(subset=['RIDAGEYR','RIAGENDR','BMXBMI','sbp','dbp','SDMVSTRA','SDMVPSU']).copy()
    domainframe=set(map(tuple,d[['SDMVSTRA','SDMVPSU']].drop_duplicates().values))
    if domainframe != fullframe:
        raise ValueError('An empty-domain PSU must be retained explicitly; do not run a filtered design')
    d['elevated_bp']=(d.sbp.ge(140)|d.dbp.ge(90)).astype(int)
    d['age20']=(d.RIDAGEYR-50)/20; d['age20_sq']=d.age20**2
    d['male']=d.RIAGENDR.eq(1).astype(float);d['bmi5']=(d.BMXBMI-27)/5
    d['age_male']=d.age20*d.male;d['age_bmi']=d.age20*d.bmi5
    d['psu']=d.SDMVPSU.astype(int);d['strata']=d.SDMVSTRA.astype(int)
    summary={'cycle':f'{year}-{year+1}','adult_mec_records':len(adults),'complete_case_records':len(d),
             'elevated_bp_events':int(d.elevated_bp.sum()),'psus':len(domainframe),'strata':int(d.strata.nunique()),
             'retained_weight_fraction':float(d.WTMEC2YR.sum()/adults.WTMEC2YR.sum())}
    return d,summary,meta


def model_matrix(d): return np.column_stack([np.ones(len(d)),d[FEATURES].to_numpy()])


def main():
    p=argparse.ArgumentParser();p.add_argument('--data',required=True,type=Path)
    p.add_argument('--output',required=True,type=Path);p.add_argument('--replicates',type=int,default=499)
    a=p.parse_args();a.data.mkdir(parents=True,exist_ok=True);a.output.mkdir(parents=True,exist_ok=True)
    data={};summaries=[];provenance=[]
    for year in CYCLES:
        d,s,meta=get_cycle(year,a.data);data[year]=d;summaries.append(s);provenance.extend(meta)
    coefficients=[]
    for rule,year in enumerate([2007,2013]):
        d=data[year];X=model_matrix(d)
        beta=_core.regression(X.ravel(),d.elevated_bp.to_numpy(dtype=float),d.WTMEC2YR.to_numpy(),X.shape[1],True)
        coefficients.append(beta)
        for target in [2009,2017]:data[target][f'score{rule}']=_core.predict(model_matrix(data[target]).ravel(),beta,True)
    pair=SurveyPair(data[2009],data[2017],weights='WTMEC2YR',psu='psu',strata='strata')
    result=decompose(pair,'elevated_bp','score0',FEATURES,score1='score1',metrics=['auc','brier','logloss'])
    result.cells.to_csv(a.output/'nhanes_cells.csv');result.components.to_csv(a.output/'nhanes_components.csv')
    uncertainty=infer(result,B=a.replicates,seed=20261130)
    uncertainty['table'].to_csv(a.output/'nhanes_intervals.csv');uncertainty['covariance'].to_csv(a.output/'nhanes_covariance.csv')
    tilted=decompose(pair,'elevated_bp','score0',FEATURES,score1='score1',metrics=['auc','brier','logloss'],overlap_weight=True)
    tilted.components.to_csv(a.output/'nhanes_overlap_sensitivity.csv')
    info={'dataset':'NHANES public-use examination and demographic files','files':provenance,'counts':summaries,
          'baseline_rule_training':'2007-2008','updated_rule_training':'2013-2014','evaluation':['2009-2010','2017-2018'],
          'features':['intercept']+FEATURES,'rule_coefficients':coefficients,'replicates':a.replicates,
          'failure_count':len(uncertainty['failures']),'failures':uncertainty['failures'],'inference_status':uncertainty['status'],
          'target':'Weighted complete-case adult MEC domain, separately normalized in each cycle; not the population with missing measurements.',
          'outcome':'Mean of available first three systolic readings >=140 or diastolic readings >=90; elevated measured BP, not a hypertension diagnosis.',
          'design':'WTMEC2YR weights, SDMVSTRA strata and SDMVPSU PSUs; cycles treated as independent. All full-frame PSUs verified retained.',
          'interpretation':'Descriptive attribution of a concurrent screening rule; not causal or a validated clinical prediction recommendation.',
          'score_uncertainty':'Conditional on independently fitted fixed rules; score-training uncertainty excluded.',
          'overlap_target':'Separate sensitivity using common estimated tilt e(1-e); correct membership model required for its intended target.'}
    (a.output/'nhanes_provenance.json').write_text(json.dumps(info,indent=2),encoding='utf-8')
    print(json.dumps({'counts':summaries,'status':uncertainty['status'],'failed_replicates':len(uncertainty['failures'])}))


if __name__=='__main__':main()
