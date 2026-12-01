"""Reproducible public MIMIC-IV demo vignette; no credentialed data required.

Only the openly licensed demo is downloaded. Raw tables stay in a separate data
directory and never enter the software distribution. The script writes aggregate
outputs and a provenance record, not patient-level data or identifiers.

Full MIMIC users should adapt and run the analysis within their authorised
environment under the applicable DUA. Do not expose restricted records through
online assistants or tool output without a verified compliant arrangement.
"""
from pathlib import Path
import argparse
import hashlib
import json
from urllib.request import urlopen
import numpy as np
import pandas as pd
from perfshift import SurveyPair, decompose, infer

BASE = 'https://physionet.org/files/mimic-iv-demo/2.2/'
FILES = ['hosp/patients.csv.gz', 'hosp/admissions.csv.gz', 'LICENSE.txt', 'SHA256SUMS.txt']


def fetch(folder):
    hashes = {}
    for name in FILES:
        path = folder/name; path.parent.mkdir(parents=True, exist_ok=True)
        if not path.exists():
            with urlopen(BASE+name, timeout=90) as r:
                content = r.read()
            path.write_bytes(content)
        hashes[name] = hashlib.sha256(path.read_bytes()).hexdigest()
    expected = {}
    for row in (folder/'SHA256SUMS.txt').read_text().splitlines():
        value, name = row.split(maxsplit=1)
        expected[name.lstrip('*').removeprefix('./')] = value
    for name in FILES[:2]:
        if hashes[name] != expected.get(name): raise ValueError('Official checksum mismatch: '+name)
    return hashes


def prepare(folder):
    patients = pd.read_csv(folder/'hosp/patients.csv.gz')
    adm = pd.read_csv(folder/'hosp/admissions.csv.gz', parse_dates=['admittime', 'dischtime'])
    d = adm.merge(patients, on='subject_id', how='inner', validate='many_to_one')
    # The true anchor year is known only to lie in anchor_year_group. Restrict
    # to admissions in that shifted anchor year so the calendar-era grouping is
    # justified; shifted calendar years cannot be compared between patients.
    d = d.loc[d.admittime.dt.year.eq(d.anchor_year)].copy()
    d['los'] = (d.dischtime-d.admittime).dt.total_seconds()/86400
    d = d.loc[d.anchor_age.ge(18) & d.los.ge(0) & d.gender.isin(['M','F'])].copy()
    groups = d.anchor_year_group.str.extract(r'(\d{4})\s*-\s*(\d{4})').astype(int)
    eligible = groups[1].le(2013) | groups[0].ge(2014)
    d = d.loc[eligible].copy(); d['period'] = groups.loc[eligible, 0].ge(2014).astype(int)
    d['age20'] = (d.anchor_age-60)/20; d['male'] = d.gender.eq('M').astype(float)
    d['prolonged_stay'] = d.los.ge(7).astype(int)
    # Prespecified illustrative rules, independent of all demo outcomes. They
    # are not clinical prediction models and are not advertised as validated.
    d['score0'] = 1/(1+np.exp(.8-.3*d.age20-.15*d.male))
    d['score1'] = 1/(1+np.exp(.6-.4*d.age20-.1*d.male))
    if d.groupby('subject_id').period.nunique().max() != 1:
        raise ValueError('Patient overlaps periods; need a justified joint design')
    frames = [d.loc[d.period.eq(t)].copy() for t in (0,1)]
    summary = [{'period': t, 'admissions': len(f), 'patients': int(f.subject_id.nunique()),
                'prolonged_stays': int(f.prolonged_stay.sum())} for t,f in enumerate(frames)]
    return frames, summary


def main():
    p = argparse.ArgumentParser(); p.add_argument('--data', required=True, type=Path)
    p.add_argument('--output', required=True, type=Path); p.add_argument('--replicates', type=int, default=499)
    args = p.parse_args(); args.output.mkdir(parents=True, exist_ok=True)
    hashes = fetch(args.data); frames, counts = prepare(args.data)
    pair = SurveyPair(*frames, psu='subject_id')
    result = decompose(pair, 'prolonged_stay', 'score0', ['age20','male'], score1='score1', metrics=['auc','brier','logloss'])
    result.cells.to_csv(args.output/'mimic_demo_cells.csv')
    result.components.to_csv(args.output/'mimic_demo_components.csv')
    uncertainty = infer(result, B=args.replicates, seed=20261130)
    uncertainty['table'].to_csv(args.output/'mimic_demo_intervals.csv')
    metadata = {'dataset': 'MIMIC-IV Clinical Database Demo 2.2', 'doi': '10.13026/dp1f-ex47',
       'source': BASE, 'licence': 'Open Data Commons Open Database License v1.0',
       'patient_table_documentation': 'https://mimic.mit.edu/docs/iv/modules/hosp/patients.html',
       'file_sha256': hashes, 'counts': counts, 'inference_status': uncertainty['status'],
       'replicates': args.replicates, 'failures': uncertainty['failures'],
       'interpretation': 'Small public-demo workflow validation, not a representative clinical study or causal analysis.',
       'cohorts': 'Adult admissions in each patient shifted anchor year; anchor-year intervals ending by 2013 versus starting from 2014.',
       'outcome': 'Hospital length of stay at least 7 days',
       'score0': 'expit(-0.8 + 0.3*age20 + 0.15*male), prespecified illustrative rule',
       'score1': 'expit(-0.6 + 0.4*age20 + 0.1*male), prespecified illustrative rule',
       'dependence': 'Unit admission weights; patient-cluster bootstrap; independent patient sets between periods.'}
    (args.output/'mimic_demo_provenance.json').write_text(json.dumps(metadata, indent=2), encoding='utf-8')
    print(json.dumps({'counts':counts, 'inference_status':uncertainty['status'], 'failed_replicates':len(uncertainty['failures'])}))


if __name__ == '__main__': main()
