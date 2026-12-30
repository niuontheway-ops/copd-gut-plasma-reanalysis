"""ST001639 hippurate subgroup and winsorized sensitivity analyses, aggregate outputs only.

Run with Python 3.10 and NumPy 2.2.6. This reads only the raw AN002683 release.
No random steps. Existing CSV and digest files are never overwritten.
"""
import csv
import hashlib
import math
from pathlib import Path
from statistics import NormalDist

import numpy as np


BASE = Path(__file__).resolve().parent
RAW = BASE / 'raw' / 'AN002683.mwtab'
INPUT_SHA = '0a290c229f97732d11ab086c4694bc37fba20f8f7b996b328a60bbc4096a9e30'
OUTPUT = BASE / 'extra_sensitivity.csv'
DIGEST = BASE / 'extra_sensitivity.sha256'
ABS_TOL = 1e-11
CRITICAL = NormalDist().inv_cdf(.975)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_release():
    require(sha(RAW)==INPUT_SHA, 'Source version differs')
    lines = RAW.read_text('utf-8-sig').splitlines()
    require('ST001639' in lines[0] and 'AN002683' in lines[0], 'Unexpected source')
    attributes = {}
    for line in lines:
        if line.partition('\t')[0].strip()!='SUBJECT_SAMPLE_FACTORS':
            continue
        _, _, key, label, more = line.split('\t')
        require(key and key not in attributes, 'Nonunique sample key')
        data = {k.strip():v.strip() for k,v in (el.split('=',1) for el in more.split(';'))}
        data['COPD'] = label
        attributes[key] = data
    i = lines.index('MS_METABOLITE_DATA_START')
    keys = lines[i+1].split('\t')[1:]
    # A terminal unkeyed measurement cannot be matched to sample attributes.
    require(keys[-1]=='' and all(keys[:-1]) and len(set(keys[:-1]))==648, 'Unexpected sample header')
    require([attributes[k]['COPD'] for k in keys[:-1]]==lines[i+2].split('\t')[1:],
            'Factors and measurements disagree')
    feature, = [line.split('\t')[1:] for line in lines[i+3:lines.index('MS_METABOLITE_DATA_END')]
                if line.partition('\t')[0]=='hippurate']
    require(len(feature)==len(keys), 'Measurement length mismatch')
    records = []
    for k,signal in zip(keys[:-1],feature[:-1]):
        record = attributes[k]
        if record['COPD'] not in ('COPD:case','COPD:control'):
            continue
        record['hippurate'] = float(signal) if signal else np.nan
        records.append(record)
    require(len(records)==636, 'Unexpected labelled subset')
    return records


def inference(beta,se):
    require(np.isfinite(se) and se>0, 'Invalid standard error')
    return [float(beta-CRITICAL*se),float(beta+CRITICAL*se),math.erfc(abs(beta)/(math.sqrt(2)*se))]


def analyze(rows, field='', group='all', winsor=False):
    subset = [r for r in rows if not field or r[field]==group]
    v = np.array([r['hippurate'] for r in subset],float)
    pos = np.isfinite(v)&(v>0)
    log = np.log2(v[pos])
    if winsor:
        bounds = np.quantile(log,[.01,.99],method='linear')
        log = np.clip(log,*bounds)
    z = np.full(len(v), np.nan)
    z[pos] = (log-log.mean())/log.std(ddof=1)
    keep = pos.copy()
    cols = [np.ones(len(v)),np.array([r['COPD']=='COPD:case' for r in subset],float)]
    excluded = []
    for cov in ('Gender','Race','BMI','Smoking Status'):
        vals = np.array([r[cov] for r in subset])
        valid = ~np.isin(vals,['','NA','N/A','NaN'])
        if len(set(vals[valid]))<2:
            excluded.append(cov)
            continue
        if cov=='BMI':
            col = np.array([float(v) if ok else np.nan for v,ok in zip(vals,valid)])
            valid &= np.isfinite(col)
            cols.append(col)
        else:
            cols.extend((vals==lv).astype(float) for lv in sorted(set(vals[valid]))[1:])
        keep &= valid
    A = np.column_stack(cols)[keep]
    y = z[keep]
    cases = int(A[:,1].sum())
    rank = int(np.linalg.matrix_rank(A))
    require(rank==A.shape[1] and 0<cases<len(y) and len(y)>=50,'Eligibility or rank failed')
    q,r = np.linalg.qr(A,mode='reduced')
    B = np.linalg.solve(r,q.T)
    b = B@y
    beta = float(b[1])
    resid = y-A@b
    h = np.sum(q*q,axis=1)
    unit = np.abs(1-h)<ABS_TOL
    require(np.all(h<=1+ABS_TOL), 'Invalid leverage')
    require(np.all(np.abs(B[1,unit])<ABS_TOL),'Unit leverage affects disease coefficient')
    use = ~unit
    se = float(np.linalg.norm(B[1,use]*resid[use]/(1-h[use])))
    lo,hi,p = inference(beta,se)
    # Independently check this contrast after omitting only unit-leverage observations.
    # Preserve the original subgroup scaling. SVD absorbs null nuisance columns.
    a2,y2 = A[use],y[use]
    pinv = np.linalg.pinv(a2)
    b2 = pinv@y2
    require(np.allclose(pinv[1]@a2,np.eye(A.shape[1])[1]), 'Unidentified COPD contrast')
    den = 1.-np.einsum('ij,ji->i',a2,pinv)
    require(np.all(den>ABS_TOL),'Unresolved leverage after projection')
    cov = (pinv*(((y2-a2@b2)/den)**2))@pinv.T
    require(np.allclose([beta,se],[b2[1],math.sqrt(cov[1,1])],rtol=1e-10,atol=1e-12),
            'Contrast validation failed')
    # Undefined full-matrix HC3 intervals and P values stay empty. The corresponding
    # contrast-only sensitivity uses the independently checked zero-weight projection.
    ok = not unit.any()
    return dict(group=group,field=field,omitted_constant='|'.join(excluded),
                n=len(subset),n_positive=int(pos.sum()),n_complete=len(y),case=cases,control=len(y)-cases,
                beta=beta,lo=lo if ok else None,hi=hi if ok else None,p=p if ok else None,se=se if ok else None,
                unit_leverages=int(unit.sum()),rank=rank,design_columns=A.shape[1],
                full_HC3='finite' if ok else 'undefined (unit leverage)',
                contrast_only_lo=None if ok else lo,contrast_only_hi=None if ok else hi,
                contrast_only_p=None if ok else p,contrast_only_se=None if ok else se)


def main():
    require(not OUTPUT.exists() and not DIGEST.exists(), 'Existing output protected')
    rows = read_release()
    results = [analyze(rows),analyze(rows,'Smoking Status','former smoker'),
               analyze(rows,'Smoking Status','current smoker'),analyze(rows,'Gender','M'),
               analyze(rows,'Gender','F'),analyze(rows,'Race','White'),
               analyze(rows,group='all_winsor_01_99',winsor=True)]
    with OUTPUT.open('x',encoding='utf-8',newline='') as stream:
        writer = csv.DictWriter(stream,fieldnames=results[0].keys(),lineterminator='\n')
        writer.writeheader()
        writer.writerows(results)
    with DIGEST.open('x',encoding='utf-8') as stream:
        for path in (OUTPUT,Path(__file__).resolve(),RAW):
            stream.write(f'{sha(path)}  {path.relative_to(BASE).as_posix()}\n')
    print('Frozen aggregate results SHA-256',sha(OUTPUT),'manifest SHA-256',sha(DIGEST))


if __name__=='__main__':
    main()
