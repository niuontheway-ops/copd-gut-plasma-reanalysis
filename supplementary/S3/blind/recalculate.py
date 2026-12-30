"""Recompute ST001639 protocol v3 from the official release. Aggregate outputs only."""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
import math
from collections import Counter
from pathlib import Path
import platform
from statistics import NormalDist
from urllib.request import urlopen

import numpy as np


BASE = Path(__file__).resolve().parent
PROTOCOL = BASE.parent / 'recalculation_spec.txt'
PROTOCOL_HASH = '855f91169f432cfe367127326225f451073568418060edb3d39632d3cd8b822d'
RAW = BASE / 'raw'
ACCESSIONS = [f'AN{i:06d}' for i in range(2681, 2685)]
URL = 'https://www.metabolomicsworkbench.org/rest/study/analysis_id/'
FILES = {a+'.mwtab': URL+a+'/mwtab/txt' for a in ACCESSIONS}
FILES.update({a+'_data': URL+a+'/datatable/txt' for a in ACCESSIONS})
FILES['AN002681.json'] = URL+'AN002681/mwtab/json'
TARGETS = ['indolepropionate', 'indoleacetate', 'indolelactate', 'p-cresol sulfate', 'hippurate']
LEVELS = ['Gender', 'Race', 'Smoking Status']
Z95 = NormalDist().inv_cdf(.975)
TOL = 1.e-11


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def utc():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def write_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False)+'\n', 'utf-8')


def table(path, rows):
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with path.open('x', encoding='utf-8', newline='') as out:
        w = csv.DictWriter(out, fieldnames=fields, lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def provenance():
    manifest = []
    RAW.mkdir(exist_ok=True)
    for fn, url in FILES.items():
        path = RAW / fn
        if not path.exists():
            with urlopen(url, timeout=180) as response:
                data = response.read()
            path.write_bytes(data)
        manifest.append(dict(file=fn, source=url, bytes=path.stat().st_size, sha256=sha(path),
                             cache_time_utc=dt.datetime.fromtimestamp(path.stat().st_mtime, dt.timezone.utc).isoformat()))
    return manifest


def load():
    j, = json.loads((RAW / 'AN002681.json').read_bytes())
    meta = j['METABOLOMICS WORKBENCH']
    require(meta['STUDY_ID']=='ST001639' and meta['ANALYSIS_ID']==ACCESSIONS[0], 'Unexpected release')
    records = j['SUBJECT_SAMPLE_FACTORS']
    metadata = {r['Sample ID']:r for r in records}
    require(len(metadata)==len(records) and all(metadata), 'Nonunique sample attributes')
    audit = {'release':meta, 'metadata_rows':len(records), 'unique_sample_keys':len(metadata),
             'unique_nonplaceholder_subject_keys':len({r['Subject ID'] for r in records}
                                                      - {'NA','-','N/A','na','.',''}),
             'all_factor_counts':dict(Counter(r['Factors']['COPD'] for r in records)), 'matrix_checks':[]}
    order = None
    matrices, exports, labels = [], [], []
    for aid in ACCESSIONS:
        lines = (RAW / (aid+'.mwtab')).read_text('utf-8-sig').splitlines()
        require('ST001639' in lines[0] and aid in lines[0], 'Unexpected accession')
        factors = [s.split('\t') for s in lines if s.partition('\t')[0].strip()=='SUBJECT_SAMPLE_FACTORS']
        require(len(factors)==len(metadata) and {r[2] for r in factors}==set(metadata), 'Mismatched metadata')
        for _, subject, key, disease, extra in factors:
            reference = metadata[key]
            attrs = {k.strip():v.strip() for k,v in (item.split('=',1) for item in extra.split(';'))}
            require(reference['Subject ID']==subject and reference['Additional sample data']==attrs and
                    disease=='COPD:'+reference['Factors']['COPD'], 'Mismatched covariates')
        start = lines.index('MS_METABOLITE_DATA_START')
        header = lines[start+1].split('\t')[1:]
        phen = lines[start+2].split('\t')[1:]
        keys = [s for s in header if s]
        require(header==keys+[''] and len(set(keys))==len(keys) and set(keys)<=set(metadata),
                'Unexpected key structure. Re-audit release before proceeding.')
        require(phen==['COPD:'+metadata[k]['Factors']['COPD'] for k in keys], 'Mismatched class labels')
        rows = [s.split('\t') for s in lines[start+3:lines.index('MS_METABOLITE_DATA_END')]]
        names = [r[0] for r in rows]
        annotations = [s.split('\t')[0] for s in lines[lines.index('METABOLITES_START')+2:lines.index('METABOLITES_END')]]
        require(names==annotations and len(names)==len(set(names)) and all(names), 'Annotation mismatch')
        require(all(len(r)==len(header)+1 for r in rows), 'Inconsistent matrix width')
        values = np.array([[float(s) if s else np.nan for s in r[1:]] for r in rows])
        # A blank column label is not a key. Never attribute its nonempty data to another record.
        x = values[:, :-1]
        if order is None:
            order = keys
        require(set(order)==set(keys), 'Analysis key sets differ')
        x = x[:,[keys.index(k) for k in order]]
        d = [s.split('\t') for s in (RAW/(aid+'_data')).read_text('utf-8-sig').splitlines()]
        require(d[0][:2]==['Samples','Class'] and len(d[0])==len(names)+2 and set(d[0][2:])==set(names),
                'Invalid datatable names')
        require(len(d)-1==len(metadata) and set(r[0] for r in d[1:])==set(metadata), 'Invalid datatable keys')
        require(all(r[1]=='COPD:'+metadata[r[0]]['Factors']['COPD'] for r in d[1:]), 'Invalid datatable factors')
        tab = {r[0]:np.asarray(r[2:],float) for r in d[1:]}
        measured = {k for k,v in tab.items() if np.any(np.isfinite(v)&(v>0))}
        require(measured==set(keys), 'Discrepancy between measured and named records')
        exported = np.array([tab[k] for k in order]).T[[d[0][2:].index(n) for n in names]]
        positive = np.isfinite(x)&(x>0)
        require(np.array_equal(positive,np.isfinite(exported)&(exported>0)), 'Inconsistent nonmissing cells')
        diff = np.where(positive, np.abs(x-exported), 0.)
        require(diff.max()<.00500001, 'Disagreement exceeds rounding')
        for ii,n in enumerate(names):
            if n in TARGETS+['creatinine']:
                require(not np.any(diff[ii]), 'Mismatched candidate values')
        if aid==ACCESSIONS[0]:
            jd = j['MS_METABOLITE_DATA']['Data']
            require(len(jd)==len(rows) and all(set(r)==set(header)|{'Metabolite'} for r in jd), 'JSON header mismatch')
            require([r['Metabolite'] for r in jd]==names, 'JSON feature mismatch')
        audit['matrix_checks'].append(dict(analysis=aid, units=lines[start-1].split('\t')[-1], features=len(names),
            attributes_and_class_labels_match=True, unique_named_measured=len(keys), datatable_rows=len(d)-1,
            datatable_all_zero=int(sum(np.all(x0==0) for x0 in tab.values())), same_key_order_as_first=keys==order,
            unnamed_columns=len(header)-len(keys), unnamed_positive_cells=int((values[:,-1]>0).sum()),
            positive_cells=int(positive.sum()), not_positive_or_missing=int((~positive).sum()),
            positive_mask_matches=True, annotation_order_matches=True, differing_positive_values=int((diff>0).sum()),
            affected_features=int((diff>0).any(axis=1).sum()), max_abs_diff=float(diff.max()),
            candidate_and_creatinine_disagreements=0))
        labels.extend((aid,n) for n in names)
        matrices.append(x)
        exports.append(exported)
    require(len(set(n for _,n in labels))==len(labels), 'Duplicate names across matrices')
    valid = np.array([metadata[k]['Factors']['COPD'] in ('case','control') for k in order])
    audit['measured_records'] = len(order)
    audit['measured_factor_counts'] = dict(Counter(metadata[k]['Factors']['COPD'] for k in order))
    audit['unmeasured_metadata_factor_counts'] = dict(Counter(metadata[k]['Factors']['COPD'] for k in set(metadata)-set(order)))
    labelled = [metadata[k] for i,k in enumerate(order) if valid[i]]
    return audit, labelled, labels, np.vstack(matrices)[:,valid], np.vstack(exports)[:,valid]


def count(d, subset):
    return {'n':int(subset.sum()),'cases':int(d[subset].sum()),'controls':int((1-d[subset]).sum())}


def design(records, audit):
    d = np.array([float(r['Factors']['COPD']=='case') for r in records])
    x = [np.ones_like(d), d]
    columns = ['Intercept','COPD']
    keep = np.ones(len(records),bool)
    attrs = [r['Additional sample data'] for r in records]
    audit['labelled'] = count(d,keep)
    audit['excluded_by_covariate_in_labelled'] = {}
    audit['treatment_references'] = {}
    for field in ('Gender','Race','BMI','Smoking Status'):
        values = np.array([r[field].strip() for r in attrs])
        known = ~np.isin(values, ['', 'NA', 'N/A', 'NaN'])
        if field in LEVELS:
            levels = sorted(set(values[known]))
            audit['treatment_references'][field] = str(levels[0])
            for category in levels[1:]:
                columns.append(f'{field}={category}')
                x.append((values==category).astype(float))
        else:
            bmi = np.array([float(v) if ok else np.nan for v,ok in zip(values, known)])
            known &= np.isfinite(bmi)
            columns.append(field)
            x.append(bmi)
        audit['excluded_by_covariate_in_labelled'][field] = count(d,~known)
        keep &= known
    audit['complete_covariates'] = count(d,keep)
    audit['columns'] = columns
    return np.column_stack(x), keep


def standardize(values):
    valid = np.isfinite(values)&(values>0)
    logs = np.log2(values[valid])
    out = np.full_like(values, np.nan)
    if len(logs)>1 and np.std(logs,ddof=1)>0:
        out[valid] = (logs-logs.mean()) / logs.std(ddof=1)
    return out,valid


def fit(label, X, eligible, values):
    y, measurable = standardize(values)
    inc = eligible & measurable
    A = X[inc]
    y = y[inc]
    r = dict(analysis=label[0], feature=label[1], n_measurable_labelled=int(measurable.sum()),
             n_excluded_outcome_among_complete=int((eligible&~measurable).sum()), **count(X[:,1],inc))
    if len(y)<50:
        return dict(r,status='n_below_50')
    if r['cases']==0 or r['controls']==0:
        return dict(r,status='one_disease_level')
    r['rank'] = int(np.linalg.matrix_rank(A))
    if r['rank']<A.shape[1]:
        return dict(r,status='rank_deficient')
    require(np.isfinite(y).all(),'Non-estimable scale')
    Q,R = np.linalg.qr(A, mode='reduced')
    B = np.linalg.solve(R, Q.T)
    beta = B@y
    r['beta'] = float(beta[1])
    resid = y-A@beta
    denom = 1.-np.sum(Q**2,axis=1)
    unit = np.abs(denom)<TOL
    r['unit_leverages'] = int(unit.sum())
    r['max_h'] = float(1-denom.min())
    require(np.all(denom>=-TOL), 'Leverage greater than one')
    # For h=1 the full HC3 matrix is undefined. A separate contrast-only calculation
    # omits exactly zero COPD weights. Retain both definitions of the wider family.
    require(np.all(np.abs(B[1,unit])<TOL), 'Unit leverage affects COPD estimator')
    other = ~unit
    se = float(np.linalg.norm(B[1,other]*resid[other]/denom[other]))
    require(math.isfinite(se) and se>0, 'Invalid HC3 standard error')
    p = math.erfc(abs(r['beta'])/(math.sqrt(2)*se))
    # Independently verify slope, HC3 and interval using SVD and the sandwich matrix.
    pinv = np.linalg.pinv(A)
    bhat = pinv@y
    diag = 1.-np.einsum('ij,ji->i',A,pinv)
    require(np.array_equal(np.abs(diag)<TOL,unit), 'Leverage classification failed')
    meat = ((y-A@bhat)[other]/diag[other])**2
    v = (pinv[:,other]*meat)@pinv[:,other].T
    require(np.allclose([bhat[1],math.sqrt(v[1,1])],[beta[1],se],rtol=1e-8,atol=1e-10), 'SVD verification failed')
    r.update(status=('unit_leverage_contrast_only' if unit.any() else 'ok'),
             se=se, lo95=r['beta']-Z95*se, hi95=r['beta']+Z95*se, p=p)
    return r


def adjust(rows, key):
    ranked = sorted((r for r in rows if math.isfinite(r.get('p', math.nan))), key=lambda r:r['p'])
    q = 1.
    for i in range(len(ranked),0,-1):
        r = ranked[i-1]
        q = min(q,r['p']*len(ranked)/i)
        r[key] = q
    require(all(r['p']-1e-15<=r[key]<=1. for r in ranked), 'Invalid BH correction')
    return {'n':len(ranked),'below_0.05':sum(r[key]<.05 for r in ranked)}


def calculate(out, labelled, labels, x, keep, data, source):
    rows = [fit(label,x,keep,values) for label,values in zip(labels,data)]
    index = {r['feature']:i for i,r in enumerate(rows)}
    targets = [rows[index[name]] for name in TARGETS]
    creatinine, measurable = standardize(data[index['creatinine']])
    sx = np.column_stack([x,creatinine])
    sensitivity = [fit(labels[index[n]],sx,keep&measurable,data[index[n]]) for n in TARGETS]
    require(all(r['status']=='ok' for r in targets+sensitivity),'Unexpected missing candidate test')
    summary = dict(source=source, total_features=len(rows), status=dict(Counter(r['status'] for r in rows)),
        finite_full_HC3=adjust([r for r in rows if r['status']=='ok'],'q_wide_HC3'),
        finite_COPD_contrast=adjust(rows,'q_wide_contrast'),
        candidate=adjust(targets,'q_five'), candidate_creatinine=adjust(sensitivity,'q_five'),
        creatinine_measurable_labelled=count(x[:,1],measurable),
        complete_covariates_and_creatinine=count(x[:,1],keep&measurable))
    table(out/(source+'_all.csv'), rows)
    table(out/(source+'_five.csv'), targets)
    table(out/(source+'_creatinine.csv'),sensitivity)
    return summary, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run',help='New directory name, relative to this script')
    run = parser.parse_args().run
    require(run.isidentifier() and run!='raw', 'Use a new run name')
    require(sha(PROTOCOL)==PROTOCOL_HASH,'Unexpected version of protocol')
    out = BASE/run
    out.mkdir(exist_ok=False)
    log = [utc()+' start',f'Python {platform.python_version()} numpy {np.__version__} {platform.system()}',
           'deterministic double precision, no stochastic steps', 'protocol SHA-256 '+PROTOCOL_HASH,
           'source SHA-256 '+sha(Path(__file__))]
    manifest = provenance()
    write_json(out/'sources.json',manifest)
    audit, labelled, labels, mwtab, exported = load()
    x, keep = design(labelled,audit)
    log.append(utc()+' cross-checked all four pairs of official tables, sample annotations, covariates and labels')
    write_json(out/'audit.json',audit)
    primary, a = calculate(out,labelled,labels,x,keep,mwtab,'mwtab')
    secondary, b = calculate(out,labelled,labels,x,keep,exported,'datatable')
    require(all(u['status']==v['status'] and u['n']==v['n'] for u,v in zip(a,b)), 'Export status mismatch')
    for fname in ('five','creatinine'):
        require(sha(out/f'mwtab_{fname}.csv')==sha(out/f'datatable_{fname}.csv'),'Candidate mismatch')
    summary = {'mwtab':primary, 'datatable':secondary,
               'max_abs_beta_difference_by_export':max(abs(u['beta']-v['beta']) for u,v in zip(a,b) if 'beta' in u),
               'candidate_files_identical':True,'normal_quantile':Z95,'unit_leverage_tolerance':TOL}
    write_json(out/'summary.json',summary)
    log.append(utc()+' full-rank estimators checked by SVD, candidate output tables identical across exports')
    log.append(utc()+' completed')
    (out/'run.log').write_text('\n'.join(log)+'\n', 'utf-8')
    files = sorted(out.iterdir())
    manifest_file = out/'SHA256SUMS'
    manifest_file.write_text(''.join(sha(p)+'  '+p.name+'\n' for p in files), 'utf-8')
    print('Frozen',run,'SHA256SUMS',sha(manifest_file))


if __name__=='__main__':
    main()
