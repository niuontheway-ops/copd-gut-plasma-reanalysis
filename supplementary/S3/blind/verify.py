"""Verify frozen results, repeat computation and singleton-level contrast check."""
from pathlib import Path
import csv
import json
import numpy as np
import recalculate as rc


def check_manifest(out):
    pairs = [s.split('  ') for s in (out/'SHA256SUMS').read_text('utf-8').splitlines()]
    for digest,name in pairs:
        rc.require(rc.sha(out/name)==digest, 'Output checksum changed')
    return {name:digest for digest,name in pairs}


def main():
    out = rc.BASE / 'frozen_v3'
    replay = rc.BASE / 'replay_v3'
    primary = check_manifest(out)
    again = check_manifest(replay)
    rc.require(rc.sha(out/'SHA256SUMS')=='c9218bf8b2d54deb1708ea9be1d3ad9e6f18d877fa767694300b7e50edf05c3c',
               'Frozen checksums differ')
    rc.require(rc.sha(Path(rc.__file__)) in (out/'run.log').read_text('utf-8'), 'Source script changed')
    rc.require(rc.sha(rc.PROTOCOL)==rc.PROTOCOL_HASH,'Protocol changed')
    sources = json.loads((out/'sources.json').read_bytes())
    for row in sources:
        rc.require(rc.sha(rc.RAW/row['file'])==row['sha256'], 'Input checksum changed')
    equal = sorted(k for k in primary if primary[k]==again[k])
    rc.require(set(equal)>=set(primary)-{'run.log','sources.json'}, 'Replay mismatch')
    report = dict(result_files_verified=len(primary),inputs_verified=len(sources),
                  replay_identical=equal, replay_differs=sorted(set(primary)-set(equal)))
    audit, people, labels, mw, table = rc.load()
    X, eligible = rc.design(people,audit)
    for source,values in [('mwtab',mw),('datatable',table)]:
        checks = []
        with (out/(source+'_all.csv')).open(encoding='utf-8') as file:
            for i,row in enumerate(csv.DictReader(file)):
                if row['status']!='unit_leverage_contrast_only':
                    continue
                rc.require(labels[i][1]==row['feature'], 'Feature order mismatch')
                z,ok = rc.standardize(values[i])
                choose = eligible & ok
                # Identify singletons directly by categorical levels, without hat values.
                rows = [people[j]['Additional sample data'] for j in np.flatnonzero(choose)]
                singleton = np.zeros(len(rows), bool)
                for field in rc.LEVELS:
                    levels = [r[field] for r in rows]
                    for v in set(levels):
                        if levels.count(v)==1:
                            singleton[levels.index(v)] = True
                rc.require(int(singleton.sum())==int(row['unit_leverages']), 'Non-singleton leverage')
                A = X[choose][~singleton]
                y = z[choose][~singleton]
                # Zero and redundant nuisance columns are harmless under the SVD inverse.
                inv = np.linalg.pinv(A)
                require_slope = np.eye(A.shape[1])[1]
                rc.require(np.allclose(inv[1]@A, require_slope), 'Contrast no longer estimable')
                bhat = inv@y
                denom = 1.-np.einsum('ij,ji->i',A,inv)
                rc.require(np.min(denom)>rc.TOL, 'Residual leverage after singleton check')
                se = np.linalg.norm(inv[1]*(y-A@bhat)/denom)
                checks.append((int(singleton.sum()),float(abs(bhat[1]-float(row['beta']))),
                               float(abs(se-float(row['se'])))))
        report[source] = dict(checked=len(checks), singleton_observations_across_models=sum(t[0] for t in checks),
            max_abs_contrast_difference=max(t[1] for t in checks),max_abs_se_difference=max(t[2] for t in checks))
        rc.require(max(max(t[1:]) for t in checks)<1e-10, 'Singleton contrast discrepancy')
    print(json.dumps(report, indent=2,allow_nan=False))


if __name__=='__main__':
    main()
