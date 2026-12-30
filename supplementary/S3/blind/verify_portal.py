"""Audit the official named-metabolite downloads against the frozen mwTab inputs."""
import json
import re
import subprocess
import numpy as np
import recalculate as rc

LANDING = 'https://www.metabolomicsworkbench.org/data/'
LISTING = LANDING+'data_table_output.php?STUDY_ID=ST001639&STUDY_TYPE=MS&RESULT_TYPE=1'


def retrieve(url,path):
    if not path.exists():
        response = subprocess.run(['curl.exe','--silent','--fail','--location','--max-time','320',
                                   url],capture_output=True)
        rc.require(response.returncode==0,'Portal download failed')
        path.write_bytes(response.stdout)


def main():
    listing = rc.RAW/'portal_named_retry.html'
    retrieve(LISTING,listing)
    page = listing.read_text('utf-8', errors='replace')
    links = re.findall(r'(showfile_t\.php\?RA=[.0-9]+&DF=MSdata_ST001639_(AN00268[1234])\.txt)',page)
    rc.require(len(links)==4 and {a for _,a in links}==set(rc.ACCESSIONS),'Unexpected portal links')
    checks = []
    for url,aid in links:
        portal = rc.RAW/(aid+'_portal')
        retrieve(LANDING+url,portal)
        records = [s.split('\t') for s in portal.read_text('utf-8-sig').splitlines()]
        raw = rc.RAW/(aid+'.mwtab')
        source = raw.read_text('utf-8-sig').splitlines()
        i = source.index('MS_METABOLITE_DATA_START')
        data = [s.split('\t') for s in source[i+3:source.index('MS_METABOLITE_DATA_END')]]
        refkeys = source[i+1].split('\t')[1:-1]
        refcats = source[i+2].split('\t')[1:]
        names = [r[0].replace(',','_').replace("'",'^') for r in data]
        keys = records[0][1:]
        levels = records[1][1:]
        features = [t[0] for t in records[2:-1]]
        rc.require(len(set(keys))==len(keys) and set(refkeys)==set(keys),'Inconsistent keys')
        rc.require(dict(zip(keys,levels))==dict(zip(refkeys,refcats)), 'Inconsistent COPD factor')
        rc.require(len(set(names))==len(names)==len(set(features))==len(features) and set(names)==set(features),
                   'Inconsistent metabolite names')
        rc.require(not any(records[-1]), 'Final row is not empty')
        raw_x = np.array([[float(v) if v else np.nan for v in r[1:-1]] for r in data])
        raw_y = np.array([[float(v) if v else np.nan for v in r[1:]] for r in records[2:-1]])
        ordered = raw_y[[features.index(n) for n in names]][:,[keys.index(k) for k in refkeys]]
        rc.require(np.array_equal(raw_x,ordered,equal_nan=True),'Portal does not match mwTab')
        checks.append(dict(analysis=aid, file='MSdata_ST001639_'+aid+'.txt', sha256=rc.sha(portal),
                       mwtab_sha256=rc.sha(raw), samples=len(keys), features=len(features),
                       entries=int(raw_x.size), matching_COPD_factors=True, unequal_cells=0,
                       missingness_identical=True, empty_trailing_row=True,
                       changed_punctuation=sum(r[0]!=n for r,n in zip(data,names))))
    print(json.dumps(dict(listing=LISTING, checks=checks), indent=2))


if __name__=='__main__':
    main()
