from pathlib import Path
import csv, hashlib, json, sys, math, io
from collections import Counter
from statistics import median
from zipfile import ZipFile,ZIP_DEFLATED
R=Path(__file__).resolve().parent
S=R/'archive'
F=R/'blind'/'frozen_v3'
def sha(x):return hashlib.sha256(x.read_bytes()).hexdigest()
def records(x):return list(csv.DictReader(x.read_text(encoding='utf-8-sig').splitlines()))
def old(i):return records(S/f'S{i} Table.csv')
assert sha(F/'SHA256SUMS')=='c9218bf8b2d54deb1708ea9be1d3ad9e6f18d877fa767694300b7e50edf05c3c'
for l in (F/'SHA256SUMS').read_text().splitlines():
 h,n=l.split();assert sha(F/n)==h
print(Counter(a['status'] for a in old(18)))
ox={a['metabolite']:a for a in old(18) if a['status']=='ok'}
info={}
for ft in ['mwtab','datatable']:
 key=lambda s:s.replace(',','_').replace(chr(39),'^')
 all_new=records(F/(ft+'_all.csv'))
 assert len(set(key(a['feature']) for a in all_new))==len(all_new)==len(old(18))==1174
 assert {key(a['feature']) for a in all_new}=={a['metabolite']for a in old(18)}
 new={key(a['feature']):a for a in all_new if a['p']}
 assert len(ox)==len(new)
 assert ox.keys()==new.keys(),(list(ox.keys()-new.keys())[:6],list(new.keys()-ox.keys())[:6])
 def cmp(oa,nb,pairs):
  return {k:abs(float(oa[k])-float(nb[v])) for k,v in pairs}
 pairs=[('n_complete','n'),('beta','beta'),('lo','lo95'),('hi','hi95'),('p','p')]
 for what,match in [('strict','ok'),('other','unit_leverage_contrast_only')]:
  rows=[cmp(ox[k],v,pairs) for k,v in new.items() if v['status']==match]
  info[ft+'_'+what]={k:max(i[k] for i in rows) for k,_ in pairs}
  print(ft,what,len(rows),info[ft+'_'+what],sum(r['p']>1.e-8 for r in rows))
 for part,o,q in [('five',old(7),'q_bh_5'),('creatinine',[t for t in old(21) if t['specification'].startswith('plus')],'q_bh_5_within_specification')]:
  nn={a['feature']:a for a in records(F/(ft+'_'+part+'.csv'))}
  rows=[cmp(a,nn[a['metabolite']],pairs+[(q,'q_five')]) for a in o]
  assert len(rows)==5 and max(max(r.values())for r in rows)<1e-10
  print(ft,part,max(max(r.values())for r in rows))
  info[ft+'_'+part]=max(max(r.values())for r in rows)
 for q in ['q_wide_contrast','q_wide_HC3']:
  qs=[float(a[q])for a in new.values() if a[q]]
  print(ft,q,len(qs),min(qs),sum(t<.05 for t in qs))
  info[ft+'_'+q]=[len(qs),min(qs),sum(t<.05 for t in qs)]
 if ft=='mwtab':
  tmp=R/'comparisons';tmp.mkdir(exist_ok=True)
  orig={r['metabolite']:r for r in old(18)}
  with (tmp/'all_features.csv').open('w',encoding='utf8',newline='') as fo:
   w=csv.writer(fo);w.writerow(['feature_archive','feature_mwtab','analysis','original_status','original_n_complete','original_beta','original_lo','original_hi','original_p','original_q','verification_status','n_complete','unit_leverage_count','max_h','singleton_level_detected','strict_included','beta','strict_HC3_se','strict_HC3_p','strict_HC3_q','contrast_se','contrast_p','contrast_q'])
   for a in all_new:
    k=key(a['feature']);o=orig[k];ok=a['status']=='ok';ul=a['status']=='unit_leverage_contrast_only'
    w.writerow([k,a['feature'],a['analysis'],o['status'],o['n_complete'],o['beta'],o['lo'],o['hi'],o['p'],o['q_bh_named'],a['status'],a['n'],a['unit_leverages'],a['max_h'],int(ul) if ok or ul else '',int(ok),a['beta'],a['se'] if ok else '',a['p'] if ok else '',a['q_wide_HC3'],a['se'],a['p'],a['q_wide_contrast']])
  with (tmp/'model_comparison.csv').open('w',encoding='utf8',newline='') as out:
   w=csv.writer(out);w.writerow(['feature','original_n','audit_n','audit_status','original_beta','audit_beta','original_p','audit_p','original_q_985','strict_q_954','contrast_only_q_985'])
   for k,a in new.items():
    o=ox[k];w.writerow([k,o['n_complete'],a['n'],a['status'],o['beta'],a['beta'],o['p'],a['p'],o['q_bh_named'],a['q_wide_HC3'],a['q_wide_contrast']])
print('archive',min(float(a['q_bh_named']) for a in ox.values()))
def finite(x):
 if isinstance(x,dict):return {a:finite(b) for a,b in x.items()}
 if isinstance(x,float) and not math.isfinite(x):return 'unbounded in archive'
 return x
(tmp/'qa.json').write_text(json.dumps(finite(info),indent=2,allow_nan=False),'utf8')
