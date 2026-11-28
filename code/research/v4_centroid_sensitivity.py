"""Proposal-wording sensitivity: SC centroid excluding CB, with explicit fallback."""
import json,sqlite3
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from v4_features import OUT
from v4_run import engine,geometry_feature,validate
from v3_features import digest,EXPECTED
from fast_ma import search_fast

FEATURES=None
def augment(features):
    for c in features.values():
        for r in c['residues']:
            names=[a for a in EXPECTED.get(r['label'],'').split() if a!='CB']
            if r['name']=='MSE':names=['SE' if a=='SD' else a for a in names]
            fallback=not names or not r['complete']
            r['scx']=r['ca'] if fallback else np.mean([r['atoms'][a]['xyz'] for a in names],axis=0).tolist()
            r['scx_fallback']=fallback
    return features
def init():
    global FEATURES
    FEATURES=augment(json.loads((OUT/'evaluation_features.json').read_text()))
def compute(job):
    key,m,target=job;c=FEATURES[target];rs=c['residues'];labels=[r['label'] for r in rs];y=[r['scx'] for r in rs]
    r=search_fast(m['points'],m['allowed'],y,labels)
    if r['status']=='unresolved':r=search_fast(m['points'],m['allowed'],y,labels,timeout=30,node_budget=2000000)
    validate(m,c,r);return key,r
def main():
    features=augment(json.loads((OUT/'evaluation_features.json').read_text()));models=[]
    for original in json.loads((OUT/'models.json').read_text()):
        if original['representation']!='sc':continue
        m={**original,'representation':'scx','points':[features[original['source']]['residues'][i]['scx'] for i in original['source_indices']]}
        m['model_hash']=digest({'points':m['points'],'allowed':m['allowed'],'representation':'scx','epsilon':3.,'k':30,'vicinity':6.});models.append(m)
    tasks=json.loads((OUT/'tasks.json').read_text());db=sqlite3.connect(OUT/'sensitivity_cache.sqlite');db.execute('CREATE TABLE IF NOT EXISTS cache(key TEXT PRIMARY KEY,result TEXT)');jobs=[];logical=[];hits=0
    for m in models:
        for t in tasks:
            if t['representation']!='ca' or t['motif']!=m['motif']:continue
            key=digest([engine('scx'),m['model_hash'],digest(geometry_feature(features[t['target']],'scx'))]);logical.append((m,t,key))
            found=db.execute('SELECT result FROM cache WHERE key=?',(key,)).fetchone()
            if found and json.loads(found[0])['status'] in ('match','no_match'):hits+=1
            else:jobs.append((key,m,t['target']))
    with ProcessPoolExecutor(8,initializer=init) as pool:
        for key,r in pool.map(compute,jobs,chunksize=4):db.execute('INSERT OR REPLACE INTO cache VALUES (?,?)',(key,json.dumps(r)))
    db.commit();truth=json.loads((OUT/'operational_truth.json').read_text());baseline={(r['motif'],r['identifier']):r for r in [json.loads(s) for s in (OUT/'evaluation_results.jsonl').read_text().splitlines()] if r['representation']=='ca'}
    from v4_analyze import UNIQUE
    from v3_analyze import auc,signed_rank_exact
    rows=[];metrics=[];old=json.loads((OUT/'analysis.json').read_text())
    for m,t,key in logical:
        r=json.loads(db.execute('SELECT result FROM cache WHERE key=?',(key,)).fetchone()[0]);tr=truth.get(m['motif']+'|'+t['identifier']);base=baseline[m['motif'],t['identifier']]
        rows.append({'motif':m['motif'],'identifier':t['identifier'],'group':base['group'],**r,'cognate':bool(tr and tr['status'] in UNIQUE and r['status']=='match' and r['indices']==tr['indices'])})
    for m in models:
        rs=[r for r in rows if r['motif']==m['motif']];scores=lambda g,u:[r['lrmsd'] if r['status']=='match' else (3.1 if r['status']=='no_match' else u) for r in rs if r['group']==g]
        metrics.append({'motif':m['motif'],'auc_lower':auc(scores('HP',3.1),scores('NHP',0.)),'auc_upper':auc(scores('HP',0.),scores('NHP',3.1)),'cognate':sum(r['cognate'] for r in rs if r['group']=='HP')})
    delta=[m['auc_lower']-next(r['auc_lower'] for r in old['metrics'] if r['motif']==m['motif'] and r['representation']=='ca') for m in metrics]
    result={'searches':len(rows),'computed':len(jobs),'cache_hits':hits,'metrics':metrics,'macro_auc_lower':float(np.mean([m['auc_lower'] for m in metrics])),
        'cognate':sum(m['cognate'] for m in metrics),'mean_delta_auc_vs_CA':float(np.mean(delta)),
        'scope':'exploratory centroid-definition sensitivity; Gly/Ala with no beyond-CB atom and incomplete sidechains -> flagged CA; main SC condition remains including CB'}
    (OUT/'centroid_definition.json').write_text(json.dumps(result,indent=2));print({k:v for k,v in result.items() if k!='metrics'},flush=True)

if __name__=='__main__':main()
