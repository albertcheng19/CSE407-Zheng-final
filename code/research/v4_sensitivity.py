"""Common k=300 sensitivity across all five representations and all 876 pairs."""
import json,sqlite3,hashlib,time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from fast_ma import search_fast
from v4_dual import search_dual
from v4_run import geometry_feature,engine,validate
from v4_features import OUT
from v3_features import digest

FEATURES=None
def init():
    global FEATURES
    FEATURES=json.loads((OUT/'evaluation_features.json').read_text())
def compute(job):
    key,m,target=job;c=FEATURES[target];rs=c['residues'];rep=m['representation'];labels=[r['label'] for r in rs]
    def run(timeout,nodes):
        if rep=='dual':return search_dual(m['points'],m['secondary'],m['allowed'],[r['ca'] for r in rs],[r['sc'] for r in rs],labels,k=300,timeout=timeout,node_budget=nodes)
        return search_fast(m['points'],m['allowed'],[r[rep] for r in rs],labels,k=300,timeout=timeout,node_budget=nodes)
    r=run(5,50000)
    if r['status']=='unresolved':r=run(30,2000000)
    validate(m,c,r);return key,r

def main():
    features=json.loads((OUT/'evaluation_features.json').read_text());models=json.loads((OUT/'models.json').read_text());tasks=json.loads((OUT/'tasks.json').read_text());by={m['model_hash']:m for m in models}
    db=sqlite3.connect(OUT/'sensitivity_cache.sqlite');db.execute('CREATE TABLE IF NOT EXISTS cache(key TEXT PRIMARY KEY,result TEXT)');jobs=[];logical=[];hits=0
    for t in tasks:
        m=by[t['model_hash']];key=digest([engine(m['representation']),m['model_hash'],digest(geometry_feature(features[t['target']],m['representation'])),'common-k300-V6-v1'])
        logical.append({**t,'key':key});found=db.execute('SELECT result FROM cache WHERE key=?',(key,)).fetchone()
        if found and json.loads(found[0])['status'] in ('match','no_match'):hits+=1
        else:jobs.append((key,m,t['target']))
    with ProcessPoolExecutor(10,initializer=init) as pool:
        for i,(key,r) in enumerate(pool.map(compute,jobs,chunksize=4),1):
            db.execute('INSERT OR REPLACE INTO cache VALUES (?,?)',(key,json.dumps(r)))
            if i%250==0:db.commit();print('Common k300',i,'/',len(jobs),flush=True)
    db.commit();rows=[]
    truth=json.loads((OUT/'operational_truth.json').read_text());from v4_analyze import UNIQUE
    original_rows={ (r['motif'],r['representation'],r['identifier']):r for r in [json.loads(s) for s in (OUT/'evaluation_results.jsonl').read_text().splitlines()]}
    for t in logical:
        r=json.loads(db.execute('SELECT result FROM cache WHERE key=?',(t['key'],)).fetchone()[0]);base=original_rows[t['motif'],t['representation'],t['identifier']];tr=truth.get(t['motif']+'|'+t['identifier'])
        rows.append({**t,**r,'group':base['group'],'cognate':bool(tr and tr['status'] in UNIQUE and r['status']=='match' and r['indices']==tr['indices'])})
    from v3_analyze import auc,signed_rank_exact
    metrics=[];mids=sorted({m['motif'] for m in models})
    for m in models:
        rs=[r for r in rows if (r['motif'],r['representation'])==(m['motif'],m['representation'])]
        scores=lambda group,unknown:[r['lrmsd'] if r['status']=='match' else (3.1 if r['status']=='no_match' else unknown) for r in rs if r['group']==group]
        metrics.append({'motif':m['motif'],'representation':m['representation'],'auc_lower':auc(scores('HP',3.1),scores('NHP',0.)),'auc_upper':auc(scores('HP',0.),scores('NHP',3.1)),
            'cognate':sum(r['cognate'] for r in rs if r['group']=='HP'),'unresolved':sum(r['status'] not in ('match','no_match') for r in rs)})
    by_metric={(r['motif'],r['representation']):r for r in metrics};delta=[by_metric[mid,'sc']['auc_lower']-by_metric[mid,'ca']['auc_lower'] for mid in mids]
    macro={rep:{'auc_lower':float(np.mean([r['auc_lower'] for r in metrics if r['representation']==rep])),'cognate':sum(r['cognate'] for r in metrics if r['representation']==rep)} for rep in ('ca','cb','sc','tip','dual')}
    result={'k':300,'V':6,'computed':len(jobs),'cache_hits':hits,'searches':len(logical),'metrics':metrics,'macro':macro,
        'primary_SC_minus_CA':{'mean_delta_auc':float(np.mean(delta)),'exact_signed_rank_p':signed_rank_exact(delta) if not any(r['unresolved'] for r in metrics) else None},
        'scope':'uniform diagnostic sensitivity for all models and targets; main analysis remains frozen at k30'}
    (OUT/'sensitivity.json').write_text(json.dumps(result,indent=2));(OUT/'sensitivity_results.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in rows));print(macro,flush=True)

if __name__=='__main__':main()
