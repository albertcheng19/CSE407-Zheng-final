"""Five frozen representations; geometry cache independent of truth scoring."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import json,hashlib,sqlite3,time,argparse
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from run_pilot import ROOT,DATA
from v3_features import digest
from v3_run import engine_key
from fast_ma import search_fast,fit
from v4_dual import search_dual,layout
from v4_features import OUT,build,TIP

FEATURES=None
REPS=('ca','cb','sc','tip','dual')

def prepare(features):
    motifs=json.loads((ROOT/'proposal_audit_20261105/original_pilot/author_motifs.json').read_text());models=[]
    for m in motifs:
        ordered=sorted(m['residues'],key=lambda r:(r['rank'],r['author_order']));c=features[m['source']]
        for rep in REPS:
            ix=[r['source_index'] for r in ordered];allowed=[r['allowed'] for r in ordered]
            points=[c['residues'][i][rep if rep!='dual' else 'ca'] for i in ix]
            semantic={'points':points,'allowed':allowed,'representation':rep,'epsilon':3.,'k':30,'vicinity':6.}
            if rep=='dual':semantic.update(secondary=[c['residues'][i]['sc'] for i in ix],layout=layout(len(ix)),constraint='same residue, distinct source residues injective')
            models.append({'motif':m['motif'],'source':m['source'],'source_indices':ix,'representation':rep,'allowed':allowed,'points':points,
                           'secondary':semantic.get('secondary'),'model_hash':digest(semantic)})
    (OUT/'models.json').write_text(json.dumps(models,indent=2))
    protocol={'representations':list(REPS),'parameters':{'epsilon':3.,'k':30,'vicinity':6.,'first_nodes':50000,'retry_nodes':2000000,'first_seconds':5.,'retry_seconds':30.},
        'primary':'sc-ca, same original author sites/allowed labels/ranks/targets','secondary':'cb-ca, tip-ca, dual-ca; Holm adjustment across three',
        'tip_atoms':TIP,'tip_scope':'fixed chemical representative atom approximation to functional-atom condition; not site-specific curated catalysis',
        'dual':'first 3 distinct ranked residues use CA seeds; add their SC points then other CA/SC pairs in rank order; residue binding and typed points',
        'truth':'scored separately; pairwise baseline and independent family-MSA consensus both saved','rank_ties':'preserve author supplemental list order',
        'environment':'neuroai numerical versions guarded by v3_environment','scope':'same original 73 structures; exploratory revised analysis, not an independent validation set'}
    (OUT/'protocol.json').write_text(json.dumps(protocol,indent=2));return models

def engine(rep):
    if rep!='dual':return engine_key()
    return digest([engine_key(),hashlib.sha256(Path(__file__).with_name('v4_dual.py').read_bytes()).hexdigest()])

def geometry_feature(c,rep):
    fields=['ca','sc'] if rep=='dual' else [rep]
    return {'labels':[r['label'] for r in c['residues']],**{k:[r[k] for r in c['residues']] for k in fields}}

def search(m,c,timeout=5.,node_budget=50000):
    rs=c['residues'];labels=[r['label'] for r in rs];rep=m['representation']
    if not rs:return dict(status='unusable_coordinates',lrmsd=None,indices=None,seconds=0.,nodes=0,seeds=0)
    if rep=='dual':return search_dual(m['points'],m['secondary'],m['allowed'],[r['ca'] for r in rs],[r['sc'] for r in rs],labels,timeout=timeout,node_budget=node_budget)
    return search_fast(m['points'],m['allowed'],[r[rep] for r in rs],labels,timeout=timeout,node_budget=node_budget)

def validate(m,c,r):
    if r['status']!='match':return
    ix=r['indices'];rs=c['residues'];rep=m['representation']
    assert len(ix)==len(set(ix))==len(m['points'])
    assert all(rs[j]['label'] in a for j,a in zip(ix,m['allowed']))
    if rep=='dual':
        order=layout(len(ix));x=np.array([(m['points'] if t==0 else m['secondary'])[i] for i,t in order]);y=np.array([rs[ix[i]]['ca' if t==0 else 'sc'] for i,t in order])
        assert r['point_indices']==[2*ix[i]+t for i,t in order]
    else:x=np.array(m['points']);y=np.array([rs[j][rep] for j in ix])
    rotation,_,rr,err=fit(x,y);assert np.linalg.det(rotation)>0 and abs(rr-r['lrmsd'])<1e-10 and max(err)<3.

def init():
    global FEATURES
    FEATURES=json.loads((OUT/'evaluation_features.json').read_text())

def compute(job):
    key,m,target=job;c=FEATURES[target];r=search(m,c)
    if r['status']=='unresolved':
        previous=r['seconds'];r=search(m,c,timeout=30,node_budget=2000000);r['seconds']+=previous;r['retried']=True
    validate(m,c,r);return key,r

def main():
    from v3_environment import verify_environment
    verify_environment();features=build();models=prepare(features);families=json.loads((DATA/'families.json').read_text())
    from original_motif_recheck import get
    targets={identifier:get(features,identifier) for f in families for identifier in f['minors']}
    db=sqlite3.connect(OUT/'geometry_cache.sqlite');db.execute('PRAGMA journal_mode=WAL');db.execute('CREATE TABLE IF NOT EXISTS cache(key TEXT PRIMARY KEY,model TEXT,target TEXT,result TEXT)')
    # Validate old cache keys under the current engine and unchanged source
    # payload before migrating results; metadata/ground-truth is not imported.
    oldfeatures=json.loads((ROOT/'pipeline_v3/evaluation_features.json').read_text());oldtruth=json.loads((ROOT/'proposal_audit_20261105/original_pilot/truth.json').read_text())
    oldrows={(r['motif'],r['representation'],r['target']):r for r in [json.loads(s) for s in (ROOT/'proposal_audit_20261105/original_pilot/results.jsonl').read_text().splitlines()]}
    jobs=[];logical=[];hits=migrated=0;start=time.time()
    for m in models:
        rep=m['representation']
        for identifier,c in targets.items():
            key=digest([engine(rep),m['model_hash'],digest(geometry_feature(c,rep))]);logical.append({'key':key,'model_hash':m['model_hash'],'motif':m['motif'],'representation':rep,'identifier':identifier,'target':c['target']})
            found=db.execute('SELECT result FROM cache WHERE key=?',(key,)).fetchone()
            if found and json.loads(found[0])['status'] in ('match','no_match','unusable_coordinates'):hits+=1;continue
            old=oldrows.get((m['motif'],rep,identifier))
            if old and rep in ('ca','sc') and old['status'] in ('match','no_match'):
                t=oldtruth[m['motif']+'|'+identifier]
                oldkey=digest([engine_key(),m['model_hash'],digest(oldfeatures[t['target']]),digest(t)])
                assert oldkey==old['key']
                assert geometry_feature(c,rep)==geometry_feature(oldfeatures[t['target']],rep)
                r={k:old[k] for k in ('status','lrmsd','indices','seconds','nodes','seeds')};validate(m,c,r)
                db.execute('INSERT OR REPLACE INTO cache VALUES (?,?,?,?)',(key,m['model_hash'],c['target'],json.dumps(r)));migrated+=1
            else:jobs.append((key,m,c['target']))
    db.commit();model_by_key={r['key']:r for r in logical}
    with ProcessPoolExecutor(10,initializer=init) as pool:
        for i,(key,r) in enumerate(pool.map(compute,jobs,chunksize=4),1):
            row=model_by_key[key];db.execute('INSERT OR REPLACE INTO cache VALUES (?,?,?,?)',(key,row['model_hash'],row['target'],json.dumps(r)))
            if i%100==0:db.commit();print('V4 geometry',i,'/',len(jobs),flush=True)
    db.commit();(OUT/'tasks.json').write_text(json.dumps(logical,indent=2))
    summary={'logical_searches':len(logical),'computed':len(jobs),'migrated_validated_original_results':migrated,'cache_hits':hits,'elapsed_seconds':time.time()-start}
    (OUT/'run.json').write_text(json.dumps(summary,indent=2));print(summary,flush=True);db.close()

if __name__=='__main__':main()
