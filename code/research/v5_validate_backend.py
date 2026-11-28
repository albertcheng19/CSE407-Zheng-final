"""Compare accelerated search to every original result and stratified references."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import json,sqlite3,hashlib,time
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
from pathlib import Path
import numpy as np
from v5_features import OUT,unpack
from v5_matrix import save
from v5_planar_run import search,engine
from v4_run import validate,geometry_feature,engine as old_engine
from v3_features import digest
from run_pilot import ROOT

EVALUATION=None;FD=None;ENGINES=None
def init():
    global EVALUATION,FD,ENGINES
    EVALUATION=json.loads((ROOT/'pipeline_v4/evaluation_features.json').read_text());FD=sqlite3.connect(f'file:{(OUT/"features.sqlite").as_posix()}?mode=ro',uri=True,timeout=120)
    ENGINES={rep:engine(rep) for rep in ('ca','cb','sc','tip','dual')}

def compute(job):
    kind,m,target,baseline=job;c=EVALUATION[target] if kind=='original' else unpack(FD.execute('SELECT payload FROM chains WHERE target=?',(target,)).fetchone()[0]);r=search(m,c)
    if r['status']=='unresolved':
        first=r['seconds'];r=search(m,c,timeout=30,node_budget=2000000);r['seconds']+=first;r['retried']=True
    validate(m,c,r);different=None
    if baseline['status'] in ('match','no_match','unusable_coordinates'):
        if baseline['status']!=r['status'] or baseline['indices']!=r['indices'] or (r['status']=='match' and abs(baseline['lrmsd']-r['lrmsd'])>1e-9):different={'kind':kind,'motif':m['motif'],'representation':m['representation'],'target':target,'baseline':baseline,'planar':r}
    key=digest([ENGINES[m['representation']],m['model_hash'],digest(geometry_feature(c,m['representation']))])
    return kind,{**baseline,**r,'key':key,'model_hash':m['model_hash'],'motif':m['motif'],'representation':m['representation'],'target':target},different

def main():
    models=json.loads((ROOT/'pipeline_v4/models.json').read_text());by={(m['motif'],m['representation']):m for m in models};original=[json.loads(s) for s in (ROOT/'pipeline_v4/evaluation_results.jsonl').read_text().splitlines()];jobs=[('original',by[r['motif'],r['representation']],r['target'],r) for r in original]
    db=sqlite3.connect(OUT/'reference_cache.sqlite',timeout=120);targets=[]
    for lo,hi in [(0,150),(150,300),(300,600),(600,10000)]:
        tt=[r[0] for r in db.execute('SELECT target FROM chain_info WHERE length>=? AND length<?',(lo,hi))];tt=sorted(tt,key=lambda t:digest(['seed-backend-reference-check-614',t]));targets.extend(tt[:32])
    expected_old={rep:old_engine(rep) for rep in ('ca','cb','sc','tip','dual')}
    for target in targets:
        for m in models:
            row=db.execute('SELECT engine,result FROM results WHERE model=? AND target=?',(m['model_hash'],target)).fetchone();assert row and row[0]==expected_old[m['representation']];jobs.append(('reference',m,target,json.loads(row[1])))
    folder=OUT/'kernel_checks';folder.mkdir(exist_ok=True);save(folder/'validation_selection.json',{'targets':targets,'policy':'up to32 deterministic identity-hash selected completed reference chains per length stratum; no score-based selection'})
    rows=[];diffs=[];counts=Counter();started=time.time()
    with ProcessPoolExecutor(4,initializer=init) as pool:
        for i,(kind,r,diff) in enumerate(pool.map(compute,jobs,chunksize=8),1):
            counts[kind]+=1
            if kind=='original':rows.append(r)
            if diff:diffs.append(diff)
            if i%1000==0:print('Planar backend full validation',i,'/',len(jobs),flush=True)
    (folder/'evaluation_planar_results.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in rows));summary={'compared':dict(counts),'different_resolved_outputs':len(diffs),'differences':diffs,'tolerance_lrmsd':1e-9,'engine_keys':{rep:engine(rep) for rep in ('ca','cb','sc','tip','dual')},
        'elapsed_seconds':time.time()-started,'scope':'identical MA labels, ordering, top-k, vicinity, node/time budgets, typed-residue constraints; only the three-point seed fitting formula changes; all successful outputs independently validated with full 3D SVD'}
    save(folder/'validation.json',summary);print(summary if not diffs else {k:v for k,v in summary.items() if k!='differences'},flush=True)
    assert not diffs,'Do not adopt a backend with unresolved numerical/search differences'
if __name__=='__main__':main()
