"""Every frozen motif/representation against every protein chain/model; resumable."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import sqlite3,json,time,itertools,argparse
from concurrent.futures import ProcessPoolExecutor,wait,FIRST_COMPLETED
from pathlib import Path
import numpy as np
from v5_features import OUT,unpack
from v4_run import validate,geometry_feature
from v5_backend import engine,search
from v3_features import digest
from run_pilot import ROOT

MODELS=None;CACHE=None;ENGINES=None
def init():
    global MODELS,CACHE,ENGINES
    MODELS=json.loads((ROOT/'pipeline_v4/models.json').read_text());CACHE=sqlite3.connect(f'file:{(OUT/"reference_cache.sqlite").as_posix()}?mode=ro',uri=True,timeout=120)
    CACHE.execute('PRAGMA cache_size=-16384')
    ENGINES={rep:engine(rep) for rep in ('ca','cb','sc','tip','dual')}
    # Exclude first-call compilation from recorded search durations/budgets.
    eval_features=json.loads((ROOT/'pipeline_v4/evaluation_features.json').read_text());c=eval_features[MODELS[0]['source']]
    for rep in ('ca','dual'):
        m=next(m for m in MODELS if m['representation']==rep);search(m,c,timeout=1000,node_budget=100)

def compute(job):
    target,payload=job;c=unpack(payload);results=[];hits=0;new_count=0
    feature_keys={rep:digest(geometry_feature(c,rep)) for rep in ENGINES}
    for m in MODELS:
        rep=m['representation'];key=digest([ENGINES[rep],m['model_hash'],feature_keys[rep]])
        old=CACHE.execute('SELECT geometry,engine,result FROM results WHERE model=? AND target=?',(m['model_hash'],target)).fetchone()
        if old and old[0]==feature_keys[rep] and old[1]==ENGINES[rep] and json.loads(old[2])['status'] in ('match','no_match','unusable_coordinates'):hits+=1;continue
        legacy=CACHE.execute('SELECT result FROM cache WHERE key=?',(key,)).fetchone()
        if legacy and json.loads(legacy[0])['status'] in ('match','no_match','unusable_coordinates'):
            results.append((m['model_hash'],target,feature_keys[rep],ENGINES[rep],legacy[0]));hits+=1;continue
        r=search(m,c)
        new_count+=1
        if r['status']=='unresolved':
            first=r['seconds'];r=search(m,c,timeout=30,node_budget=2000000);r['seconds']+=first;r['retried']=True
        validate(m,c,r);results.append((m['model_hash'],target,feature_keys[rep],ENGINES[rep],json.dumps(r)))
    info=(target,c['entry'],c['stratum'],len(c['residues']),'s'+__import__('hashlib').sha256(''.join(a if a in 'ACDEFGHIKLMNPQRSTVWY' else 'X' for a in c['canonical']).encode()).hexdigest(),json.dumps(feature_keys),sum(r['label']!='G' and not r['complete'] for r in c['residues']))
    return target,results,hits,info,new_count

def main():
    from v3_environment import verify_environment
    verify_environment();ap=argparse.ArgumentParser();ap.add_argument('--workers',type=int,default=16);ap.add_argument('--pilot',type=int,default=0);ap.add_argument('--reuse-unresolved',action='store_true');args=ap.parse_args()
    models=json.loads((ROOT/'pipeline_v4/models.json').read_text());fd=sqlite3.connect(OUT/'features.sqlite',timeout=120);db=sqlite3.connect(OUT/'reference_cache.sqlite',timeout=120)
    db.execute('PRAGMA journal_mode=WAL');db.execute('PRAGMA synchronous=NORMAL');db.execute('PRAGMA cache_size=-131072');db.execute('PRAGMA wal_autocheckpoint=20000')
    db.execute('CREATE TABLE IF NOT EXISTS cache(key TEXT PRIMARY KEY,model TEXT,target TEXT,result TEXT)')
    db.execute('CREATE TABLE IF NOT EXISTS results(model TEXT,target TEXT,geometry TEXT,engine TEXT,result TEXT,PRIMARY KEY(model,target)) WITHOUT ROWID')
    db.execute('CREATE TABLE IF NOT EXISTS completed(target TEXT PRIMARY KEY,signature TEXT)');db.execute('CREATE INDEX IF NOT EXISTS model_cache ON cache(model)');db.commit()
    db.execute('CREATE TABLE IF NOT EXISTS chain_info(target TEXT PRIMARY KEY,entry TEXT,stratum TEXT,length INTEGER,sequence_id TEXT,geometry_hashes TEXT,missing_nongly INTEGER)');db.commit()
    signature=digest([[m['model_hash'],engine(m['representation'])] for m in models]);info=fd.execute('SELECT target,feature_hash FROM chains ORDER BY target').fetchall()
    if args.pilot:
        rng=np.random.default_rng(5831);indices=sorted(rng.choice(len(info),min(args.pilot,len(info)),replace=False));info=[info[i] for i in indices]
    else:assert len(info)==64602,'Wait for the complete reference feature inventory before full traversal'
    done=hits=computed=0;start=time.time();pending_targets=[]
    for target,fh in info:
        found=db.execute('SELECT signature FROM completed WHERE target=?',(target,)).fetchone()
        expected=digest([signature,fh])
        if found and found[0]==expected and db.execute('SELECT 1 FROM chain_info WHERE target=?',(target,)).fetchone():hits+=len(models);done+=1
        else:pending_targets.append((target,expected))
    def jobs():
        for target,_ in pending_targets:yield target,fd.execute('SELECT payload FROM chains WHERE target=?',(target,)).fetchone()[0]
    expected_by=dict(pending_targets)
    def progress(state):
        r={'state':state,'chain_models_done':done,'chain_models_total':len(info),'logical_model_chain_tasks':len(info)*len(models),'computed_geometry_results':computed,'cached_logical_tasks':hits,
            'elapsed_seconds':round(time.time()-start,1),'models':len(models),'signature':signature,'pilot':args.pilot}
        p=OUT/('pilot_progress.json' if args.pilot else 'reference_progress.json');temp=p.with_suffix('.tmp');temp.write_text(json.dumps(r,indent=2));temp.replace(p);return r
    progress('running')
    iterator=iter(jobs())
    with ProcessPoolExecutor(args.workers,initializer=init) as pool:
        pending={pool.submit(compute,j) for j in itertools.islice(iterator,args.workers*2)}
        while pending:
            finished,pending=wait(pending,return_when=FIRST_COMPLETED)
            for f in finished:
                target,rows,ch,ci,new_count=f.result()
                db.executemany("INSERT INTO results VALUES (?,?,?,?,?) ON CONFLICT(model,target) DO UPDATE SET result=excluded.result,geometry=excluded.geometry,engine=excluded.engine WHERE results.geometry!=excluded.geometry OR results.engine!=excluded.engine OR json_extract(results.result,'$.status') NOT IN ('match','no_match','unusable_coordinates') OR json_extract(excluded.result,'$.status') IN ('match','no_match','unusable_coordinates')",rows)
                db.execute('INSERT OR REPLACE INTO chain_info VALUES (?,?,?,?,?,?,?)',ci);computed+=new_count;hits+=ch;done+=1
                # All statuses, including budget-limited outcomes, remain in
                # a completed traversal. Their uncertainty is retained in p bounds.
                db.execute('INSERT OR REPLACE INTO completed VALUES (?,?)',(target,expected_by[target]))
                if done%200==0:db.commit();print(progress('running'),flush=True)
                job=next(iterator,None)
                if job is not None:pending.add(pool.submit(compute,job))
    db.commit();r=progress('complete');(OUT/('reference_pilot.json' if args.pilot else 'reference_run.json')).write_text(json.dumps(r,indent=2));print(r,flush=True)

if __name__=='__main__':main()
