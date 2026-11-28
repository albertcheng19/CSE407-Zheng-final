"""Bounded parallel full-union experiments with content/engine keyed cache."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import sqlite3,json,time,hashlib,itertools,argparse,importlib.metadata
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,wait,FIRST_COMPLETED
import numpy as np
from v3_features import OUT,digest
from fast_ma import search_fast

MODELS=None;CACHE=None;ENGINE=None


def engine_key():
    import fast_ma
    return digest({'code':hashlib.sha256(Path(fast_ma.__file__).read_bytes()).hexdigest(),
                   'numpy':np.__version__,'numba':importlib.metadata.version('numba'),
                   'epsilon':3.,'k':30,'V':6.,'first_nodes':50000,'retry_nodes':2000000,'first_time':5.,'retry_time':30.})


def init():
    global MODELS,CACHE,ENGINE
    MODELS=json.loads((OUT/'models.json').read_text());ENGINE=engine_key()
    CACHE=sqlite3.connect(f'file:{(OUT/"cache.sqlite").as_posix()}?mode=ro',uri=True,timeout=60)
    x=np.array(MODELS[0]['points']);search_fast(x,MODELS[0]['allowed'],x,[v[0] for v in MODELS[0]['allowed']],timeout=1000)


def compute(job):
    entry,features,evaluation=job;out=[];hits=0
    unique={}
    for m in MODELS:
        if evaluation or m['config'] in ('legacy_CA','hybrid_CA','hybrid_SC'):unique[m['model_hash']]=m
    for c,fh in features:
        rs=c['residues'];labels=[r['label'] for r in rs]
        for mh,m in unique.items():
            rep=m['representation'];key=digest([ENGINE,mh,fh])
            cached=CACHE.execute('SELECT result FROM cache WHERE key=?',(key,)).fetchone()
            if cached and json.loads(cached[0])['status'] in ('match','no_match','unusable_coordinates'):
                hits+=1;continue
            if not rs:result={'status':'unusable_coordinates','lrmsd':None,'indices':None,'seconds':0.,'nodes':0,'seeds':0}
            else:
                y=np.array([r[rep] for r in rs]);x=np.array(m['points'])
                try:
                    result=search_fast(x,m['allowed'],y,labels)
                    retry=result['status']=='unresolved';first_seconds=result['seconds']
                    if retry:
                        result=search_fast(x,m['allowed'],y,labels,timeout=30,node_budget=2000000)
                        result['seconds']+=first_seconds
                    result['retried']=retry
                    result['fallback_target_total']=sum(r['fallback'] for r in rs) if rep=='sc' else 0
                    result['fallback_matched']=sum(rs[i]['fallback'] for i in result['indices']) if rep=='sc' and result['indices'] else 0
                except Exception as e:result={'status':'error','error':str(e),'lrmsd':None,'indices':None,'seconds':0.}
            out.append((key,ENGINE,mh,fh,c['target'],rep,json.dumps(result)))
    return entry,out,hits,len(features)*len(unique)


def main():
    from v3_environment import verify_environment
    verify_environment()
    ap=argparse.ArgumentParser();ap.add_argument('--evaluation-only',action='store_true');ap.add_argument('--workers',type=int,default=10);args=ap.parse_args()
    features=sqlite3.connect(OUT/'features.sqlite');cache=sqlite3.connect(OUT/'cache.sqlite',timeout=60)
    cache.execute('PRAGMA journal_mode=WAL');cache.execute('PRAGMA synchronous=NORMAL')
    cache.execute('CREATE TABLE IF NOT EXISTS cache(key TEXT PRIMARY KEY,engine TEXT,model_hash TEXT,feature_hash TEXT,target TEXT,representation TEXT,result TEXT)')
    cache.execute('CREATE INDEX IF NOT EXISTS cache_model ON cache(model_hash,engine)');cache.commit()
    evaluation_features=json.loads((OUT/'evaluation_features.json').read_text()) if args.evaluation_only else None
    entries=sorted({(c['entry'],'evaluation') for c in evaluation_features.values()}) if args.evaluation_only else features.execute('SELECT DISTINCT entry,stratum FROM chains ORDER BY stratum,entry').fetchall()
    engine=engine_key();models=json.loads((OUT/'models.json').read_text());start=time.time();computed=hits=tasks=done=0
    def jobs():
        for entry,stratum in entries:
            if evaluation_features is not None:records=[(c,digest(c)) for c in evaluation_features.values() if c['entry']==entry]
            else:records=[(json.loads(p),fh) for p,fh in features.execute('SELECT payload,feature_hash FROM chains WHERE entry=? AND stratum=? ORDER BY target',(entry,stratum))]
            yield entry,records,stratum=='evaluation'
    def progress(state):
        r={'state':state,'entries_done':done,'entries_total':len(entries),'computed':computed,'cache_hits':hits,'requested_unique_model_chain_tasks':tasks,
           'engine':engine,'evaluation_only':args.evaluation_only,'elapsed_seconds':round(time.time()-start,1)}
        tmp=OUT/'run_progress.tmp';tmp.write_text(json.dumps(r,indent=2));os.replace(tmp,OUT/'run_progress.json');return r
    progress('running')
    with ProcessPoolExecutor(args.workers,initializer=init) as pool:
        iterator=iter(jobs());pending={pool.submit(compute,j) for j in itertools.islice(iterator,24)}
        while pending:
            finished,pending=wait(pending,return_when=FIRST_COMPLETED)
            for future in finished:
                entry,rows,ch,ct=future.result();computed+=len(rows);hits+=ch;tasks+=ct;done+=1
                cache.executemany('INSERT INTO cache VALUES (?,?,?,?,?,?,?) ON CONFLICT(key) DO UPDATE SET result=excluded.result',rows)
                if done%100==0:
                    cache.commit();print(progress('running'),flush=True)
                job=next(iterator,None)
                if job is not None:pending.add(pool.submit(compute,job))
    cache.commit();report=progress('complete');(OUT/('evaluation_run.json' if args.evaluation_only else 'full_run.json')).write_text(json.dumps(report,indent=2))
    print(report,flush=True);features.close();cache.close()


if __name__=='__main__':main()
