"""Exhaust every inventoried chain, retaining inclusive + filtered backgrounds."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
import json,sqlite3,time,hashlib,argparse
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from Bio.Align import PairwiseAligner
from allchain_inventory import OUT
from run_pilot import DATA,ROOT
from ma_baseline import read_ca
from fast_ma import search_fast

MOTIFS=None;MAJOR_SEQS=None


@lru_cache(maxsize=50000)
def similarity(a,b):
    alg=PairwiseAligner(mode='global',match_score=2,mismatch_score=-1,open_gap_score=-8,extend_gap_score=-.5)
    aligned=alg.align(a,b)[0];identical=0;total=0
    for xa,xb in zip(*aligned.aligned):
        for i,j in zip(range(*xa),range(*xb)):total+=1;identical+=a[i]==b[j]
    return identical/max(1,total),total/len(a)


def initialize():
    global MOTIFS,MAJOR_SEQS
    MOTIFS=json.loads((OUT/'motifs.json').read_text())
    MAJOR_SEQS=[''.join(r['label'] for r in read_ca(DATA/(m['id'][:4]+'.cif.gz'),m['chain'])) for m in MOTIFS]
    x=np.array([r['xyz'] for r in MOTIFS[0]['residues']]);labels=[r['label'] for r in MOTIFS[0]['residues']]
    search_fast(x,[{s} for s in labels],x,labels,timeout=1000)


def process_entry(job):
    entry,chains=job;output=[]
    for target,n,labels,blob in chains:
        y=np.frombuffer(blob,dtype='<f8').reshape((-1,3))
        for m,major in zip(MOTIFS,MAJOR_SEQS):
            if n==0:
                output.append((target,m['id'],'unusable_coordinates',None,0.,0,0,None,None,0,0,'null'))
                continue
            identity,coverage=similarity(major,labels)
            x=np.array([r['xyz'] for r in m['residues']]);allowed=[{r['label']} for r in m['residues']]
            try:
                result=search_fast(x,allowed,y,labels);retried=result['status']=='unresolved'
                if retried:result=search_fast(x,allowed,y,labels,timeout=30.,node_budget=2000000)
                output.append((target,m['id'],result['status'],result['lrmsd'],result['seconds'],result['nodes'],result['seeds'],
                               identity,coverage,int(identity>=.3 and coverage>=.7),int(retried),json.dumps(result['indices'])))
            except Exception as exc:
                output.append((target,m['id'],'error',None,0.,0,0,identity,coverage,int(identity>=.3 and coverage>=.7),0,json.dumps(str(exc))))
    return entry,output


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--workers',type=int,default=10);args=ap.parse_args()
    motif_source=ROOT/'study/motifs.json'
    expected=motif_source.read_bytes();destination=OUT/'motifs.json'
    if destination.exists() and destination.read_bytes()!=expected:raise RuntimeError('Frozen motif mismatch; use a new run directory')
    destination.write_bytes(expected)
    db=sqlite3.connect(OUT/'chains.sqlite')
    db.execute('CREATE INDEX IF NOT EXISTS chains_entry_idx ON chains(entry)')
    db.execute('CREATE TABLE IF NOT EXISTS results(target TEXT,motif TEXT,status TEXT,lrmsd REAL,seconds REAL,nodes INTEGER,seeds INTEGER,identity REAL,coverage REAL,homolog INTEGER,retried INTEGER,indices_json TEXT,PRIMARY KEY(target,motif))')
    db.execute('CREATE TABLE IF NOT EXISTS completed(entry TEXT PRIMARY KEY)')
    done={r[0] for r in db.execute('SELECT entry FROM completed')}
    entries=[r[0] for r in db.execute('SELECT DISTINCT entry FROM chains ORDER BY entry')]
    config={'reference':'all files, all deposited protein chains, all models; inclusive raw background',
            'homologs':'retained in primary analysis; flagged for secondary nonhomolog analysis',
            'source_files':17121,'chains':db.execute('SELECT COUNT(*) FROM chains').fetchone()[0],
            'motif_sha256':hashlib.sha256(expected).hexdigest(),'epsilon':3,'k':30,'vicinity':6,
            'first_budget':50000,'retry_budget':2000000,'retry_timeout':30,'workers':args.workers}
    (OUT/'configuration.json').write_text(json.dumps(config,indent=2))
    def jobs():
        for entry in entries:
            if entry not in done:
                yield entry,db.execute('SELECT target,n,labels,xyz FROM chains WHERE entry=? ORDER BY target',(entry,)).fetchall()
    start=time.time();base_count=db.execute('SELECT COUNT(*) FROM results').fetchone()[0]
    def progress(state):
        counts=dict(db.execute('SELECT status,COUNT(*) FROM results GROUP BY status').fetchall())
        report={'state':state,'completed_entries':db.execute('SELECT COUNT(*) FROM completed').fetchone()[0],
                'total_entries':len(entries),'results':sum(counts.values()),'expected_results':config['chains']*12,
                'counts':counts,'elapsed_this_run_seconds':round(time.time()-start,1),'pid':os.getpid()}
        tmp=OUT/'progress.tmp';tmp.write_text(json.dumps(report,indent=2));os.replace(tmp,OUT/'progress.json')
        return report
    progress('running')
    with ProcessPoolExecutor(args.workers,initializer=initialize) as pool:
        for i,(entry,results) in enumerate(pool.map(process_entry,jobs(),chunksize=1)):
            db.executemany('INSERT OR REPLACE INTO results VALUES (?,?,?,?,?,?,?,?,?,?,?,?)',results)
            db.execute('INSERT OR REPLACE INTO completed VALUES (?)',(entry,))
            if (i+1)%100==0:
                db.commit();r=progress('running');print(f"{r['completed_entries']}/{len(entries)} entries; {r['results']}/{r['expected_results']} motif-chain results; {r['elapsed_this_run_seconds']}s",flush=True)
    db.commit();print(json.dumps(progress('complete'),indent=2),flush=True);db.close()


if __name__=='__main__':main()
