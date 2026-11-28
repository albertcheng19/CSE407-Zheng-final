"""Fresh, sequential, interleaved timings on metadata-selected reference chains."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import json,sqlite3,time,platform
from collections import defaultdict
import numpy as np
from v5_features import OUT,unpack
from v5_matrix import load,save,sha,REPS
from v4_run import validate
from v5_backend import search,engine
from v3_features import digest
from run_pilot import ROOT

def main():
    z,manifest=load();info=json.loads((OUT/'chain_inventory.json').read_text());models=manifest['models'];families=sorted({m['motif'] for m in models});chosen=[]
    for mid in families:
        for lo,hi in [(80,150),(150,300),(300,600),(600,1000)]:
            eligible=[r for r in info if lo<=r['length']<hi and '/model1/' in r['target'] and r['entry']!=mid[:4].upper()]
            # Random-looking but deterministic selection depends only on identity
            # and chain length. Search outcomes and timings are never consulted.
            r=min(eligible,key=lambda r:digest([mid,r['target'],'runtime-selection-705']))
            chosen.append({'motif':mid,'target':r['target'],'length_bin':[lo,hi],'length':r['length']})
    key=digest([manifest['matrix_sha256'],chosen,sha(__import__('pathlib').Path(__file__)),platform.platform()]);path=OUT/'benchmark.json'
    if path.exists() and json.loads(path.read_text()).get('key')==key:print('Verified fresh benchmark artifact reused',flush=True);return
    save(OUT/'benchmark_selection.json',chosen);db=sqlite3.connect(OUT/'features.sqlite');features={r['target']:unpack(db.execute('SELECT payload FROM chains WHERE target=?',(r['target'],)).fetchone()[0]) for r in chosen};by={(m['motif'],m['representation']):m for m in models}
    for rep in REPS:
        r=chosen[0];search(by[r['motif'],rep],features[r['target']],timeout=1000,node_budget=100)
    rng=np.random.default_rng(705);rows=[]
    for repeat in range(3):
        order=list(chosen);rng.shuffle(order)
        for r in order:
            reps=list(REPS);rng.shuffle(reps)
            for rep in reps:
                model=by[r['motif'],rep];c=features[r['target']];started=time.perf_counter();result=search(model,c);first=result['status'];nodes=result['nodes']
                if first=='unresolved':
                    result=search(model,c,timeout=30,node_budget=2000000);result['nodes']+=nodes
                elapsed=time.perf_counter()-started;validate(model,c,result)
                rows.append({**r,'representation':rep,'repeat':repeat,'seconds':elapsed,'status':result['status'],'first_status':first,'nodes':result['nodes'],'seeds':result['seeds']})
        print('Fresh full-reference length benchmark repeat',repeat+1,'/3',flush=True)
    summary=[]
    for rep in REPS:
        for lo,hi in [(80,150),(150,300),(300,600),(600,1000)]:
            rr=[r for r in rows if r['representation']==rep and r['length_bin']==[lo,hi]]
            summary.append({'representation':rep,'length_bin':[lo,hi],'n':len(rr),'median_seconds':float(np.median([r['seconds'] for r in rr])),
                'p95_seconds':float(np.quantile([r['seconds'] for r in rr],.95)),'initial_exhausted':sum(r['first_status']=='unresolved' for r in rr),'unresolved':sum(r['status']=='unresolved' for r in rr)})
    ratios={}
    for rep in REPS[1:]:
        values=[]
        for r in chosen:
            median=lambda rr:float(np.median([q['seconds'] for q in rows if (q['motif'],q['target'],q['representation'])==(r['motif'],r['target'],rr)]))
            values.append(median(rep)/median('ca'))
        ratios[rep]={'median_paired_ratio':float(np.median(values)),'p95_paired_ratio':float(np.quantile(values,.95))}
    save(path,{'key':key,'records':rows,'summary':summary,'paired_ratios':ratios,'protocol':'48 metadata-selected motif-target pairs, four chain-length strata; five representations; three randomized interleaved repeats in one warmed process, numerical threads1; fresh search plus retries, no result-cache reads',
        'platform':platform.platform(),'inference':'descriptive timings on this selected set, not a complexity exponent or independent GH speed comparison; unresolved times are budget-censored, retained'})
if __name__=='__main__':main()
