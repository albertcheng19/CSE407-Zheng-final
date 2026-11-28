"""Fresh sequential interleaved timings; cached search durations never used."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import json,time,hashlib,platform
import numpy as np
from v4_run import search,validate,REPS,engine
from v4_features import OUT
from v3_features import digest
from run_pilot import ROOT

def main():
    features=json.loads((OUT/'evaluation_features.json').read_text());models=json.loads((OUT/'models.json').read_text());tasks=json.loads((OUT/'tasks.json').read_text())
    families=json.loads((ROOT/'data/families.json').read_text());mids=[f['major'] for f in families];by={(m['motif'],m['representation']):m for m in models}
    selected=[]
    for fam in families:
        mid=fam['major'];other=sorted([t for t in tasks if t['motif']==mid and t['representation']=='ca' and t['identifier'] not in fam['minors']],key=lambda t:(len(features[t['target']]['residues']),t['identifier']))
        # One HP plus short/median/long NHP; chosen by identity and length only.
        ids=[fam['minors'][0]]+[other[i]['identifier'] for i in (0,len(other)//2,-1)]
        selected.extend((mid,next(t['target'] for t in tasks if t['motif']==mid and t['identifier']==identifier)) for identifier in ids)
    key=digest([[(m['model_hash'],engine(m['representation'])) for m in models],[(mid,t,digest(features[t])) for mid,t in selected],hashlib.sha256((ROOT/'v4_benchmark.py').read_bytes()).hexdigest(),platform.platform(),platform.processor(),'3-fresh-sequential-interleaved-repetitions-v1'])
    path=OUT/'benchmark.json'
    if path.exists() and json.loads(path.read_text()).get('key')==key:print('Fresh benchmark artifact unchanged; reusing measured artifact without claiming a new timing run',flush=True);return
    for rep in REPS:
        m=by[mids[0],rep];search(m,features[selected[0][1]],timeout=1000,node_budget=50000)
    rng=np.random.default_rng(9921);rows=[];started=time.perf_counter()
    for repeat in range(3):
        pairs=list(selected);rng.shuffle(pairs)
        for mid,target in pairs:
            reps=list(REPS);rng.shuffle(reps)
            for rep in reps:
                m=by[mid,rep];c=features[target];start=time.perf_counter();result=search(m,c);first_status=result['status'];first_nodes=result['nodes']
                if first_status=='unresolved':
                    result=search(m,c,timeout=30,node_budget=2000000);result['nodes']+=first_nodes
                duration=time.perf_counter()-start;validate(m,c,result)
                rows.append({'repeat':repeat,'motif':mid,'representation':rep,'target':target,'residues':len(c['residues']),'motif_points':len(m['points'])*(2 if rep=='dual' else 1),
                    'duration_seconds':duration,'status':result['status'],'first_status':first_status,'nodes':result['nodes'],'seeds':result['seeds']})
        print('Fresh benchmark repetition',repeat+1,'/3',flush=True)
    summaries={}
    for rep in REPS:
        rr=[r for r in rows if r['representation']==rep];dur=np.array([r['duration_seconds'] for r in rr]);summaries[rep]={'searches':len(rr),'median_seconds':float(np.median(dur)),'p95_seconds':float(np.quantile(dur,.95)),
            'median_nodes':float(np.median([r['nodes'] for r in rr])),'first_budget_exhausted':sum(r['first_status']=='unresolved' for r in rr),'unresolved':sum(r['status']=='unresolved' for r in rr)}
    relative={}
    for rep in REPS[1:]:
        ratios=[]
        for mid,target in selected:
            baseline=np.median([r['duration_seconds'] for r in rows if (r['motif'],r['target'],r['representation'])==(mid,target,'ca')])
            alt=np.median([r['duration_seconds'] for r in rows if (r['motif'],r['target'],r['representation'])==(mid,target,rep)]);ratios.append(alt/baseline)
        relative[rep]={'median_pair_ratio_vs_CA':float(np.median(ratios)),'p95_pair_ratio':float(np.quantile(ratios,.95))}
    report={'key':key,'mode':'one sequential process, numeric threads1, all representations warmed; interleaved randomized condition order; 3 repeats; NO result cache lookups',
        'scope':'48 motif-target pairs from original small targets; not full-PDB chain-length scaling and not GH comparison','elapsed_seconds':time.perf_counter()-started,
        'platform':platform.platform(),'summary':summaries,'paired_ratios':relative,'records':rows}
    path.write_text(json.dumps(report,indent=2));print(summaries,flush=True)

if __name__=='__main__':main()
