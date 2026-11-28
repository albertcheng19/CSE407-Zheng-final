"""Diagnose feasible known correspondences excluded by MA heuristics."""
import json,itertools
import numpy as np
from numba import njit
from fast_ma import fit,distance,earlier
from v4_features import OUT
from v4_run import search,validate

@njit(cache=True)
def seed_rank(x,allowed,y,labels,truth):
    ids=truth[:3].copy();_,_,rr,errors=fit(x[:3],y[ids]);rank=1;valid=0
    if max(errors)>=3.:return -1,0,rr
    aa=np.flatnonzero(allowed[0,labels]);bb=np.flatnonzero(allowed[1,labels]);cc=np.flatnonzero(allowed[2,labels])
    for a in aa:
        for b in bb:
            if a==b or abs(distance(y[a],y[b])-distance(x[0],x[1]))>6.:continue
            for c in cc:
                if c==a or c==b or abs(distance(y[a],y[c])-distance(x[0],x[2]))>6. or abs(distance(y[b],y[c])-distance(x[1],x[2]))>6.:continue
                candidate=np.array([a,b,c]);_,_,v,e=fit(x[:3],y[candidate])
                if max(e)>=3.:continue
                valid+=1
                if v<rr or (v==rr and earlier(candidate,ids)):rank+=1
    return rank,valid,rr

def main():
    features=json.loads((OUT/'evaluation_features.json').read_text());models=json.loads((OUT/'models.json').read_text());truth=json.loads((OUT/'operational_truth.json').read_text())
    rows=[json.loads(s) for s in (OUT/'evaluation_results.jsonl').read_text().splitlines()];audits=[]
    for row in rows:
        if row.get('diagnosis')!='feasible_cognate_missed_or_worse':continue
        m=next(m for m in models if (m['motif'],m['representation'])==(row['motif'],row['representation']));c=features[row['target']];t=truth[row['motif']+'|'+row['identifier']];ix=t['indices'];rep=m['representation']
        x=np.array(m['points']);y=np.array([r[rep] for r in c['residues']]);labels=np.array([ord(r['label']) for r in c['residues']],dtype=np.int64);allowed=np.zeros((3,256),bool)
        for i in range(3):
            for aa in m['allowed'][i]:allowed[i,ord(aa)]=True
        rank,n,seedrmsd=seed_rank(x,allowed,y,labels,np.array(ix,dtype=np.int64));distances=[]
        for depth in range(3,len(ix)):
            r,v,_,_=fit(x[:depth],y[ix[:depth]]);distances.append(float(np.linalg.norm(x[depth]@r+v-y[ix[depth]])))
        # These are diagnostic interventions only. The frozen primary pipeline
        # remains k=30,V=6, and both changed parameters are disclosed.
        variants=[]
        from fast_ma import search_fast
        for k,V in ((300,6.),(30,9.),(300,9.)):
            result=search_fast(x,m['allowed'],y,[chr(a) for a in labels],k=k,vicinity=V,timeout=30,node_budget=2000000)
            variants.append({'k':k,'V':V,**result,'cognate':result['status']=='match' and result['indices']==ix})
        audits.append({'motif':m['motif'],'representation':rep,'target':row['identifier'],'baseline_status':row['status'],'baseline_lrmsd':row['lrmsd'],
            'cognate_lrmsd':row['cognate_lrmsd'],'cognate_seed_rank':int(rank),'valid_seeds':int(n),'cognate_seed_lrmsd':float(seedrmsd),
            'known_path_vicinity_distances':distances,'diagnostic_variants':variants})
        print('Heuristic audit',m['motif'],rep,row['identifier'],'known seed rank',rank,flush=True)
    (OUT/'heuristic_audit.json').write_text(json.dumps(audits,indent=2))

if __name__=='__main__':main()
