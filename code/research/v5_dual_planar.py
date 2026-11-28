"""MA with typed points and residue-consistent paired representations."""
import time
from v5_planar_seed import triangle_coordinates,seed_fit_precomputed
import numpy as np
from numba import njit,objmode
from fast_ma import fit,distance,earlier

@njit(cache=True)
def core(x,allowed,y,labels,sg,types,epsilon,k,vicinity,node_budget,deadline):
    m=len(x);n=len(y);seeds=np.full((k,3),-1,np.int64);rmsds=np.full(k,np.inf)
    ns=0;nodes=0;unresolved=False
    d01=distance(x[0],x[1]);d02=distance(x[0],x[2]);d12=distance(x[1],x[2])
    p3,okp=triangle_coordinates(x[:3])
    aa=np.flatnonzero(allowed[0,labels]);bb=np.flatnonzero(allowed[1,labels]);cc=np.flatnonzero(allowed[2,labels])
    for a in aa:
        for b in bb:
            if a//2==b//2 or abs(distance(y[a],y[b])-d01)>2*epsilon:continue
            for c in cc:
                if distance(y[a],y[c])>d02+2*epsilon:continue
                nodes+=1
                if nodes>node_budget:unresolved=True;break
                if nodes%1024==0:
                    with objmode(now='float64'):now=time.perf_counter()
                    if now>deadline:unresolved=True;break
                if c//2==a//2 or c//2==b//2 or abs(distance(y[a],y[c])-d02)>2*epsilon or abs(distance(y[b],y[c])-d12)>2*epsilon:continue
                ids=np.array([a,b,c]);rmsd,errors=seed_fit_precomputed(p3,okp,x[:3],y[ids])
                if np.max(errors)>=epsilon:continue
                if ns<k:seeds[ns]=ids;rmsds[ns]=rmsd;ns+=1
                else:
                    worst=0
                    for q in range(1,k):
                        if rmsds[q]>rmsds[worst] or (rmsds[q]==rmsds[worst] and earlier(seeds[worst],seeds[q])):worst=q
                    if rmsd<rmsds[worst] or (rmsd==rmsds[worst] and earlier(ids,seeds[worst])):seeds[worst]=ids;rmsds[worst]=rmsd
            if unresolved:break
        if unresolved:break
    best=np.full(m,-1,np.int64);best_rmsd=np.inf
    if unresolved:return best_rmsd,best,nodes,ns,True
    stack=[(np.full(m,-1,np.int64),0)];stack.pop()
    for q in range(ns):
        ids=np.full(m,-1,np.int64);ids[:3]=seeds[q];stack.append((ids,3))
    while len(stack):
        ids,depth=stack.pop();nodes+=1
        if nodes>node_budget:unresolved=True;break
        if nodes%1024==0:
            with objmode(now='float64'):now=time.perf_counter()
            if now>deadline:unresolved=True;break
        r,t,rmsd,errors=fit(x[:depth],y[ids[:depth]])
        if depth==m:
            if np.max(errors)<epsilon and (rmsd<best_rmsd or (rmsd==best_rmsd and earlier(ids,best))):best_rmsd=rmsd;best=ids.copy()
            continue
        pos=x[depth]@r+t
        forced=-1
        for q in range(depth):
            if sg[q]==sg[depth]:forced=2*(ids[q]//2)+types[depth];break
        # A second point of an already assigned residue has exactly one legal
        # target, so avoid treating its other target atoms as free choices.
        lo=forced if forced>=0 else 0;hi=forced+1 if forced>=0 else n
        for j in range(hi-1,lo-1,-1):
            if not allowed[depth,labels[j]] or j in ids[:depth] or distance(pos,y[j])>vicinity:continue
            valid=True
            for q in range(depth):
                if (sg[q]==sg[depth])!=(ids[q]//2==j//2):valid=False;break
            if not valid:continue
            ext=ids.copy();ext[depth]=j
            _,_,_,err=fit(x[:depth+1],y[ext[:depth+1]])
            if err[-1]<epsilon:stack.append((ext,depth+1))
    return best_rmsd,best,nodes,ns,unresolved

def layout(n):
    assert n>=3
    return [(i,0) for i in range(3)]+[(i,1) for i in range(3)]+[(i,t) for i in range(3,n) for t in (0,1)]

def search_dual(ca,sc,allowed,target_ca,target_sc,labels,epsilon=3.,k=30,vicinity=6.,timeout=5.,node_budget=50000):
    start=time.perf_counter();order=layout(len(ca));sg=np.array([i for i,t in order],dtype=np.int64);types=np.array([t for i,t in order],dtype=np.int64)
    x=np.array([np.asarray(ca if t==0 else sc)[i] for i,t in order],dtype=float)
    y=np.array([[a,b] for a,b in zip(target_ca,target_sc)],dtype=float).reshape(-1,3)
    if len(target_ca)<len(ca):return dict(status='no_match',lrmsd=None,indices=None,point_indices=None,seconds=time.perf_counter()-start,nodes=0,seeds=0)
    compatible=np.zeros((len(x),256),dtype=np.bool_)
    for j,(i,t) in enumerate(order):
        for a in allowed[i]:compatible[j,ord(a)+128*t]=True
    ls=np.array([ord(a)+128*t for a in labels for t in (0,1)],dtype=np.int64)
    rmsd,ids,nodes,seeds,unresolved=core(x,compatible,y,ls,sg,types,epsilon,k,vicinity,node_budget,start+timeout)
    finite=np.isfinite(rmsd);residue_indices=None
    if finite:
        residue_indices=[int(ids[next(j for j,p in enumerate(order) if p==(i,0))]//2) for i in range(len(ca))]
    return dict(status='unresolved' if unresolved else ('match' if finite else 'no_match'),lrmsd=float(rmsd) if finite else None,
                indices=residue_indices,point_indices=ids.tolist() if finite else None,seconds=time.perf_counter()-start,nodes=int(nodes),seeds=int(seeds))
