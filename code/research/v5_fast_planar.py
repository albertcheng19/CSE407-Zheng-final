"""Numba acceleration of the existing, frozen CA Match Augmentation search."""
import time
from v5_planar_seed import triangle_coordinates,seed_fit_precomputed
import numpy as np
from numba import njit, objmode


@njit(cache=True)
def fit(x,y):
    m=len(x);xc=np.zeros(3);yc=np.zeros(3)
    for i in range(m):xc+=x[i];yc+=y[i]
    xc/=m;yc/=m
    u,_,vt=np.linalg.svd((x-xc).T@(y-yc))
    d=np.eye(3);d[2,2]=np.linalg.det(u@vt)
    r=u@d@vt;t=yc-xc@r
    residual=np.sqrt(np.sum((x@r+t-y)**2,axis=1))
    return r,t,np.sqrt(np.sum(residual**2)/m),residual


@njit(cache=True)
def distance(a,b):return np.sqrt(np.sum((a-b)**2))


@njit(cache=True)
def earlier(a,b):
    for i in range(len(a)):
        if a[i]!=b[i]:return a[i]<b[i]
    return False


@njit(cache=True)
def core(x,allowed,y,labels,epsilon,k,vicinity,node_budget,deadline):
    m=len(x);n=len(y);seeds=np.full((k,3),-1,np.int64);rmsds=np.full(k,np.inf)
    ns=0;nodes=0;unresolved=False
    d01=distance(x[0],x[1]);d02=distance(x[0],x[2]);d12=distance(x[1],x[2])
    p3,okp=triangle_coordinates(x[:3])
    aa=np.flatnonzero(allowed[0,labels]);bb=np.flatnonzero(allowed[1,labels]);cc=np.flatnonzero(allowed[2,labels])
    for a in aa:
        for b in bb:
            if a==b or abs(distance(y[a],y[b])-d01)>2*epsilon:continue
            for c in cc:
                if distance(y[a],y[c])>d02+2*epsilon:continue
                nodes+=1
                if nodes>node_budget:unresolved=True;break
                if nodes%1024==0:
                    with objmode(now='float64'):now=time.perf_counter()
                    if now>deadline:unresolved=True;break
                if c==a or c==b or abs(distance(y[a],y[c])-d02)>2*epsilon or abs(distance(y[b],y[c])-d12)>2*epsilon:continue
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
    stack=[(np.full(m,-1,np.int64),0)]
    stack.pop()
    # Seed traversal order does not affect the final optimum if resolved.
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
        for j in range(n-1,-1,-1):
            if not allowed[depth,labels[j]] or j in ids[:depth] or distance(pos,y[j])>vicinity:continue
            ext=ids.copy();ext[depth]=j
            _,_,_,err=fit(x[:depth+1],y[ext[:depth+1]])
            if err[-1]<epsilon:stack.append((ext,depth+1))
    return best_rmsd,best,nodes,ns,unresolved


def search_fast(source,allowed,target,labels,epsilon=3.,k=30,vicinity=6.,timeout=5.,node_budget=50000):
    start=time.perf_counter()
    x=np.asarray(source,dtype=np.float64);y=np.asarray(target,dtype=np.float64)
    if len(y)<len(x):return dict(status='no_match',lrmsd=None,indices=None,seconds=time.perf_counter()-start,nodes=0,seeds=0)
    compatible=np.zeros((len(x),256),dtype=np.bool_)
    for i,values in enumerate(allowed):
        for a in values:compatible[i,ord(a)]=True
    ls=np.array([ord(a) for a in labels],dtype=np.int64)
    rmsd,indices,nodes,seeds,unresolved=core(x,compatible,y,ls,epsilon,k,vicinity,node_budget,start+timeout)
    return dict(status='unresolved' if unresolved else ('match' if np.isfinite(rmsd) else 'no_match'),
                lrmsd=float(rmsd) if np.isfinite(rmsd) else None,
                indices=indices.tolist() if np.isfinite(rmsd) else None,seconds=time.perf_counter()-start,nodes=int(nodes),seeds=int(seeds))
