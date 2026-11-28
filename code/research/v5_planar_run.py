"""Numerically equivalent seed Procrustes backend, fixed MA search semantics."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import hashlib
from pathlib import Path
from v3_features import digest
from v4_run import engine as original_engine
from v5_fast_planar import search_fast
from v5_dual_planar import search_dual

def engine(rep):
    root=Path(__file__).parent
    names=['v5_planar_run.py','v5_planar_seed.py','v5_fast_planar.py' if rep!='dual' else 'v5_dual_planar.py']
    return digest([original_engine(rep),{n:hashlib.sha256((root/n).read_bytes()).hexdigest() for n in names},'exact-planar-three-point-fit; augmentation-and-search-policy-unchanged'])

def search(m,c,timeout=5.,node_budget=50000):
    rs=c['residues'];labels=[r['label'] for r in rs];rep=m['representation']
    if not rs:return dict(status='unusable_coordinates',lrmsd=None,indices=None,seconds=0.,nodes=0,seeds=0)
    if rep=='dual':return search_dual(m['points'],m['secondary'],m['allowed'],[r['ca'] for r in rs],[r['sc'] for r in rs],labels,timeout=timeout,node_budget=node_budget)
    return search_fast(m['points'],m['allowed'],[r[rep] for r in rs],labels,timeout=timeout,node_budget=node_budget)
