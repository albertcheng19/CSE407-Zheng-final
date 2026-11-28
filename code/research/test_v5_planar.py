"""Independent numerical and semantic checks for analytical seed fitting."""
import numpy as np
from pathlib import Path
from fast_ma import fit
from v5_planar_seed import seed_fit

def test_planar_seed_matches_3d_svd_including_degenerate_triangles():
    rng=np.random.default_rng(614);pairs=[(rng.normal(size=(3,3))*10,rng.normal(size=(3,3))*10) for _ in range(200)]
    pairs.extend([(np.zeros((3,3)),rng.normal(size=(3,3))),
        (np.array([[0.,0,0],[1,0,0],[2,0,0]]),rng.normal(size=(3,3))),
        (rng.normal(size=(3,3)),np.array([[0.,0,0],[1,0,0],[2,0,0]])),
        (np.array([[0.,0,0],[0,0,0],[2,1,0]]),rng.normal(size=(3,3)))])
    for x,y in pairs:
        _,_,r,e=fit(x,y);rr,ee=seed_fit(x,y)
        assert abs(r-rr)<1e-10 and np.allclose(e,ee,atol=1e-10,rtol=0)

def test_generated_kernels_change_only_the_three_point_seed_fitting_formula():
    root=Path(__file__).parent
    for old,new in [('fast_ma.py','v5_fast_planar.py'),('v4_dual.py','v5_dual_planar.py')]:
        text=(root/new).read_text().replace('\nfrom v5_planar_seed import triangle_coordinates,seed_fit_precomputed','',1).replace('    p3,okp=triangle_coordinates(x[:3])\n','',1).replace('rmsd,errors=seed_fit_precomputed(p3,okp,x[:3],y[ids])','_,_,rmsd,errors=fit(x[:3],y[ids])',1)
        assert text==(root/old).read_text()

def test_planar_seeds_do_not_permit_a_reflected_tetrahedron():
    from v5_fast_planar import search_fast
    x=np.array([[0.,0,0],[2,0,0],[0,3,0],[0,0,4]]);y=x.copy();y[:,2]*=-1
    result=search_fast(x,[['A'],['C'],['D'],['E']],y,['A','C','D','E'],epsilon=.01,k=30,timeout=1000)
    assert result['status']=='no_match'

def test_accelerated_dual_still_binds_points_to_the_same_residue():
    from v5_dual_planar import search_dual
    ca=np.array([[0.,0,0],[2,0,0],[0,3,0]]);sc=ca+np.array([.1,.2,.3])
    result=search_dual(ca,sc,[['A'],['C'],['D']],ca,sc[[1,2,0]],['A','C','D'],epsilon=.01,k=30,timeout=1000)
    assert result['status']=='no_match'
