import numpy as np
from ma_baseline import search,align
from fast_ma import search_fast,fit


def test_fit_proper_rigid_transform():
    x=np.random.default_rng(1).normal(size=(5,3));q,_=np.linalg.qr(np.random.default_rng(2).normal(size=(3,3)))
    q[:,0]*=np.linalg.det(q);y=x@q+[1,2,3]
    assert fit(x,y)[2]<1e-10
    assert np.allclose(fit(x,y)[0],align(x,y)[0])


def test_search_matches_reference_and_budget():
    # Warm compilation outside the time-limited comparison.
    x=np.random.default_rng(2).normal(size=(5,3))
    search_fast(x,[{'A'}]*5,x,['A']*5,timeout=1000)
    for seed in range(12):
        rng=np.random.default_rng(seed);x=rng.normal(size=(5,3));y=np.r_[x+rng.normal(0,.03,x.shape),rng.normal(size=(3,3))]
        labels=list('ABACDABC');allowed=[{v} for v in 'ABACD']
        a=search(x,allowed,y,labels);b=search_fast(x,allowed,y,labels)
        assert a['status']==b['status']
        assert np.isclose(a['lrmsd'],b['lrmsd'],atol=1e-10)
        assert a['indices']==b['indices']
    assert search_fast(x,allowed,y,labels,node_budget=1)['status']=='unresolved'
