import numpy as np
from analyze_study import auc, holm, empirical_p, kde_model


def test_auc_direction_ties_and_failures():
    assert auc([0.1,.2],[2.,3.1])==1
    assert auc([3.1],[3.1])==.5
    assert auc([3.1],[.2])==0


def test_holm_known_adjustment():
    assert np.allclose(holm([.01,.04,.03]),[.03,.06,.06])


def test_empirical_p_retains_nonmatches_and_finite_resolution():
    assert empirical_p([1.,2.,3.1,3.1],.5)==.2
    assert empirical_p([1.,2.,3.1,3.1],1.5)==.4


def test_kde_support_and_nonmatch_probability_mass():
    ref=np.r_[np.linspace(.5,2.5,30),np.repeat(3.1,30)]
    curve,bw=kde_model(ref,np.linspace(0,3,100))
    assert bw>0 and abs(curve[0])<1e-12
    assert abs(curve[-1]-.5)<1e-10
    assert np.all(np.diff(curve)>=-1e-12)


def test_density_kernel_normalization_and_mixture():
    from paper_figures import density_basis
    grid=np.linspace(0,3,5001)
    basis=density_basis(np.array([.05,1.5,2.95]),grid,.1)
    assert np.all(basis>=0)
    assert np.allclose(np.trapezoid(basis,grid,axis=0),1,atol=1e-5)
