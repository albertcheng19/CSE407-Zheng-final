import json
import numpy as np
from v3_features import parse,digest
from v3_training import mapping_info
from sj_bandwidth import sj_dpi


def test_polymer_annotation_repair_and_position_preservation():
    r=parse('data/1lz3.cif.gz')[0]
    assert r['annotation_repaired'] and len(r['residues'])==129
    assert r['canonical_source']=='observed_only'
    assert [x['label_seq'] for x in r['residues']]==list(range(1,130))


def test_glycine_and_incomplete_sidechain_fallback(tmp_path):
    import gemmi
    r=parse('data/3lzt.cif.gz')[0]
    gly=next(x for x in r['residues'] if x['label']=='G')
    assert gly['fallback'] and gly['complete'] and gly['ca']==gly['sc']
    s=gemmi.read_structure('data/3lzt.cif.gz');text=s.make_pdb_string()
    text='\n'.join(line for line in text.splitlines() if not line.startswith('ANISOU') and not (line.startswith('ATOM') and line[12:16].strip()=='NZ' and line[22:26].strip()=='1'))+'\n'
    path=tmp_path/'missing.pdb';path.write_text(text)
    lys=parse(path)[0]['residues'][0]
    assert lys['label']=='K' and lys['fallback'] and not lys['complete'] and lys['ca']==lys['sc']


def test_ambiguity_and_unknown_symbols_are_not_silently_removed():
    _,_,_,choices,n=mapping_info('AAAA','AAA',[0,1,2,3])
    assert n>1 and any(len(v)>1 for v in choices.values())
    mm,_,_,_,_=mapping_info('AC?EF','ACXEF')
    assert len(mm)==5


def test_cache_content_sensitivity_and_order_invariance():
    assert digest({'a':1,'b':2})==digest({'b':2,'a':1})
    assert digest(['engine',3.,30])!=digest(['engine',2.,30])


def test_sj_bandwidth_has_correct_translation_and_scale_units():
    x=np.random.default_rng(10).normal(size=300)
    h=sj_dpi(x)
    assert .05<h<1
    assert np.isclose(sj_dpi(x+100),h,rtol=1e-8)
    assert np.isclose(sj_dpi(2*x),2*h,rtol=1e-8)


def test_binned_sj_dpi_agrees_with_unbinned_derivative_pilots():
    from scipy.special import eval_hermitenorm
    from scipy.stats import norm
    x=np.random.default_rng(54).normal(size=120);n=len(x)
    diffs=x[:,None]-x[None,:]
    def derivative(h,degree):
        z=diffs/h
        return np.sum(eval_hermitenorm(degree,z)*norm.pdf(z))/(n*(n-1)*h**(degree+1))
    scale=min(x.std(ddof=1),np.subtract(*np.percentile(x,[75,25]))/1.349)
    td=-derivative(1.23*scale*n**(-1/9),6)
    rough=derivative((2.394/(n*td))**(1/7),4)
    expected=(1/(2*np.sqrt(np.pi)*n*rough))**.2
    assert np.isclose(sj_dpi(x),expected,rtol=.02)


def test_exact_signed_rank_handles_zero_and_tied_differences():
    from v3_analyze import signed_rank_exact
    assert signed_rank_exact([0]*12)==1
    assert signed_rank_exact([1,1,1])==.25
    assert signed_rank_exact([1,-1])==1


def test_global_decontamination_normalizes_symbols_and_flags_cross_family(tmp_path,monkeypatch):
    import v3_decontamination as dc
    monkeypatch.setattr(dc,'OUT',tmp_path)
    target={'target':'different-family','canonical':'ACDEFGHIKLMNPQRSTVW?'}
    first=dc.near_targets('ACDEFGHIKLMNPQRSTVWX',[target])
    assert first['hits'][0]['identity']==1. and first['hits'][0]['coverage']==1.
    assert dc.near_targets('ACDEFGHIKLMNPQRSTVWX',[target])==first
    assert dc.near_targets('AAAAAAAAAAAAAAAAAAAA',[target])['hits']==[]
