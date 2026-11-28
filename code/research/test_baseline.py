import itertools
import numpy as np
from ma_baseline import align, search


def test_rigid_invariance_and_exact_matching():
    x = np.array([[0,0,0],[3,0,0],[0,4,0],[1,2,5.]], float)
    q, _ = np.linalg.qr(np.random.default_rng(2).normal(size=(3,3)))
    q[:,0] *= np.linalg.det(q)
    y = x @ q + [10,-5,6]
    assert align(x,y)[2] < 1e-10
    result = search(x,[{'A'},{'B'},{'C'},{'D'}],y,list('ABCD'))
    assert result['status'] == 'match'
    assert result['indices'] == [0,1,2,3]
    assert result['lrmsd'] < 1e-10


def test_labels_and_injective_complete_matches():
    x = np.array([[0,0,0],[3,0,0],[0,4,0],[1,2,5.]], float)
    assert search(x,[{'A'},{'B'},{'C'},{'D'}],x,list('ABCE'))['status'] == 'no_match'
    assert search(x,[{'A'}]*4,x[:3],['A']*3)['status'] == 'no_match'


def test_against_exhaustive_tiny_oracle():
    rng = np.random.default_rng(7)
    x = rng.normal(size=(4,3))
    y = np.concatenate([x+rng.normal(scale=.02,size=x.shape), [[5,5,5]]])
    oracle = min((align(x,y[list(ids)])[2],ids) for ids in itertools.permutations(range(5),4)
                 if np.all(align(x,y[list(ids)])[3] < 3))
    result = search(x,[{'A'}]*4,y,['A']*5,k=60,vicinity=100)
    assert result['status'] == 'match'
    assert abs(result['lrmsd']-oracle[0]) < 1e-10


def test_budget_is_unresolved():
    x = np.random.default_rng(4).normal(size=(4,3))
    assert search(x,[{'A'}]*4,x,['A']*4,node_budget=1)['status'] == 'unresolved'


def test_reflection_not_permitted():
    x = np.array([[0,0,0],[3,0,0],[0,4,0],[1,2,5.]],float)
    y=x.copy(); y[:,0]*=-1
    assert align(x,y)[2] > .1


def test_real_structure_matches_obey_both_criteria():
    import json
    from pathlib import Path
    root=Path(__file__).resolve().parent
    motif=json.loads((root/'data/motif_16pk_surrogate.json').read_text())['residues']
    x=np.array([r['xyz'] for r in motif])
    for line in (root/'results/pilot.jsonl').read_text().splitlines():
        result=json.loads(line)
        if result['status']!='match':
            continue
        assert len(set(result['indices']))==len(motif)
        assert [r['label'] for r in result['mapping']]==[r['label'] for r in motif]
        y=np.array([r['xyz'] for r in result['mapping']])
        _,_,rmsd,errors=align(x,y)
        assert np.all(errors<3.)
        assert abs(rmsd-result['lrmsd'])<1e-10


def test_real_residue68_identity_diagnostic():
    import json
    from pathlib import Path
    data=json.loads((Path(__file__).resolve().parent/'results/residue68_identity.json').read_text())['structures']
    assert [r['label'] for r in data['1a6m']]==['V']
    assert [r['label'] for r in data['1m6c']]==['N']
    assert [r['label'] for r in data['1mno']]==['N']
