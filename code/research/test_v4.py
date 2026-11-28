import itertools,json
from pathlib import Path
import numpy as np
from fast_ma import fit
from v4_dual import search_dual,layout
from v4_features import virtual_cb

def test_virtual_cb_is_rigid_transform_equivariant_and_chiral():
    atoms={k:{'xyz':v} for k,v in {'N':[-1.3,.4,0.],'CA':[0.,0.,0.],'C':[.7,1.3,0.]}.items()}
    x=np.array(virtual_cb(atoms));assert 1.2<np.linalg.norm(x)<1.8 and x[2]<0
    q,_=np.linalg.qr(np.random.default_rng(7).normal(size=(3,3)))
    if np.linalg.det(q)<0:q[:,0]*=-1
    t=np.array([9.,-7.,1.]);moved={k:{'xyz':(np.array(v['xyz'])@q+t).tolist()} for k,v in atoms.items()}
    assert np.allclose(virtual_cb(moved),x@q+t)

def test_dual_agrees_with_exhaustive_residue_assignment():
    rng=np.random.default_rng(3);ca=rng.normal(size=(4,3));sc=ca+rng.normal(size=(4,3))
    y=rng.normal(size=(5,3));z=y+rng.normal(size=(5,3));order=layout(4)
    x=np.array([(ca if t==0 else sc)[i] for i,t in order]);best=float('inf')
    for ix in itertools.permutations(range(5),4):
        yy=np.array([(y if t==0 else z)[ix[i]] for i,t in order]);best=min(best,float(fit(x,yy)[2]))
    result=search_dual(ca,sc,[['A']]*4,y,z,['A']*5,epsilon=100,k=100,vicinity=1000,timeout=1000)
    assert result['status']=='match' and np.isclose(result['lrmsd'],best)
    assert len(set(result['indices']))==4
    for j,(i,t) in enumerate(order):assert result['point_indices'][j]==2*result['indices'][i]+t

def test_dual_rejects_synthetic_cross_residue_point_mixing():
    ca=np.array([[0.,0.,0.],[10.,0.,0.],[0.,20.,0.]]);sc=ca+[.8,1.,0.]
    result=search_dual(ca,sc,[['A']]*3,ca,sc[[1,2,0]],['A']*3,epsilon=.01,vicinity=100,timeout=1000)
    assert result['status']=='no_match'

def test_dual_handles_coincident_gly_points_and_budget_exhaustion():
    ca=np.array([[0.,0.,0.],[10.,0.,0.],[0.,20.,0.]])
    r=search_dual(ca,ca,[['G']]*3,ca+3,ca+3,['G']*3,timeout=1000)
    assert r['status']=='match' and r['lrmsd']<1e-10
    r=search_dual(ca,ca,[['G']]*3,ca,ca,['G']*3,node_budget=0,timeout=1000)
    assert r['status']=='unresolved'

def test_atom_augmentation_preserves_frozen_ca_sc_and_predicts_observed_cb_chirality():
    root=Path(__file__).parent;old=json.loads((root/'pipeline_v3/evaluation_features.json').read_text());new=json.loads((root/'pipeline_v4/evaluation_features.json').read_text())
    distances=[];signs=[]
    for target,c in old.items():
        assert len(c['residues'])==len(new[target]['residues'])
        for a,b in zip(c['residues'],new[target]['residues']):
            assert all(a[k]==b[k] for k in ('ca','sc','label','number','icode','label_seq'))
            atoms=b['atoms']
            if b['label']!='G' and all(k in atoms for k in ('N','CA','C','CB')):
                pred=np.array(virtual_cb(atoms));actual=np.array(atoms['CB']['xyz']);ca=np.array(atoms['CA']['xyz'])
                distances.append(np.linalg.norm(pred-actual))
                normal=np.cross(ca-atoms['N']['xyz'],np.array(atoms['C']['xyz'])-ca)
                signs.append(np.dot(pred-ca,normal)*np.dot(actual-ca,normal)>0)
    assert len(distances)>10000 and np.median(distances)<.2 and np.mean(signs)>.99

def test_mafft_mapping_retains_original_positions_including_insertions(tmp_path):
    from v4_truth import read_map
    path=tmp_path/'test.map';path.write_text('>query\n# letter, position, column\nA, 1, 3\nC, 2, -\nG, 3, 7\n')
    assert read_map(path)=={'query':{1:3,2:None,3:7}}

def test_independent_metal_anchor_maps_source_met86_to_target_met98():
    root=Path(__file__).parent;truth=json.loads((root/'pipeline_v4/operational_truth.json').read_text());features=json.loads((root/'pipeline_v4/evaluation_features.json').read_text())
    models=json.loads((root/'pipeline_v4/models.json').read_text());model=next(m for m in models if m['motif']=='1bqk' and m['representation']=='ca')
    source=features[model['source']];position=next(j for j,i in enumerate(model['source_indices']) if source['residues'][i]['number']==86)
    for target in ('1aaj','1aan','1bxa','2rac','1aac'):
        t=truth['1bqk|'+target];r=features[t['target']]['residues'][t['indices'][position]]
        assert t['status'] in ('metal_role_supported_unique','identical_sequence_metal_role_transfer')
        assert r['label']=='M' and r['number']==98

def test_beyond_cb_definition_handles_alanine_glycine_and_cysteine():
    from v4_centroid_sensitivity import augment
    features=json.loads((Path(__file__).parent/'pipeline_v4/evaluation_features.json').read_text())
    augment(features);residues=[r for c in features.values() for r in c['residues']]
    for label in ('A','G'):
        r=next(r for r in residues if r['label']==label and r['complete'])
        assert r['scx_fallback'] and r['scx']==r['ca']
    cys=next(r for r in residues if r['label']=='C' and r['complete'])
    assert not cys['scx_fallback'] and cys['scx']==cys['atoms']['SG']['xyz']

def test_sequence_inventory_cache_rejects_changed_source_or_mapping(tmp_path):
    import hashlib
    from v4_extended_candidates import inventory_valid
    fasta=tmp_path/'test.fasta';records=tmp_path/'records.json';fasta.write_text('>x\nAG\n');records.write_text('{}')
    meta={'dataset':'frozen','fasta_sha256':hashlib.sha256(fasta.read_bytes()).hexdigest(),'records_sha256':hashlib.sha256(records.read_bytes()).hexdigest()}
    assert inventory_valid(meta,fasta,records,'frozen')
    fasta.write_text('>x\nAC\n');assert not inventory_valid(meta,fasta,records,'frozen')
    fasta.write_text('>x\nAG\n');records.write_text('{"changed":true}');assert not inventory_valid(meta,fasta,records,'frozen')
    assert not inventory_valid(meta,fasta,records,'new-dataset')
