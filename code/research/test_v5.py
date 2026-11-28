import json,sqlite3
import numpy as np
from v5_statistics import entry_weights,empirical_p,weighted_auc,auc_bounds,ReferenceCDF,cluster_bootstrap_bounds
from v5_candidates import classify

def test_weighted_p_preserves_unknown_mass_no_match_and_ties():
    lo,hi=empirical_p([.1,.1,np.inf,np.nan],[1,1,1,1],np.array([.1,np.inf,np.nan]))
    assert np.allclose(lo[:2],[.6,1]) and np.allclose(hi[:2],[.8,1]);assert lo[2]==0 and hi[2]==1

def test_entry_weighting_and_entire_target_entry_exclusion():
    entries=np.array([0,0,1,2]);mask=np.ones(4,bool);w=entry_weights(entries,mask)
    assert np.allclose(w,[.5,.5,1,1])
    ref=ReferenceCDF([.1,.2,.3,np.nan],entries,mask)
    assert np.allclose(ref.p(.2,exclude_entry=0),[1/3,2/3])
    assert np.allclose(ref.p(np.inf,exclude_entry=0),[1,1])

def test_auc_removes_all_target_entry_chains_and_gives_ties_half_credit():
    ref=ReferenceCDF([.1,.2,.3,np.inf],np.array([0,0,1,2]),np.ones(4,bool))
    assert ref.auc(.2,exclude_entry=0)==1.
    assert ref.auc(.3,exclude_entry=0)==.75
    assert ref.auc(np.inf,exclude_entry=0)==.25

def test_vectorized_leave_entry_out_matches_scalar_with_ties_unknowns_and_partial_masks():
    from v5_statistics import leave_entry_out_p_all
    rng=np.random.default_rng(901);entry=np.repeat(np.arange(13),[4,1,7,2,3,1,2,5,1,6,3,1,4]);x=rng.choice([.1,.2,.5,np.inf,np.nan],len(entry));mask=rng.random(len(entry))>.3
    lo,hi=leave_entry_out_p_all(x,entry,mask);reference=ReferenceCDF(x,entry,mask);expected=np.array([reference.p(q,e) for q,e in zip(x,entry)])
    assert np.allclose(lo,expected[:,0],equal_nan=True) and np.allclose(hi,expected[:,1],equal_nan=True)

def test_diagnosis_distinguishes_heuristic_miss_from_better_alternative_geometry():
    from v5_matrix import diagnose
    g={'label_compatible':True,'geometrically_feasible':True,'lrmsd':.5}
    assert diagnose({'status':'match','lrmsd':.6},g,True,False)=='higher_than_feasible_cognate_returned'
    assert diagnose({'status':'match','lrmsd':.4},g,True,False)=='lower_lrmsd_alternative_match_returned'
    assert diagnose({'status':'match','lrmsd':.5},g,True,False)=='tied_alternative_match_returned'
    assert diagnose({'status':'no_match'},g,True,False)=='feasible_cognate_not_returned'
    assert diagnose({'status':'unresolved'},g,True,None)=='search_unresolved'

def test_exact_signed_ranks_and_holm_handle_ties_and_zero_pairs():
    from v5_statistics import paired_test,holm
    assert paired_test([1.,1.,1.])['exact_signed_rank_p']==.25
    assert paired_test([0.,0.])['exact_signed_rank_p']==1.
    assert paired_test([1.,-1.])['exact_signed_rank_p']==1.
    assert np.allclose(holm([.01,.04,.03]),[.03,.06,.06])

def test_exact_entry_ecdf_uses_tie_endpoints_and_retains_unknown_envelope():
    from v5_sampling import EntryECDF
    e=EntryECDF(np.array([.2,.2,np.inf]),np.array([0,1,2]),np.ones(3,int),np.array([.1,.2,.3]))
    row,d,upper=e.draw(np.array([True,False,False]));assert np.allclose(row,[0,1,1,0]);assert abs(d-1/3)<1e-12 and upper==d
    e=EntryECDF(np.array([.2,.4,.3,np.inf,np.nan]),np.array([0,0,1,2,2]),np.array([2,1,2]),np.array([.1,.3,.5]))
    row,d,upper=e.draw(np.array([False,False,True]));assert np.allclose(row,[0,0,0,.5]);assert abs(d-2/3)<1e-12 and abs(upper-5/6)<1e-12

def test_sampled_rank_removes_the_entire_target_entry_including_unknown_mass():
    from v5_sampling import rank_after_entry_removal
    ref=ReferenceCDF([.1,np.nan,0.,.5,.8],np.array([0,0,1,1,1]),np.ones(5,bool))
    p=rank_after_entry_removal(5/12,1/4,2,True,.5,.5)
    assert abs(p-ref.p(.2,exclude_entry=0)[1])<1e-12

def test_date_standardization_removes_a_pure_stratum_composition_difference():
    from v5_calibration import standardized_date_bounds
    strata=np.array([0]+[1]*9+[0]*9+[1]);scores=np.where(strata==1,.5,np.inf);old=np.arange(20)<10
    raw=float(np.mean(scores[~old]<=1)-np.mean(scores[old]<=1));assert abs(raw+.8)<1e-12
    result=standardized_date_bounds(scores,np.arange(20),np.ones(20,bool),old,strata,min_entries=1)
    assert np.allclose(result['difference_bounds'],[0,0]) and result['early_common_support_fraction']==result['late_common_support_fraction']==1.

def test_kde_sensitivity_excludes_source_and_target_entries_and_keeps_unknown_mass(tmp_path,monkeypatch):
    import v5_kde as kde
    model={'motif':'fixture','representation':'ca','source':'eval:SOUR/model1/chain1:A'}
    scores=np.array([[.1,.2,.3,.4,.5,.6,.7,np.inf,np.nan]]);entry=np.array([0,1,2,2,2,2,2,2,2]);data=({'scores':scores},{'matrix_sha256':'SYNTHETIC_TEST_ONLY'},[],[model],['SOUR','TARG','OTHR'],{'SOUR':0,'TARG':1,'OTHR':2},entry,{}, {})
    base={'motif':'fixture','representation':'ca','group':'HP','identifier':'fixture','candidate_status':None,'p_bounds':{'all_chains':[.1,.2]}}
    targets=[{**base,'target':'eval:TARG/model1/chain1:A','status':'match','lrmsd':0.},{**base,'target':'eval:TARG/model1/chain2:B','status':'no_match','lrmsd':None}]
    monkeypatch.setattr(kde,'OUT',tmp_path);monkeypatch.setattr(kde,'DATA',data);monkeypatch.setattr(kde,'TARGETS',targets);monkeypatch.setattr(kde,'TARGETS_KEY','fixture')
    assert kde.worker(0)[-1]=='computed';r=json.loads((tmp_path/'kde/fixture_ca.json').read_text())['rows']
    assert r[0]['reference_chains']==7 and r[0]['finite_matches']==5 and r[0]['unknown_chains']==1
    assert r[0]['SJ_DPI_bandwidth']>0 and np.allclose(r[0]['allchain_mixture_KDE_bounds'],[0,1/7])
    assert r[1]['allchain_mixture_KDE_bounds']==[1,1] and kde.worker(0)[-1]=='cached'

def test_weighted_auc_ties_and_uncertainty_bounds():
    assert weighted_auc([.1],[1],[.2,.3],[.5,.5])==1
    assert weighted_auc([np.inf],[1],[np.inf],[1])==.5
    lo,hi=auc_bounds([.1],[1],[.2,np.nan],[.5,.5]);assert lo==.5 and hi==1.
    interval=cluster_bootstrap_bounds([0.,1.],[0.,1.],replicates=1000);assert interval==[0.,1.]

def test_cluster_event_interval_does_not_claim_certainty_with_zero_errors():
    from v5_statistics import entry_event_envelope
    lo,hi=entry_event_envelope([0.]*10,[0.]*10);assert lo==0 and .2<hi<.4
    lo,hi=entry_event_envelope([1.]*4,[1.]*4);assert .3<lo<.5 and hi==1

def test_function_conflicts_and_broad_families_are_not_positive_by_sequence_alone():
    e=lambda name,ec=[]:{'rcsb_polymer_entity':{'pdbx_description':name,'pdbx_ec':ec}}
    assert classify('1finA',e('Mitogen-activated protein kinase 13'))[0]=='function_conflict'
    assert classify('1finA',e('Cyclin-dependent kinase 6'))[0]=='broader_family_supported'
    assert classify('1juk',e('Kemp eliminase KE59'))[0]=='function_conflict'
    assert classify('3lzt',e('alpha-lactalbumin'))[0]=='function_conflict'
    assert classify('16pk',e('Phosphoglycerate kinase',['2.7.2.3']))[0]=='function_supported_EC'
    assert classify('16pk',e('Unknown enzyme',['2.7.2.3,2.7.2.1']))[0]=='function_supported_EC'
    assert classify('1finA',e('cAMP dependent protein kinase alpha catalytic subunit'))[0]=='function_conflict'
    assert classify('1finA',e('Serine/threonine protein kinase 4'))[0]=='function_conflict'

def test_linked_annotation_support_is_broad_and_does_not_override_explicit_conflict(monkeypatch):
    import v5_candidates as candidate
    entity={'rcsb_polymer_entity_container_identifiers':{'uniprot_ids':['A0A2P1GNT2']}}
    status,proof=candidate.linked_uniprot_review('1f8eA',entity,'7FGC','A','sequence_homolog_function_unresolved',{})
    assert status=='broader_family_supported' and proof['strict_function_positive'] is False and proof['reviewed'] is False
    monkeypatch.setattr(candidate,'fetch',lambda *a: (_ for _ in ()).throw(AssertionError('Must not override engineered-function conflicts')))
    assert candidate.linked_uniprot_review('1f8eA',entity,'7FGC','A','function_conflict',{})==('function_conflict',None)

def test_modified_monomer_mapping_requires_native_evidence_not_a_real_mutation():
    import gemmi
    from v5_candidates import compatible_sequence
    def block(mon,canonical):
        return gemmi.cif.read_string(f'data_x\nloop_\n_entity_poly.entity_id\n_entity_poly.pdbx_seq_one_letter_code_can\n1 {canonical}\nloop_\n_entity_poly_seq.entity_id\n_entity_poly_seq.num\n_entity_poly_seq.mon_id\n1 1 {mon}\n')[0]
    def entity(canonical):return {'entity_poly':{'pdbx_seq_one_letter_code_can':canonical},'rcsb_polymer_entity_container_identifiers':{'entity_id':'1'}}
    assert compatible_sequence('E',entity('Q'),block('PCA','Q'))[0]
    assert compatible_sequence('X',entity('W'),block('FTR','W'))[0]
    assert not compatible_sequence('E',entity('Q'),block('GLU','Q'))[0]
    assert not compatible_sequence('E',entity('Q'),block('PCA','E'))[0]

def test_reference_geometry_cache_counts_actual_computation_and_legacy_copy(monkeypatch):
    import v5_reference as ref
    from v5_features import pack
    from v4_run import geometry_feature
    from v5_backend import engine
    from v3_features import digest
    from run_pilot import ROOT
    features=json.loads((ROOT/'pipeline_v4/evaluation_features.json').read_text());m=json.loads((ROOT/'pipeline_v4/models.json').read_text())[0];c=features[m['source']]
    db=sqlite3.connect(':memory:');db.execute('CREATE TABLE cache(key TEXT PRIMARY KEY,model TEXT,target TEXT,result TEXT)');db.execute('CREATE TABLE results(model TEXT,target TEXT,geometry TEXT,engine TEXT,result TEXT,PRIMARY KEY(model,target))')
    monkeypatch.setattr(ref,'MODELS',[m]);monkeypatch.setattr(ref,'ENGINES',{'ca':engine('ca')});monkeypatch.setattr(ref,'CACHE',db)
    _,rows,hits,ci,new=ref.compute((c['target'],pack(c)));assert new==1 and hits==0 and len(rows)==1
    db.execute('INSERT INTO results VALUES (?,?,?,?,?)',rows[0]);_,rows2,hits,ci,new=ref.compute((c['target'],pack(c)));assert new==0 and hits==1 and rows2==[]
    db.execute('DELETE FROM results');key=digest([engine('ca'),m['model_hash'],digest(geometry_feature(c,'ca'))]);db.execute('INSERT INTO cache VALUES (?,?,?,?)',(key,m['model_hash'],c['target'],rows[0][-1]))
    _,copied,hits,ci,new=ref.compute((c['target'],pack(c)));assert new==0 and hits==1 and len(copied)==1

def test_extension_and_calibration_artifact_join_on_synthetic_tied_scores(tmp_path,monkeypatch):
    """Integration: real metadata keys, synthetic scores with a known AUC=0.5."""
    import v5_analysis as analysis
    import v5_calibration as calibration
    from run_pilot import ROOT
    candidates=json.loads((ROOT/'pipeline_v5/validation/clustered_candidates.json').read_text());models=json.loads((ROOT/'pipeline_v4/models.json').read_text())
    info={c['target']:{'target':c['target'],'entry':c['entry'],'sequence_id':r['sequence_id']} for r in candidates for c in r['chains']};info=[info[k] for k in sorted(info)]
    entries=sorted({r['entry'] for r in info});ei={e:i for i,e in enumerate(entries)};entry=np.array([ei[r['entry']] for r in info]);targets={r['target']:i for i,r in enumerate(info)};mi={(m['motif'],m['representation']):j for j,m in enumerate(models)}
    scores=np.full((60,len(info)),.1);scores[0,-1]=np.nan
    masks={m['motif']:np.ones(len(info),bool) for m in models};setup=lambda:({'scores':scores},{'matrix_sha256':'SYNTHETIC_TEST_ONLY'},info,models,entries,ei,entry,targets,masks)
    monkeypatch.setattr(analysis,'setup',setup);monkeypatch.setattr(calibration,'setup',setup);monkeypatch.setattr(analysis,'OUT',tmp_path);monkeypatch.setattr(calibration,'OUT',tmp_path)
    (tmp_path/'validation').mkdir();(tmp_path/'validation/clustered_candidates.json').write_text(json.dumps(candidates));extended=[]
    for r in candidates:
        for c in r['chains']:
            for rep in ('ca','cb','sc','tip','dual'):
                value=scores[mi[r['motif'],rep],targets[c['target']]];extended.append({'motif':r['motif'],'representation':rep,'target':c['target'],'entry':c['entry'],'sequence_id':r['sequence_id'],
                    'cluster':r['cluster'],'candidate_status':r['candidate_status'],'representative':c['target']==r['representative'],'status':'unresolved' if np.isnan(value) else 'match','lrmsd':None if np.isnan(value) else value,
                    'cognate':False if c['truth_status']=='unique' and not np.isnan(value) else None})
    (tmp_path/'extended_results.json').write_text(json.dumps(extended));dates=json.loads((ROOT/'pipeline_v5/entry_dates.json').read_text());(tmp_path/'entry_dates.json').write_text(json.dumps({e:dates[e] for e in entries}))
    analysis.main();result=json.loads((tmp_path/'extension_analysis.json').read_text());assert all(r['auc'] is None or abs(r['auc']-.5)<1e-12 for r in result['metrics'])
    assert len(json.loads((tmp_path/'calibrated_targets.json').read_text()))==6325
    calibration.main();pz=np.load(tmp_path/'reference_pvalues.npz');assert pz['leave_entry_out_lower'].shape==scores.shape
    inference=json.loads((tmp_path/'primary_inference.json').read_text());assert inference['external_SC_CA']['exact_signed_rank_p']==1.
