"""Cross-artifact assertions for the complete, current experiment."""
import json,sqlite3
from collections import Counter
import numpy as np
from v5_features import OUT
from v5_matrix import load,save,sha,evaluation_path
from v5_analysis import setup,POS,STRICT
from v3_features import digest
from v4_run import geometry_feature
from v5_backend import engine
from run_pilot import ROOT

def main():
    z,manifest,info,models,entries,ei,entry,targets,masks=setup();assert z['scores'].shape==(60,64602) and np.all(z['states']>0)
    db=sqlite3.connect(OUT/'reference_cache.sqlite',timeout=120);db.execute('PRAGMA wal_checkpoint(TRUNCATE)');assert db.execute('SELECT COUNT(*) FROM results').fetchone()[0]==3876120
    assert db.execute('SELECT COUNT(*) FROM completed').fetchone()[0]==64602
    for m in models:assert db.execute('SELECT COUNT(*) FROM results WHERE model=?',(m['model_hash'],)).fetchone()[0]==64602
    assert db.execute('PRAGMA quick_check').fetchone()[0]=='ok'
    candidates=json.loads((OUT/'validation/clustered_candidates.json').read_text());extended=json.loads((OUT/'extended_results.json').read_text());calibrated=json.loads((OUT/'calibrated_targets.json').read_text());a=json.loads((OUT/'extension_analysis.json').read_text())
    assert len(candidates)==224 and sum(len(r['chains']) for r in candidates)==389 and len(extended)==1945 and len(calibrated)==6325
    positive_n=sum(r['candidate_status'] in POS for r in candidates);strict_n=sum(r['candidate_status'] in STRICT for r in candidates)
    assert 0<strict_n<=positive_n<len(candidates)
    validation=json.loads((OUT/'validation/metadata_validation_summary.json').read_text())
    assert validation['candidate_status_counts']==dict(Counter(r['candidate_status'] for r in candidates))
    assert sum(r['representative'] for r in extended)==224*5
    for rep in ('ca','cb','sc','tip','dual'):
        rr=[r for r in a['metrics'] if r['cohort']=='main' and r['representation']==rep];assert sum(r['positive_sequences'] for r in rr)==positive_n
        assert sum(sum(r['accuracy']['counts'].values()) for r in rr)==positive_n
    for r in calibrated:
        for lo,hi in r['p_bounds'].values():assert 0<=lo<=hi<=1
        if r['status']=='no_match':assert all(lo==hi==1 for lo,hi in r['p_bounds'].values())
    with np.load(OUT/'reference_pvalues.npz') as packed:
        pz={k:packed[k] for k in ('leave_entry_out_lower','leave_entry_out_upper')}
    assert pz['leave_entry_out_lower'].shape==(60,64602)
    pmanifest=json.loads((OUT/'reference_pvalue_manifest.json').read_text());assert sha(OUT/'reference_pvalues.npz')==pmanifest['pvalues_sha256'] and pmanifest['matrix_sha256']==manifest['matrix_sha256']
    assert np.all(pz['leave_entry_out_lower']<=pz['leave_entry_out_upper'])
    mi={(m['motif'],m['representation']):i for i,m in enumerate(models)}
    for r in calibrated:
        if r['group']=='extended':
            j=mi[r['motif'],r['representation']];i=targets[r['target']]
            assert np.allclose(r['p_bounds']['nonhomolog_entry_balanced'],[pz['leave_entry_out_lower'][j,i],pz['leave_entry_out_upper'][j,i]],atol=1e-9)
    # Reused original scores must have the same current model, engine, geometry.
    eval_features=json.loads((ROOT/'pipeline_v4/evaluation_features.json').read_text());by={(m['motif'],m['representation']):m for m in models};original=[json.loads(s) for s in evaluation_path().read_text().splitlines()]
    active=json.loads((OUT/'active_backend.json').read_text());assert sha(evaluation_path())==active['evaluation_results_sha256'] and sha(ROOT/'pipeline_v4/models.json')==active['models_sha256']
    assert sha(OUT/'kernel_checks/validation.json')==active['numerical_validation_sha256'] and active['engine_keys']==manifest['engine_keys']
    engines={rep:engine(rep) for rep in ('ca','cb','sc','tip','dual')};geometries={}
    for r in original:
        m=by[r['motif'],r['representation']];gkey=(r['target'],m['representation'])
        if gkey not in geometries:geometries[gkey]=digest(geometry_feature(eval_features[r['target']],m['representation']))
        expected=digest([engines[m['representation']],m['model_hash'],geometries[gkey]]);assert expected==r['key']
    sampling=json.loads((OUT/'sampling_summary.json').read_text());assert len(sampling)==60
    kde=json.loads((OUT/'kde_targets.json').read_text());assert len(kde)==6325
    for r in kde:
        lo,hi=r['allchain_mixture_KDE_bounds'];assert 0<=lo<=hi<=1
    for r in sampling:
        assert len(r['sampling'])==2 and all(s['replicates']==5000 for s in r['sampling'])
        if r['motif']=='3lzt':assert len(r['lysozyme_SJ_refits'])==2 and all(s['draws']==5000 for s in r['lysozyme_SJ_refits'])
        calibrated_hp={v['target']:v['p_bounds']['nonhomolog_entry_balanced'][1] for v in calibrated if v['group']=='HP' and (v['motif'],v['representation'])==(r['motif'],r['representation'])}
        for s in r['sampling']:
            hp=s['HP_upper_p_sampling'];assert np.allclose(hp['full_reference_upper_p'],[calibrated_hp[t] for t in hp['targets']],atol=1e-9)
    run=json.loads((OUT/'reference_run.json').read_text());assert run['state']=='complete' and run['computed_geometry_results']==0 and run['cached_logical_tasks']==3876120
    save(OUT/'verification.json',{'logical_reference_searches':3876120,'chain_models':64602,'entries':27636,'models':60,
        'validated_original_cache_keys':len(original),'extended_chain_representation_results':len(extended),'calibrated_targets':len(calibrated),'candidates':224,
        'reference_database_quick_check':'ok','matrix_sha256':manifest['matrix_sha256'],'status':'passed','replay_cached_tasks':run['cached_logical_tasks'],'replay_computed_tasks':run['computed_geometry_results']})
    print('Complete current-experiment verification passed',flush=True)
if __name__=='__main__':main()
