"""Verified all-chain score matrix and independent extended truth scoring."""
import json,sqlite3,hashlib
from collections import Counter
import numpy as np
from v5_features import OUT
from v5_backend import engine
from v3_features import digest
from run_pilot import ROOT

REPS=('ca','cb','sc','tip','dual')
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def save(path,data):
    path.write_text(json.dumps(data,indent=2,allow_nan=True),encoding='utf-8')
def evaluation_path():
    return OUT/'evaluation_results.jsonl' if (OUT/'active_backend.json').exists() else ROOT/'pipeline_v4/evaluation_results.jsonl'
def load():
    meta=json.loads((OUT/'matrix_manifest.json').read_text());assert sha(OUT/'scores.npz')==meta['matrix_sha256']
    assert sha(OUT/'chain_inventory.json')==meta['inventory_sha256'] and sha(OUT/'extended_results.json')==meta['extended_sha256']
    assert meta['models']==json.loads((ROOT/'pipeline_v4/models.json').read_text())
    assert meta['engine_keys']=={rep:engine(rep) for rep in REPS},'Search engine changed; traverse reference with the new engine first'
    with np.load(OUT/'scores.npz') as archive:z={k:archive[k] for k in ('scores','seconds','states')}
    return z,meta
def main():
    run=json.loads((OUT/'reference_run.json').read_text());assert run['state']=='complete' and run['chain_models_done']==64602
    models=json.loads((ROOT/'pipeline_v4/models.json').read_text());db=sqlite3.connect(OUT/'reference_cache.sqlite',timeout=120)
    checkpoint=db.execute('PRAGMA wal_checkpoint(TRUNCATE)').fetchone();assert checkpoint[0]==0,'Reference writer is still active'
    stat=(OUT/'reference_cache.sqlite').stat();database_state=[stat.st_size,stat.st_mtime_ns]
    info=[dict(zip(('target','entry','stratum','length','sequence_id','geometry_hashes','missing_nongly'),r)) for r in db.execute('SELECT * FROM chain_info ORDER BY target')]
    assert len(info)==64602 and len({r['entry'].upper() for r in info})==27636
    for r in info:r['entry']=r['entry'].upper();r['geometry_hashes']=json.loads(r['geometry_hashes'])
    key=digest([run['signature'],models,info,sha(__import__('pathlib').Path(__file__)),database_state,db.execute('SELECT COUNT(*) FROM results').fetchone()[0],
        sha(OUT/'validation/clustered_candidates.json'),sha(OUT/'validation/cognate_geometry.json')])
    manifest=OUT/'matrix_manifest.json';npz=OUT/'scores.npz'
    if manifest.exists() and npz.exists():
        previous=json.loads(manifest.read_text())
        if previous.get('key')==key and previous.get('matrix_sha256')==sha(npz):print('Score matrix cached',flush=True);return
    targets={r['target']:i for i,r in enumerate(info)};matrix=np.full((len(models),len(info)),np.nan);seconds=np.zeros_like(matrix);states=np.zeros(matrix.shape,np.uint8)
    status_code={'match':1,'no_match':2,'unresolved':3,'unusable_coordinates':4};counts=[]
    candidates=json.loads((OUT/'validation/clustered_candidates.json').read_text());wanted={(r['motif'],c['target']):(r,c) for r in candidates for c in r['chains']};extended=[]
    geometry=json.loads((OUT/'validation/cognate_geometry.json').read_text());geometry_lookup={(r['motif'],r['target'],r['representation']):r for r in geometry['rows']}
    for j,m in enumerate(models):
        rep=m['representation'];current_engine=engine(rep);seen=set();counter=Counter()
        for target,geo,eng,raw in db.execute('SELECT target,geometry,engine,result FROM results WHERE model=? ORDER BY target',(m['model_hash'],)):
            assert target in targets and target not in seen;seen.add(target);i=targets[target]
            assert eng==current_engine and geo==info[i]['geometry_hashes'][rep]
            r=json.loads(raw);st=r['status'];assert st in status_code;counter[st]+=1;states[j,i]=status_code[st];seconds[j,i]=r['seconds']
            matrix[j,i]=r['lrmsd'] if st=='match' else (np.inf if st=='no_match' else np.nan)
            if (m['motif'],target) in wanted:
                cand,c=wanted[m['motif'],target];known=c['truth_status']=='unique';truth=c['indices']
                # Unknown truth remains an interval in accuracy, never a failure.
                correct=bool(st=='match' and r['indices']==truth) if known and st in ('match','no_match') else None
                g=geometry_lookup[m['motif'],target,rep]
                diagnosis=diagnose(r,g,known,correct)
                extended.append({'motif':m['motif'],'representation':rep,'model_hash':m['model_hash'],'target':target,'entry':info[i]['entry'],
                    'sequence_id':cand['sequence_id'],'cluster':cand['cluster'],'candidate_status':cand['candidate_status'],'chain_validation':c['validation'],
                    'representative':target==cand['representative'],'truth_status':c['truth_status'],'cognate':correct,'cognate_geometry':g,'diagnosis':diagnosis,**r})
        assert len(seen)==64602
        counts.append({'motif':m['motif'],'representation':rep,**dict(counter)});print('Verified matrix',m['motif'],rep,dict(counter),flush=True)
    assert np.all(states>0) and len(extended)==389*5
    final_stat=(OUT/'reference_cache.sqlite').stat();assert database_state==[final_stat.st_size,final_stat.st_mtime_ns],'Reference changed during matrix extraction'
    np.savez_compressed(npz,scores=matrix,seconds=seconds,states=states)
    save(OUT/'chain_inventory.json',info);save(OUT/'extended_results.json',extended)
    save(manifest,{'key':key,'models':models,'engine_keys':{rep:engine(rep) for rep in REPS},'database_state':database_state,'chains':len(info),'entries':27636,'logical_searches':int(matrix.size),'status_counts':counts,
        'matrix_sha256':sha(npz),'inventory_sha256':sha(OUT/'chain_inventory.json'),'extended_sha256':sha(OUT/'extended_results.json'),
        'encoding':{'finite':'resolved complete match','Infinity':'resolved no complete match','NaN':'unresolved/unusable; uncertainty retained'}})
    print('All-chain score matrix complete',matrix.shape,flush=True)

def diagnose(result,truth_geometry,truth_known,correct):
    if not truth_known:return 'truth_unknown'
    if correct is None:return 'search_unresolved'
    if correct:return 'exact_cognate'
    if not truth_geometry['label_compatible']:return 'label_incompatible_cognate'
    if not truth_geometry['geometrically_feasible']:return 'geometrically_infeasible_cognate'
    if result['status']=='no_match':return 'feasible_cognate_not_returned'
    delta=result['lrmsd']-truth_geometry['lrmsd']
    if delta>1e-8:return 'higher_than_feasible_cognate_returned'
    if abs(delta)<=1e-8:return 'tied_alternative_match_returned'
    return 'lower_lrmsd_alternative_match_returned'
if __name__=='__main__':main()
