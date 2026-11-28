"""Check coverage, cached geometries, dependencies and reproducible provenance."""
import json,sqlite3,hashlib
from collections import Counter
from pathlib import Path
import numpy as np
from v3_features import OUT,digest
from v3_run import engine_key
from fast_ma import fit
from v3_environment import verify_environment

def main():
    env=verify_environment();engine=engine_key()
    models=json.loads((OUT/'models.json').read_text());evaluation=json.loads((OUT/'evaluation_features.json').read_text());truths=json.loads((OUT/'truth.json').read_text())
    fd=sqlite3.connect(OUT/'features.sqlite');db=sqlite3.connect(OUT/'cache.sqlite')
    refs=fd.execute("SELECT target,entry,feature_hash FROM chains WHERE stratum!='evaluation' ORDER BY target").fetchall()
    assert len(refs)==64602 and len({e for t,e,h in refs})==27636
    assert fd.execute('SELECT COUNT(*) FROM files WHERE error IS NOT NULL').fetchone()[0]==0
    hashes={h:t for t,e,h in refs};assert len(hashes)==len(refs)
    unique={m['model_hash']:m for m in models if m['config'] in ('legacy_CA','hybrid_CA','hybrid_SC')}
    for m in models:
        assert m['model_hash']==digest({'points':m['points'],'allowed':m['allowed'],'representation':m['representation'],'epsilon':3.,'k':30,'vicinity':6.})
    background={}
    for mh,m in unique.items():
        seen=set();counts=Counter()
        for key,fh,target,payload in db.execute('SELECT key,feature_hash,target,result FROM cache WHERE engine=? AND model_hash=?',(engine,mh)):
            if fh not in hashes:continue
            assert target==hashes[fh] and key==digest([engine,mh,fh]) and fh not in seen
            seen.add(fh);counts[json.loads(payload)['status']]+=1
        assert len(seen)==len(refs) and not (set(counts)-{'match','no_match','unusable_coordinates'})
        assert counts['unusable_coordinates']==1
        background[mh]=dict(counts)
    checked=0;max_error=0.
    for line in (OUT/'evaluation_results.jsonl').read_text().splitlines():
        row=json.loads(line);cached=json.loads(db.execute('SELECT result FROM cache WHERE key=?',(row['cache_key'],)).fetchone()[0])
        assert cached['status']==row['status'] and cached['lrmsd']==row['lrmsd']
        m=next(m for m in models if (m['config'],m['motif'])==(row['config'],row['motif']))
        truth=truths[digest([m['motif'],row['target'],m['site_version']])]
        target=evaluation[truth['target']]
        assert row['cache_key']==digest([engine,m['model_hash'],digest(target)])
        if row['status']!='match':continue
        ix=cached['indices'];rs=target['residues']
        assert len(ix)==len(set(ix))==len(m['points'])
        assert all(rs[j]['label'] in allowed for j,allowed in zip(ix,m['allowed']))
        x=np.array(m['points']);y=np.array([rs[j][m['representation']] for j in ix]);r,t,rmsd,residual=fit(x,y)
        assert np.max(residual)<3. and np.linalg.det(r)>0 and abs(rmsd-cached['lrmsd'])<1e-10
        max_error=max(max_error,abs(rmsd-cached['lrmsd']));checked+=1
    audit=json.loads((OUT/'all_target_decontamination.json').read_text())
    assert not audit['near_target_leaks']
    assert audit['training_sha256']==hashlib.sha256((OUT/'training_audit.json').read_bytes()).hexdigest()
    assert audit['evaluation_sha256']==hashlib.sha256((OUT/'evaluation_features.json').read_bytes()).hexdigest()
    result={'status':'passed','reference_entries':27636,'reference_chain_models':len(refs),'unique_reference_models':len(unique),
            'unique_reference_searches':len(refs)*len(unique),'logical_reference_searches':len(refs)*36,
            'reference_status_by_semantic_model':background,'validated_evaluation_matches':checked,'max_recomputed_rmsd_difference':max_error,
            'environment':env,'engine':engine,'feature_cache_verification':json.loads((OUT/'feature_manifest.json').read_text()),
            'evaluation_cache_verification':json.loads((OUT/'evaluation_run.json').read_text())}
    (OUT/'verification.json').write_text(json.dumps(result,indent=2))
    inputs=list(Path(__file__).parent.glob('v3_*.py'))+[Path(__file__).parent/n for n in ('fast_ma.py','sj_bandwidth.py','proposal.tex','chen-b.pdf')]
    outputs=[OUT/n for n in ('models.json','protocol.json','truth.json','training_audit.json','training_download.json','all_target_decontamination.json',
                              'analysis.json','sensitivity.json','sampling_summary.json','feature_qc.json','verification.json','environment.lock.json')]
    paths=inputs+outputs+sorted((OUT/'figures').glob('*.pdf'))
    provenance={'engine':engine,'dataset_feature_hash':digest([(t,h) for t,e,h in refs]),'sha256':{str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}}
    (OUT/'provenance.json').write_text(json.dumps(provenance,indent=2));print({k:v for k,v in result.items() if k not in ('reference_status_by_semantic_model','feature_cache_verification')})

if __name__=='__main__':main()
