"""Adopt only after complete numerical equivalence checks; retain raw cache."""
import json,sqlite3,hashlib,sys
from pathlib import Path
import psutil
from v5_features import OUT
from v5_matrix import save,sha
from v5_planar_run import engine
from v4_run import geometry_feature,validate
from v3_features import digest
from run_pilot import ROOT

def main():
    check=OUT/'kernel_checks';validation=json.loads((check/'validation.json').read_text());assert validation['different_resolved_outputs']==0 and validation['compared']['original']==4380 and validation['compared']['reference']>=1920
    engines={rep:engine(rep) for rep in ('ca','cb','sc','tip','dual')};assert engines==validation['engine_keys']
    models=json.loads((ROOT/'pipeline_v4/models.json').read_text());by={(m['motif'],m['representation']):m for m in models};features=json.loads((ROOT/'pipeline_v4/evaluation_features.json').read_text());geo={};rows=[json.loads(s) for s in (check/'evaluation_planar_results.jsonl').read_text().splitlines()]
    assert len(rows)==4380
    for r in rows:
        m=by[r['motif'],r['representation']];c=features[r['target']];rep=m['representation'];g=geo.setdefault((r['target'],rep),digest(geometry_feature(c,rep)))
        assert r['model_hash']==m['model_hash'] and r['key']==digest([engines[rep],m['model_hash'],g]);validate(m,c,r)
    # Cancel only the waiting downstream process and this project's old runner.
    for p in psutil.process_iter(['pid','name','cmdline']):
        try:
            command=' '.join(p.info['cmdline'] or [])
            if p.info['name'].lower() in ('powershell.exe','pwsh.exe') and 'Wait-Process -Id 49620' in command and 'v5_sources.py' in command:p.terminate()
        except (psutil.Error,AttributeError):pass
    p=psutil.Process(49620);assert any('v5_reference.py' in a for a in p.cmdline()) and Path(p.cwd()).resolve()==ROOT.resolve()
    p.suspend();children=p.children(recursive=True)
    for c in children:c.terminate()
    p.terminate();psutil.wait_procs(children+[p],timeout=15)
    progress=OUT/'reference_progress.json'
    if progress.exists():save(check/'svd_traversal_snapshot.json',json.loads(progress.read_text()))
    db=sqlite3.connect(OUT/'reference_cache.sqlite',timeout=120);assert db.execute('PRAGMA wal_checkpoint(TRUNCATE)').fetchone()[0]==0
    backup=(check/'reference_svd_validated_snapshot.sqlite').resolve();backup.relative_to(ROOT.resolve());assert not backup.exists()
    with sqlite3.connect(backup) as other:db.backup(other)
    (OUT/'evaluation_results.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in rows))
    allowed=('status','lrmsd','indices','point_indices','seconds','nodes','seeds','retried')
    for r in rows:
        if r['status'] in ('match','no_match','unusable_coordinates'):
            raw={k:r[k] for k in allowed if k in r};db.execute('INSERT OR REPLACE INTO cache VALUES (?,?,?,?)',(r['key'],r['model_hash'],r['target'],json.dumps(raw)))
    db.commit();db.close()
    save(OUT/'active_backend.json',{'backend':'analytic planar Procrustes for three-point seeds, SVD on degenerate seeds; SVD Kabsch augmentation unchanged',
        'engine_keys':engines,'models_sha256':sha(ROOT/'pipeline_v4/models.json'),'evaluation_results_sha256':sha(OUT/'evaluation_results.jsonl'),
        'numerical_validation_sha256':sha(check/'validation.json'),'geometry_cache_rows_imported':len(rows),
        'scope':'same labels, ET order, k30, epsilon3, vicinity6, first/retry budgets, complete-match validation, typed same-residue constraints; validated original geometries reused by content keys'})
    print('Verified accelerated backend adopted; original geometry cache preserved',flush=True)
if __name__=='__main__':main()
