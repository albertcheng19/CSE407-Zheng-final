"""Fail-closed cached parallel audit against every held-out target sequence."""
import json,hashlib
from concurrent.futures import ProcessPoolExecutor
from v3_features import OUT
from v3_decontamination import near_targets

TARGETS=None
def init(targets):
    global TARGETS
    TARGETS=targets
def worker(job):
    family,record,seq=job
    return family,record,near_targets(seq,TARGETS)

def main():
    from v3_environment import verify_environment
    verify_environment()
    features=json.loads((OUT/'evaluation_features.json').read_text());truth=json.loads((OUT/'truth.json').read_text())
    train=json.loads((OUT/'training_audit.json').read_text());downloads={r['motif']:{x['id']:x['sequence'] for x in r['records']} for r in json.loads((OUT/'training_download.json').read_text())}
    targets=[features[t] for t in sorted({r['target'] for r in truth.values()})]
    jobs=[(f['motif'],r['id'],downloads[f['motif']][r['id']]) for f in train for r in f['retained']]
    leaks=[];aligned=0
    with ProcessPoolExecutor(12,initializer=init,initargs=(targets,)) as pool:
        for i,(family,record,result) in enumerate(pool.map(worker,jobs,chunksize=4),1):
            aligned+=result['aligned'];leaks.extend(dict(family=family,training=record,**h) for h in result['hits'])
            if i%250==0:print('Audited',i,'/',len(jobs),flush=True)
    result={'retained_family_sequences':len(jobs),'unique_eval_chain_targets':len(targets),'aligned_after_upper_bound_filter':aligned,'near_target_leaks':leaks,
            'training_sha256':hashlib.sha256((OUT/'training_audit.json').read_bytes()).hexdigest(),
            'evaluation_sha256':hashlib.sha256((OUT/'evaluation_features.json').read_bytes()).hexdigest(),
            'rule':'normalized symbols preserve positions as X; identity>=95% and target coverage>=90%; rigorous composition bound; all 73 held-out targets'}
    (OUT/'all_target_decontamination.json').write_text(json.dumps(result,indent=2));print(result,flush=True)
    import sys
    if leaks and '--allow-refit' not in sys.argv:raise RuntimeError('Held-out near-sequence contamination found; refit labels before interpretation')

if __name__=='__main__':main()
