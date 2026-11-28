"""Prespecified one-parameter-at-a-time diagnostics; never tune primary fit."""
import json,sqlite3,time
import numpy as np
from v3_features import OUT,digest
from v3_run import engine_key
from fast_ma import search_fast
from run_pilot import DATA


def main():
    from v3_environment import verify_environment
    verify_environment()
    models=json.loads((OUT/'models.json').read_text());features=json.loads((OUT/'evaluation_features.json').read_text())
    truth=json.loads((OUT/'truth.json').read_text());families=json.loads((DATA/'families.json').read_text())
    variants=[{'epsilon':3.,'k':30,'vicinity':3.},{'epsilon':3.,'k':30,'vicinity':9.},
              {'epsilon':3.,'k':300,'vicinity':6.},{'epsilon':2.,'k':30,'vicinity':6.},{'epsilon':4.,'k':30,'vicinity':6.}]
    db=sqlite3.connect(OUT/'cache.sqlite',timeout=60);db.execute('PRAGMA journal_mode=WAL')
    records=[];hits=0
    for config in ('hybrid_CA','hybrid_SC'):
        for family in families:
            m=next(m for m in models if m['config']==config and m['motif']==family['major'])
            for identifier in family['minors']:
                t=truth[digest([m['motif'],identifier,'hybrid'])];target=features[t['target']];rs=target['residues']
                expected=[t['indices'][j] for j in m['permutation']]
                for variant in variants:
                    params=dict(variant,timeout=10.,node_budget=200000)
                    engine=digest([engine_key(),params,'sensitivity-no-retry'])
                    key=digest([engine,m['model_hash'],digest(target)])
                    found=db.execute('SELECT result FROM cache WHERE key=?',(key,)).fetchone()
                    if found:r=json.loads(found[0]);hits+=1
                    else:
                        r=search_fast(m['points'],m['allowed'],np.array([s[m['representation']] for s in rs]),[s['label'] for s in rs],**params)
                        db.execute('INSERT OR REPLACE INTO cache VALUES (?,?,?,?,?,?,?)',(key,engine,m['model_hash'],digest(target),target['target'],m['representation'],json.dumps(r)))
                        db.commit()
                    records.append({'config':config,'motif':m['motif'],'target':identifier,'parameters':params,**r,
                                    'cognate':t['status']=='unique' and r['status']=='match' and r['indices']==expected})
        print('Sensitivity completed',config,flush=True)
    summary=[]
    from collections import Counter
    for config in ('hybrid_CA','hybrid_SC'):
        for variant in variants:
            rr=[r for r in records if r['config']==config and all(r['parameters'][k]==v for k,v in variant.items())]
            summary.append({'config':config,'parameters':variant,'n':len(rr),'cognate':sum(r['cognate'] for r in rr),
                            'statuses':dict(Counter(r['status'] for r in rr))})
    (OUT/'sensitivity.json').write_text(json.dumps({'searches':len(records),'cache_hits':hits,'summary':summary},indent=2))
    (OUT/'sensitivity_results.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in records));print(summary);db.close()


if __name__=='__main__':main()
