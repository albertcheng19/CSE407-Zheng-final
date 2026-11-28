import json
from collections import Counter
import numpy as np
from run_study import OUT,DATA
from ma_baseline import read_ca,align


def main():
    motifs={m['id']:m for m in json.loads((OUT/'motifs.json').read_text())}
    diagnoses=[]
    for line in (OUT/'searches.jsonl').read_text().splitlines():
        r=json.loads(line)
        if r['group']!='positive' or r['vicinity']!=6:continue
        m=motifs[r['motif']]
        source=np.array([x['xyz'] for x in m['residues']])
        t=read_ca(DATA/(r['target'][:4]+'.cif.gz'),r['chain'])
        if not r['mapping_available']:reason='cognate_mapping_gap'
        elif not r['cognate_label_compatible']:reason='cognate_label_incompatible'
        else:
            _,_,_,errors=align(source,np.array([t[i]['xyz'] for i in r['cognate_indices']]))
            r['cognate_max_error']=float(errors.max())
            if r['cognate_exact']:reason='exact_cognate'
            elif errors.max()>=3:reason='cognate_geometry_incompatible'
            elif r['status']=='match' and r['lrmsd']<=r['cognate_lrmsd']+1e-9:
                reason='alternative_with_no_worse_lrmsd'
            else:reason='feasible_cognate_missed_by_heuristic'
        diagnoses.append(dict(r,diagnosis=reason))
    payload={'counts':dict(Counter(r['diagnosis'] for r in diagnoses)),'pairs':diagnoses}
    (OUT/'cognate_diagnostics.json').write_text(json.dumps(payload,indent=2))
    print(payload['counts'])


if __name__=='__main__':main()
