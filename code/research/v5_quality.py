"""Account for every reference coordinate and representation fallback."""
import json,sqlite3
from collections import Counter
import numpy as np
from v5_features import OUT,unpack
from v5_matrix import save,sha
from v3_features import digest

def main():
    manifest=json.loads((OUT/'feature_manifest.json').read_text());key=digest([manifest['parser'],sha(__import__('pathlib').Path(__file__))]);path=OUT/'quality_inventory.json'
    if path.exists() and json.loads(path.read_text()).get('key')==key:print('Quality inventory cached',flush=True);return
    db=sqlite3.connect(OUT/'features.sqlite')
    expected=db.execute(
        'SELECT COUNT(*) FROM files WHERE parser=? AND source_sha IS NOT NULL',
        (manifest['parser'],)
    ).fetchone()[0]
    if expected!=manifest['files']:
        raise ValueError(f'Expected {manifest["files"]:,} validated source files; found {expected:,}')
    count=Counter();chains=Counter();lengths=[];models=Counter();strata=Counter()
    for target,payload in db.execute('SELECT target,payload FROM chains ORDER BY target'):
        c=unpack(payload);rs=c['residues'];n=len(rs);lengths.append(n);models[c['model']]+=1;strata[c['stratum']]+=1;count['represented_residues']+=n;chains['total']+=1
        if not n:chains['no_CA_coordinates']+=1
        if any(r['label']!='G' and not r['complete'] for r in rs):chains['incomplete_nongly_sidechain']+=1
        for r in rs:
            count['SC_CA_fallback']+=r['fallback'];count['SC_incomplete_nongly']+=r['label']!='G' and not r['complete'];count['CB_'+r['cb_origin']]+=1;count['TIP_CA_fallback']+=r['tip_fallback']
    assert chains['total']==64602
    save(path,{'key':key,'chain_counts':dict(chains),'residue_counts':dict(count),'strata':dict(strata),'model_counts':dict(models),
        'length_quantiles':dict(zip(['min','q25','median','q75','q95','max'],np.quantile(lengths,[0,.25,.5,.75,.95,1]).tolist())),
        'representation_policy':'Every polymer chain/model retained; no water, ion, ligand or nucleic-acid points. Missing represented sidechain points fall back to CA and are counted. Chains without CA are unresolved/unusable, not negative.'})
    print('Quality inventory complete',dict(chains),flush=True)
if __name__=='__main__':main()
