"""Cache data-quality accounting separately from geometric experiments."""
import sqlite3,json,hashlib
from collections import Counter
import numpy as np
from v3_features import OUT


def main():
    db=sqlite3.connect(OUT/'features.sqlite');h=hashlib.sha256()
    for target,fh in db.execute('SELECT target,feature_hash FROM chains ORDER BY target'):h.update((target+fh).encode())
    key=h.hexdigest();path=OUT/'feature_qc.json'
    if path.exists() and json.loads(path.read_text()).get('dataset_hash')==key:
        print('QC cache hit; no feature traversal needed');return
    totals={};sequences={};lengths={}
    for stratum,payload in db.execute('SELECT stratum,payload FROM chains'):
        c=json.loads(payload);rs=c['residues'];t=totals.setdefault(stratum,Counter());t['chains']+=1;t['CA_sites']+=len(rs)
        t['glycine_fallback']+=sum(r['label']=='G' and r['fallback'] for r in rs)
        t['nonglycine_incomplete_or_unsupported_fallback']+=sum(r['label']!='G' and r['fallback'] for r in rs)
        t['annotation_repaired_chains']+=c['annotation_repaired'];t['observed_only_sequence_chains']+=c['canonical_source']=='observed_only'
        t['zero_CA_chains']+=not rs;t['extra_model_chain_records']+=c['model']>1
        sequences.setdefault(stratum,set()).add(''.join(r['label'] for r in rs));lengths.setdefault(stratum,[]).append(len(rs))
    result={'dataset_hash':key,'strata':{s:{**dict(t),'unique_observed_sequences':len(sequences[s]),
                 'CA_length_quantiles':np.quantile(lengths[s],[0,.25,.5,.75,.95,1]).tolist()} for s,t in totals.items()},
            'interpretation':'glycine fallback is structural, not missing density; non-gly fallback is retained and flagged, never dropped'}
    path.write_text(json.dumps(result,indent=2));print(result);db.close()


if __name__=='__main__':main()
