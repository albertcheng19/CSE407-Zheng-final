"""Outcome-independent complete-sidechain cohort sensitivity, reusing searches."""
import json
import numpy as np
from v4_features import OUT
from v3_analyze import auc,signed_rank_exact

def main():
    features=json.loads((OUT/'evaluation_features.json').read_text());models=json.loads((OUT/'models.json').read_text());rows=[json.loads(s) for s in (OUT/'evaluation_results.jsonl').read_text().splitlines()]
    assert all(r['status'] in ('match','no_match') for r in rows),'Use main AUC uncertainty bounds when search outcomes are unresolved'
    eligible={t for t,c in features.items() if all(r['complete'] for r in c['residues'] if r['label']!='G')}
    metrics=[]
    for m in models:
        source=features[m['source']]
        source_ok=all(source['residues'][i]['complete'] for i in m['source_indices'] if source['residues'][i]['label']!='G')
        subset=[r for r in rows if (r['motif'],r['representation'])==(m['motif'],m['representation']) and r['target'] in eligible] if source_ok else []
        hp=[r for r in subset if r['group']=='HP'];nhp=[r for r in subset if r['group']=='NHP']
        score=lambda r:r['lrmsd'] if r['status']=='match' else 3.1
        value=auc([score(r) for r in hp],[score(r) for r in nhp]) if hp and nhp else None
        metrics.append({'motif':m['motif'],'representation':m['representation'],'source_complete_nongly':source_ok,'HP_n':len(hp),'NHP_n':len(nhp),'auc':value})
    by={(r['motif'],r['representation']):r for r in metrics};delta=[];mids=[]
    for m in models:
        if m['representation']!='ca':continue
        a=by[m['motif'],'ca']['auc'];b=by[m['motif'],'sc']['auc']
        if a is not None and b is not None:delta.append(b-a);mids.append(m['motif'])
    rng=np.random.default_rng(2812);ci=np.quantile(rng.choice(delta,(10000,len(delta)),replace=True).mean(1),[.025,.975]).tolist() if delta else None
    selected={r['target'] for r in rows};result={'cohort':'source motif nongly sidechains complete AND entire target chain nongly sidechains complete; eligibility independent of search results',
        'eligible_selected_targets':len(selected&eligible),'selected_targets_total':len(selected),'metrics':metrics,'paired_SC_CA':{'motifs':mids,'n_motifs':len(mids),'mean_delta_auc':float(np.mean(delta)) if delta else None,
            'bootstrap_95CI':ci,'exact_signed_rank_p':signed_rank_exact(delta) if delta else None},
        'scope':'restricted complete-case sensitivity; changed family/target coverage, not a replacement for all-73 analysis; gly design fallback is not missing density'}
    (OUT/'quality_sensitivity.json').write_text(json.dumps(result,indent=2));print({k:v for k,v in result.items() if k!='metrics'},flush=True)

if __name__=='__main__':main()
