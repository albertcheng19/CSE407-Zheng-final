"""Frozen family/entry/sequence-cluster analyses; no new geometric searches."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import json,hashlib
from collections import Counter,defaultdict
import numpy as np
from v5_features import OUT
from v5_matrix import REPS,load,save,sha,evaluation_path
from v5_statistics import ReferenceCDF,entry_weights,empirical_p,weighted_auc,paired_test,holm,cluster_bootstrap_bounds,entry_event_envelope
from run_pilot import ROOT

POS={'function_supported_EC','function_supported_name','broader_family_supported'}
STRICT=POS-{'broader_family_supported'}
def setup():
    z,manifest=load();info=json.loads((OUT/'chain_inventory.json').read_text());models=manifest['models'];entries=sorted({c['entry'] for c in info});ei={e:i for i,e in enumerate(entries)};entry=np.array([ei[c['entry']] for c in info]);targets={c['target']:i for i,c in enumerate(info)}
    hom=defaultdict(set)
    for line in (ROOT/'pipeline_v4/extended/hits.tsv').read_text().splitlines():
        v=line.split('\t')
        if v[0].startswith('major_') and float(v[2])>=.3 and float(v[12])>=.7 and float(v[10])<=1e-5:hom[v[0][6:]].add(v[1])
    masks={}
    for m in models:
        mid=m['motif']
        if mid not in masks:masks[mid]=np.array([c['sequence_id'] not in hom[mid] and c['entry']!=m['source'].split(':')[1].split('/')[0].upper() for c in info])
    return z,manifest,info,models,entries,ei,entry,targets,masks

def weights(rows):
    n=Counter(r['cluster'] for r in rows);w=np.array([1/n[r['cluster']] for r in rows]);return w/w.sum()

def accuracy(rows,result_lookup,rep):
    if not rows:return None
    w=weights(rows);lower=[];upper=[];clusters=defaultdict(list);states=Counter()
    for r in rows:
        v=result_lookup[(r['motif'],r['sequence_id'],rep)];c=v['cognate'];states['unknown' if c is None else ('correct' if c else 'incorrect')]+=1
        lower.append(float(c is True));upper.append(float(c is not False));clusters[(r['motif'],r['cluster'])].append((lower[-1],upper[-1]))
    cl=np.array([np.mean(v,axis=0) for v in clusters.values()])
    return {'n_sequences':len(rows),'n_clusters':len(cl),'counts':dict(states),'cluster_weighted_bounds':[float(w@lower),float(w@upper)],
        'sequence_cluster_bootstrap_95CI':cluster_bootstrap_bounds(cl[:,0],cl[:,1],seed=901),
        'conservative_cluster_event_95_envelope':entry_event_envelope(cl[:,0],cl[:,1])}

def main():
    z,manifest,info,models,entries,ei,entry,targets,masks=setup();scores=z['scores'];families=sorted(masks);mi={(m['motif'],m['representation']):j for j,m in enumerate(models)}
    candidates=json.loads((OUT/'validation/clustered_candidates.json').read_text());ext=json.loads((OUT/'extended_results.json').read_text());original=[json.loads(s) for s in evaluation_path().read_text().splitlines()]
    lookup={(r['motif'],r['sequence_id'],r['representation']):r for r in ext if r['representative']};p_rows=[];cdf_rows=[];grid=np.linspace(0,3,301)
    # Source entries excluded from every view, target entries excluded per query.
    for m in models:
        mid=m['motif'];rep=m['representation'];x=scores[mi[mid,rep]];src=ei[m['source'].split(':')[1].split('/')[0].upper()] if m['source'].split(':')[1].split('/')[0].upper() in ei else -1
        views={'all_chains':ReferenceCDF(x,entry,entry!=src,False),'entry_balanced':ReferenceCDF(x,entry,entry!=src),'nonhomolog_entry_balanced':ReferenceCDF(x,entry,masks[mid])}
        for name,ref in views.items():
            lo,hi=empirical_p(x,ref.weights,grid);cdf_rows.append({'motif':mid,'representation':rep,'view':name,'chain_models':int(ref.mask.sum()),'entry_units':len(ref.entry_indices),
                'unknown_weight_fraction':ref.unknown/ref.total,'no_match_weight_fraction':float(ref.weights[np.isposinf(x)].sum()/ref.total),
                'rank_floor':1/(1+ref.total),'grid':grid.tolist(),'rank_cdf_lower':lo.tolist(),'rank_cdf_upper':hi.tolist()})
        selected=[r for r in original if (r['motif'],r['representation'])==(mid,rep)]
        selected+=[{**r,'group':'extended','identifier':r['sequence_id']} for r in ext if (r['motif'],r['representation'])==(mid,rep)]
        for r in selected:
            score=r['lrmsd'] if r['status']=='match' else (np.inf if r['status']=='no_match' else np.nan);pid=r['target'].replace('eval:','').split('/')[0].upper();p={k:ref.p(score,ei.get(pid,-1)) for k,ref in views.items()}
            p_rows.append({**r,'p_bounds':p})
        print('Reference CDF / target calibration',mid,rep,flush=True)
    save(OUT/'reference_distributions.json',cdf_rows);save(OUT/'calibrated_targets.json',p_rows)
    significance=[]
    for mid in families:
        for rep in REPS:
            for cohort in ('original','extended_main','extended_strict'):
                rr=[r for r in p_rows if (r['motif'],r['representation'])==(mid,rep) and
                    ((cohort=='original' and r['group']=='HP') or (cohort!='original' and r['group']=='extended' and r['representative'] and r['candidate_status'] in (POS if cohort=='extended_main' else STRICT)))]
                if not rr:continue
                bounds=np.array([r['p_bounds']['nonhomolog_entry_balanced'] for r in rr]);significance.append({'motif':mid,'representation':rep,'cohort':cohort,'n':len(rr),
                    'median_lower_p':float(np.median(bounds[:,0])),'median_upper_p':float(np.median(bounds[:,1])),
                    'max_upper_p':float(bounds[:,1].max()),'definitely_p_le_0_01':int(np.sum(bounds[:,1]<=.01)),
                    'possibly_p_le_0_01':int(np.sum(bounds[:,0]<=.01)),
                    'all_definitely_p_le_0_01':bool(np.all(bounds[:,1]<=.01))})
    save(OUT/'significance_summary.json',significance)
    # Representation-specific valid coverage is not allowed to select the point-AUC cohort.
    # All five representations share resolved null units and resolved HP units.
    metrics=[]
    for mid in families:
        rows=[r for r in candidates if r['motif']==mid];indices=[mi[mid,r] for r in REPS];common_null=masks[mid]&np.all(~np.isnan(scores[indices]),axis=0)
        point_refs={rep:ReferenceCDF(scores[mi[mid,rep]],entry,common_null) for rep in REPS}
        bound_refs={rep:(ReferenceCDF(np.nan_to_num(scores[mi[mid,rep]],nan=0.,posinf=np.inf),entry,masks[mid]),ReferenceCDF(np.nan_to_num(scores[mi[mid,rep]],nan=np.inf,posinf=np.inf),entry,masks[mid])) for rep in REPS}
        for cohort,statuses in [('main',POS),('strict',STRICT)]:
            accepted=[r for r in rows if r['candidate_status'] in statuses];common=[r for r in accepted if all(lookup[mid,r['sequence_id'],rep]['status'] in ('match','no_match') for rep in REPS)]
            for rep in REPS:
                j=mi[mid,rep];allw=weights(accepted) if accepted else np.array([]);cw=weights(common) if common else np.array([]);lo=[];hi=[];points=[]
                for r in accepted:
                    c=lookup[mid,r['sequence_id'],rep];value=scores[j,targets[c['target']]];excluded=ei[c['entry']]
                    lo.append(bound_refs[rep][0].auc(np.inf if np.isnan(value) else value,excluded));hi.append(bound_refs[rep][1].auc(0. if np.isnan(value) else value,excluded))
                for r in common:
                    c=lookup[mid,r['sequence_id'],rep];points.append(point_refs[rep].auc(scores[j,targets[c['target']]],ei[c['entry']]))
                metrics.append({'motif':mid,'representation':rep,'cohort':cohort,'positive_sequences':len(accepted),'positive_clusters':len({r['cluster'] for r in accepted}),
                    'common_resolved_positives':len(common),'null_chain_models':int(masks[mid].sum()),'null_entries':len(set(entry[masks[mid]])),'common_resolved_nulls':int(common_null.sum()),
                    'auc':float(cw@points) if len(cw) else None,'auc_full_uncertainty_bounds':[float(allw@lo),float(allw@hi)] if len(allw) else None,'accuracy':accuracy(accepted,lookup,rep)})
    # Conflicting annotated homologs are difficult negatives, not background-random proteins.
    hard=[]
    for mid in families:
        pos=[r for r in candidates if r['motif']==mid and r['candidate_status'] in POS];neg=[r for r in candidates if r['motif']==mid and r['candidate_status']=='function_conflict']
        p=[r for r in pos if all(lookup[mid,r['sequence_id'],rep]['status'] in ('match','no_match') for rep in REPS)];n=[r for r in neg if all(lookup[mid,r['sequence_id'],rep]['status'] in ('match','no_match') for rep in REPS)]
        if not p or not n:continue
        for rep in REPS:
            ps=[scores[mi[mid,rep],targets[lookup[mid,r['sequence_id'],rep]['target']]] for r in p];ns=[scores[mi[mid,rep],targets[lookup[mid,r['sequence_id'],rep]['target']]] for r in n]
            hard.append({'motif':mid,'representation':rep,'positive_sequences':len(p),'negative_sequences':len(n),'auc':weighted_auc(ps,weights(p),ns,weights(n))})
    contrasts=[]
    for cohort in ('main','strict'):
        by={(r['motif'],r['representation']):r['auc'] for r in metrics if r['cohort']==cohort}
        bounds={(r['motif'],r['representation']):r['auc_full_uncertainty_bounds'] for r in metrics if r['cohort']==cohort}
        for rep in REPS[1:]:
            eligible=[mid for mid in families if by[mid,rep] is not None and by[mid,'ca'] is not None]
            full=[mid for mid in families if bounds[mid,rep] is not None and bounds[mid,'ca'] is not None]
            effect_bounds=[float(np.mean([bounds[mid,rep][0]-bounds[mid,'ca'][1] for mid in full])),float(np.mean([bounds[mid,rep][1]-bounds[mid,'ca'][0] for mid in full]))]
            contrasts.append({'cohort':cohort,'representation':rep,'motifs':eligible,'full_cohort_effect_motifs':full,'full_cohort_mean_effect_bounds':effect_bounds,**paired_test([by[mid,rep]-by[mid,'ca'] for mid in eligible])})
    mainsec=[c for c in contrasts if c['cohort']=='main' and c['representation'] in ('cb','tip','dual')]
    for c,p in zip(mainsec,holm([c['exact_signed_rank_p'] for c in mainsec])):c['Holm_secondary_p']=p
    # Current fixed 73-target study is a separate cohort from external validation.
    original_metrics=[]
    for mid in families:
        for rep in REPS:
            rows=[r for r in original if (r['motif'],r['representation'])==(mid,rep)];hp=[r for r in rows if r['group']=='HP'];nh=[r for r in rows if r['group']=='NHP'];score=lambda r:r['lrmsd'] if r['status']=='match' else np.inf
            original_metrics.append({'motif':mid,'representation':rep,'n_hp':len(hp),'cognate':sum(r['operational_cognate'] is True for r in hp),'truth_unknown':sum(not r['operational_truth_unique'] for r in hp),
                'auc':weighted_auc([score(r) for r in hp],np.ones(len(hp)),[score(r) for r in nh],np.ones(len(nh)))})
    original_contrasts=[]
    for rep in REPS[1:]:
        by={(r['motif'],r['representation']):r for r in original_metrics};original_contrasts.append({'representation':rep,**paired_test([by[mid,rep]['auc']-by[mid,'ca']['auc'] for mid in families])})
    chain_robustness=[];by_candidate=defaultdict(list)
    for r in ext:by_candidate[r['motif'],r['sequence_id'],r['representation']].append(r)
    for mid in families:
        accepted=[r for r in candidates if r['motif']==mid and r['candidate_status'] in POS];cw=weights(accepted)
        for rep in REPS:
            lower=[];upper=[];nchains=multi=status_var=cognate_var=0;cluster_values=defaultdict(list)
            for r in accepted:
                rr=by_candidate[mid,r['sequence_id'],rep];nchains+=len(rr);multi+=len(rr)>1
                status_var+=len({c['status'] for c in rr})>1;known=[c['cognate'] for c in rr if c['cognate'] is not None]
                cognate_var+=len(set(known))>1
                lo=float(np.mean([c['cognate'] is True for c in rr]));hi=float(np.mean([c['cognate'] is not False for c in rr]));lower.append(lo);upper.append(hi);cluster_values[r['cluster']].append([lo,hi])
            cl=np.array([np.mean(v,axis=0) for v in cluster_values.values()])
            chain_robustness.append({'motif':mid,'representation':rep,'candidates':len(accepted),'chain_models':nchains,'multi_chain_candidates':multi,
                'mixed_search_status_candidates':status_var,'mixed_known_cognate_candidates':cognate_var,'nested_cluster_sequence_chain_accuracy_bounds':[float(cw@lower),float(cw@upper)],
                'sequence_cluster_bootstrap_95CI':cluster_bootstrap_bounds(cl[:,0],cl[:,1],seed=902)})
    save(OUT/'extension_analysis.json',{'metrics':metrics,'contrasts':contrasts,'hard_negative_metrics':hard,'candidate_counts':dict(Counter(r['candidate_status'] for r in candidates)),
        'original_metrics':original_metrics,'original_contrasts':original_contrasts,'chain_robustness':chain_robustness,'inference_scope':'exact signed ranks assume exchangeable signs/symmetric motif differences; bootstrap uncertainty conditional on these 12 motif families; full unknown mass retained separately'})
    print('Extension and original-cohort analyses complete',flush=True)
if __name__=='__main__':main()
