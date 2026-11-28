"""Entry-disjoint rarity calibration, release-date contrast, and tail diagnostics."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import json,hashlib
import numpy as np
from v5_analysis import setup
from v5_features import OUT
from v5_matrix import save,REPS,sha
from v5_statistics import entry_weights,empirical_p,leave_entry_out_p_all,cluster_bootstrap_bounds,entry_event_envelope,paired_test,holm,ReferenceCDF

def fractions_by_entry(entry,mask,lower,upper):
    ee=entry[mask];groups,inverse,counts=np.unique(ee,return_inverse=True,return_counts=True)
    lo=np.bincount(inverse,weights=lower,minlength=len(groups))/counts;hi=np.bincount(inverse,weights=upper,minlength=len(groups))/counts
    return groups,lo,hi

def standardized_date_bounds(scores,entry,mask,old,strata,min_entries=10):
    counts=np.bincount(entry[mask],minlength=len(old));known=((scores[mask]<=1.)&~np.isnan(scores[mask])).astype(float)
    low=np.divide(np.bincount(entry[mask],weights=known,minlength=len(old)),counts,out=np.zeros(len(old)),where=counts>0)
    unk=np.divide(np.bincount(entry[mask],weights=np.isnan(scores[mask]).astype(float),minlength=len(old)),counts,out=np.zeros(len(old)),where=counts>0);high=low+unk
    eligible=(counts>0)&(strata>=0);rows=[];supported=np.zeros(len(old),bool)
    for s in np.unique(strata[eligible]):
        a=eligible&old&(strata==s);b=eligible&(~old)&(strata==s)
        if a.sum()<min_entries or b.sum()<min_entries:continue
        supported|=a|b;rows.append({'stratum':int(s),'early_entries':int(a.sum()),'late_entries':int(b.sum()),'pooled_entries':int(a.sum()+b.sum()),
            'difference_bounds':[float(low[b].mean()-high[a].mean()),float(high[b].mean()-low[a].mean())]})
    weights=np.array([r['pooled_entries'] for r in rows],float);weights=weights/weights.sum() if len(weights) else weights
    return {'difference_bounds':(weights@np.array([r['difference_bounds'] for r in rows])).tolist() if rows else None,'strata':rows,
        'early_common_support_fraction':float(np.sum(supported&old)/np.sum((counts>0)&old)),
        'late_common_support_fraction':float(np.sum(supported&(~old))/np.sum((counts>0)&(~old)))}

def main():
    z,manifest,info,models,entries,ei,entry,targets,masks=setup();scores=z['scores'];fold=np.array([int(hashlib.sha256(('entry-fold-721:'+e).encode()).hexdigest()[:8],16)%2 for e in entries]);calibration=[];dates=json.loads((OUT/'entry_dates.json').read_text())
    release=[dates[e].get('rcsb_accession_info',{}).get('initial_release_date') for e in entries];assert all(release)
    old=np.array([d[:10]<='2003-08-17' for d in release]);grid=np.linspace(0,3,121);date_rows=[];date_p=[]
    mean_length=np.bincount(entry,weights=[c.get('length',200) for c in info],minlength=len(entries))/np.bincount(entry,minlength=len(entries));length_group=np.digitize(mean_length,[150,300,600])
    resolution=[]
    for e in entries:
        values=[float(v) for v in dates[e].get('rcsb_entry_info',{}).get('resolution_combined',[]) or [] if isinstance(v,(int,float)) and np.isfinite(v)];resolution.append(min(values) if values else np.nan)
    resolution=np.array(resolution);strata=4*np.digitize(resolution,[1.5,1.8],right=True)+length_group;strata[~np.isfinite(resolution)]=-1;standardized=[]
    loo_lo=np.full(scores.shape,np.nan);loo_hi=np.full(scores.shape,np.nan);fold_lo=np.full(scores.shape,np.nan);fold_hi=np.full(scores.shape,np.nan)
    original=[r for r in json.loads((OUT/'calibrated_targets.json').read_text()) if r['group']=='HP']
    for j,m in enumerate(models):
        mid=m['motif'];rep=m['representation'];x=scores[j];mask=masks[mid];fold_rows=[];loo_lo[j],loo_hi[j]=leave_entry_out_p_all(x,entry,mask)
        standardized.append({'motif':mid,'representation':rep,**standardized_date_bounds(x,entry,mask,old,strata)})
        for f in (0,1):
            cal=mask&(fold[entry]!=f);test=mask&(fold[entry]==f);w=entry_weights(entry,cal);lo,hi=empirical_p(x,w,x[test]);diag=[]
            fold_lo[j,test]=lo;fold_hi[j,test]=hi
            for alpha in (.01,.05,.001):
                groups,el,eh=fractions_by_entry(entry,test,(hi<=alpha).astype(float),(lo<=alpha).astype(float))
                diag.append({'alpha':alpha,'entry_balanced_event_bounds':[float(el.mean()),float(eh.mean())],
                    'entry_bootstrap_95CI':cluster_bootstrap_bounds(el,eh,seed=701+f),'conservative_entry_event_95_envelope':entry_event_envelope(el,eh)})
            fold_rows.append({'test_fold':f,'calibration_entries':len(set(entry[cal])),'test_entries':len(set(entry[test])),
                'calibration_chains':int(cal.sum()),'test_chains':int(test.sum()),'rank_floor':1/(1+w.sum()),
                'reference_unknown_weight_fraction':float(w[np.isnan(x)].sum()/w.sum()),'diagnostics':diag})
        calibration.append({'motif':mid,'representation':rep,'folds':fold_rows})
        views={}
        for name,select in [('pre2003',old[entry]),('post2003',~old[entry])]:
            mm=mask&select;w=entry_weights(entry,mm);total=w.sum();known=~np.isnan(x)
            empirical_lo=np.array([w[known&(x<=q)].sum()/total for q in grid]);empirical_hi=empirical_lo+w[~known].sum()/total
            ref=ReferenceCDF(x,entry,mm);views[name]=ref
            date_rows.append({'motif':mid,'representation':rep,'period':name,'entry_count':len(set(entry[mm])),'chain_count':int(mm.sum()),
                'grid':grid.tolist(),'cdf_lower':empirical_lo.tolist(),'cdf_upper':empirical_hi.tolist(),'unknown_fraction':ref.unknown/ref.total,
                'no_match_fraction':float(w[np.isposinf(x)].sum()/total),'cdf_at_1_bounds':[float(w[known&(x<=1.)].sum()/total),float((w[known&(x<=1.)].sum()+w[~known].sum())/total)]})
        for r in original:
            if (r['motif'],r['representation'])!=(mid,rep):continue
            q=r['lrmsd'] if r['status']=='match' else (np.inf if r['status']=='no_match' else np.nan);pid=r['target'].replace('eval:','').split('/')[0].upper()
            date_p.append({'motif':mid,'representation':rep,'identifier':r['identifier'],'target':r['target'],'p_bounds':{k:v.p(q,ei.get(pid,-1)) for k,v in views.items()}})
        print('Two-fold calibration / release-date analysis',mid,rep,flush=True)
    comparisons=[]
    for rep in REPS:
        rr=[r for r in date_rows if r['representation']==rep];by={(r['motif'],r['period']):r for r in rr};mids=sorted(masks)
        lower=[by[mid,'post2003']['cdf_at_1_bounds'][0]-by[mid,'pre2003']['cdf_at_1_bounds'][1] for mid in mids];upper=[by[mid,'post2003']['cdf_at_1_bounds'][1]-by[mid,'pre2003']['cdf_at_1_bounds'][0] for mid in mids]
        # Common-resolved point endpoint uses the same mask in both date strata;
        # unresolved mass is additionally reported as a full-cohort interval.
        differences=[]
        for mid in mids:
            ii=[j for j,m in enumerate(models) if m['motif']==mid];common=masks[mid]&np.all(~np.isnan(scores[ii]),axis=0);x=scores[next(j for j,m in enumerate(models) if (m['motif'],m['representation'])==(mid,rep))]
            value=[]
            for era in (old[entry],~old[entry]):
                w=entry_weights(entry,common&era);value.append(float(w[x<=1.].sum()/w.sum()))
            differences.append(value[1]-value[0])
        comparisons.append({'representation':rep,'motifs':mids,'full_cohort_mean_difference_bounds':[float(np.mean(lower)),float(np.mean(upper))],**paired_test(differences)})
    ext=json.loads((OUT/'extension_analysis.json').read_text());h1=next(c for c in ext['contrasts'] if c['cohort']=='main' and c['representation']=='sc');x1=next(c for c in comparisons if c['representation']=='ca');adjusted=holm([h1['exact_signed_rank_p'],x1['exact_signed_rank_p']])
    save(OUT/'primary_inference.json',{'external_SC_CA':{**h1,'Holm_primary_p':adjusted[0]},'release_date_CA':{**x1,'Holm_primary_p':adjusted[1]},
        'interpretation':'Two primary hypotheses fixed before extended scoring. Date contrast is current-coordinate composition, not historic reconstruction or a causal effect of database size.'})
    save(OUT/'calibration.json',{'design':'two deterministic entry-disjoint folds, 5000 entry bootstrap draws, source-entry and detected motif-homolog exclusion',
        'diagnostic_scope':'geometric rarity ranks, not functional false-positive probabilities; sequence relatedness across entries limits independence', 'models':calibration})
    save(OUT/'date_analysis.json',{'cutoff':'2003-08-17','entry_counts':{'pre2003':int(old.sum()),'post2003':int((~old).sum())},'distributions':date_rows,'original_target_p':date_p,'contrasts':comparisons,
        'standardization':{'plan':json.loads((OUT/'composition_sensitivity_plan.json').read_text()) if (OUT/'composition_sensitivity_plan.json').exists() else {},'models':standardized}})
    np.savez_compressed(OUT/'reference_pvalues.npz',leave_entry_out_lower=loo_lo,leave_entry_out_upper=loo_hi,heldout_fold_lower=fold_lo,heldout_fold_upper=fold_hi,fold_by_entry=fold)
    save(OUT/'reference_pvalue_manifest.json',{'matrix_sha256':manifest['matrix_sha256'],'pvalues_sha256':sha(OUT/'reference_pvalues.npz'),'shape':list(scores.shape),
        'row_column_order':'models in matrix_manifest.json, chains in chain_inventory.json','leave_entry_out':'primary motif-nonhomolog, source-entry-excluded reference; whole target entry removed for all chain queries',
        'heldout_fold':'two entry-disjoint folds, NaN for source/detected homolog units excluded from diagnostic cohort'})
if __name__=='__main__':main()
