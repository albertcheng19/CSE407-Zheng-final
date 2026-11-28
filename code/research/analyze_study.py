"""Reproducible exploratory inference and figures for the frozen CA study."""
import json, csv
from collections import Counter
import numpy as np
from scipy import stats, special
from KDEpy.bw_selection import improved_sheather_jones
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from run_study import OUT, DATA


def auc(positive,negative):
    p,n=np.asarray(positive),np.asarray(negative)
    return float(((p[:,None]<n[None,:])+.5*(p[:,None]==n[None,:])).mean())


def holm(ps):
    ps=np.asarray(ps); order=np.argsort(ps)
    result=np.empty(len(ps)); result[order]=np.minimum(1,np.maximum.accumulate(ps[order]*(len(ps)-np.arange(len(ps)))))
    return result


def score(row):
    return row['lrmsd'] if row['status']=='match' else 3.1


def empirical_p(ref,r):
    return float((1+np.count_nonzero(np.asarray(ref)<=r))/(len(ref)+1))


def kde_model(ref,grid):
    finite=np.asarray(ref); finite=finite[finite<3]
    if len(finite)<10 or np.std(finite)<1e-8:return None,None
    try: bw=float(improved_sheather_jones(finite[:,None]))
    except (ValueError,RuntimeError):return None,None
    if not np.isfinite(bw) or bw<=0:return None,None
    # Gaussian mixture conditioned to the physically allowed RMSD range [0,3].
    raw=special.ndtr((np.asarray(grid)[:,None]-finite)/bw)
    lower=special.ndtr(-finite/bw)
    denom=np.mean(special.ndtr((3-finite)/bw)-lower)
    cdf=np.mean(raw-lower,axis=1)/denom*len(finite)/len(ref)
    return np.clip(cdf,0,len(finite)/len(ref)),bw


def main():
    rows=[json.loads(s) for s in (OUT/'searches.jsonl').read_text().splitlines()]
    motifs=json.loads((OUT/'motifs.json').read_text()); families=json.loads((DATA/'families.json').read_text())
    family_of={t:f['major'] for f in families for t in f['minors']}
    rng=np.random.default_rng(20261105); grid=np.linspace(0,3,151)
    summaries=[]; curves={}; sampling=[]; p_rows=[]
    for motif in motifs:
        mid=motif['id']; baseline=[r for r in rows if r['motif']==mid and r['vicinity']==6]
        evaluation=[r for r in baseline if r['group'] in ('positive','negative') and r['status'] in ('match','no_match')]
        pos=np.array([score(r) for r in evaluation if r['group']=='positive'])
        neg=np.array([score(r) for r in evaluation if r['group']=='negative'])
        a=auc(pos,neg)
        bs=[auc(rng.choice(pos,len(pos)),rng.choice(neg,len(neg))) for _ in range(2000)]
        # Exact family-block relabeling: preserve correlated family targets.
        # Only 12 exchangeable blocks -> coarse p-values; exploratory, not causal.
        block_aucs=[]
        for family in families:
            x=[score(r) for r in evaluation if family_of[r['target']]==family['major']]
            y=[score(r) for r in evaluation if family_of[r['target']]!=family['major']]
            block_aucs.append(auc(x,y) if x and y else 0.)
        pblock=sum(x>=a-1e-12 for x in block_aucs)/len(block_aucs)
        ref_rows=[r for r in baseline if r['group']=='reference']
        resolved=[r for r in ref_rows if r['status'] in ('match','no_match')]
        ref=np.array([score(r) for r in resolved]); finite=ref[ref<3]
        cdf=np.mean(ref[:,None]<=grid[None,:],axis=0)
        smooth,bw=kde_model(ref,grid)
        curves[mid]={'grid':grid,'ecdf':cdf,'kde':smooth}
        sample_size=max(1,int(round(.05*len(ref))))
        sim=[]; sup=[]; finite_counts=[]; conditional_sup=[]
        points=np.unique(ref)
        full_exact=np.searchsorted(np.sort(ref),points,side='right')/len(ref)
        finite_points=np.unique(finite)
        full_cond=np.searchsorted(np.sort(finite),finite_points,side='right')/max(1,len(finite))
        for _ in range(5000):
            sample=rng.choice(ref,sample_size,replace=False)
            sample_finite=sample[sample<3]; finite_counts.append(len(sample_finite))
            if len(sample_finite) and len(finite):
                conditional_sup.append(float(np.max(np.abs(np.searchsorted(np.sort(sample_finite),finite_points,side='right')/len(sample_finite)-full_cond))))
            scdf=np.mean(sample[:,None]<=grid[None,:],axis=0)
            # Exact supremum over observed finite values, not only plotting grid.
            exact=np.searchsorted(np.sort(sample),points,side='right')/len(sample)-full_exact
            sup.append(float(np.max(np.abs(exact))))
            sim.append(scdf)
        low,high=np.quantile(sim,[.025,.975],axis=0)
        curves[mid].update(low=low,high=high)
        # Permutation-calibrated KS distance for ONE fixed disjoint 5/95 split.
        perm=rng.permutation(len(ref)); x=ref[perm[:sample_size]]; y=ref[perm[sample_size:]]
        def ks(x,y):return stats.ks_2samp(x,y,method='asymp').statistic
        split_test=stats.permutation_test((x,y),ks,n_resamples=999,alternative='greater',rng=rng)
        positives=[r for r in baseline if r['group']=='positive']
        entry={'motif':mid,'kind':'geometric_control' if motif['ligand'] is None and mid!='16pk' else
               ('additive_site' if motif['ligand'] and motif['ligand']['name'] in ('GOL','ACT') else 'ligand_or_followup_site'),
               'auc':a,'auc_ci_low':float(np.quantile(bs,.025)),'auc_ci_high':float(np.quantile(bs,.975)),
               'family_block_p':pblock,'positive_n':len(positives),'cognate_correct':sum(r.get('cognate_exact',False) for r in positives),
               'mapping_available':sum(r.get('mapping_available',False) for r in positives),
               'positive_matches':sum(r['status']=='match' for r in positives),
               'reference_counts':dict(Counter(r['status'] for r in ref_rows)),
               'reference_resolved':len(ref),'finite_reference_matches':len(finite),'kde_bw_ISJ':bw,
               'p_resolution':1/(len(ref)+1),'sample_5pct_n':sample_size,
               'sampling_sup_error_median':float(np.median(sup)),
               'sampling_sup_error_q95':float(np.quantile(sup,.95)),
               'sample_finite_count_mean':float(np.mean(finite_counts)),
               'sample_zero_finite_fraction':float(np.mean(np.array(finite_counts)==0)),
               'sample_fewer_than_10_finite_fraction':float(np.mean(np.array(finite_counts)<10)),
               'conditional_finite_sup_error_q95':float(np.quantile(conditional_sup,.95)) if conditional_sup else None,
               'sampling_adequate_delta_0.1':bool(np.quantile(sup,.95)<=.1),
               'split_KS_permutation_p':float(split_test.pvalue)}
        summaries.append(entry); sampling.append(sup)
        for r in evaluation:
            p_rows.append({'motif':mid,'target':r['target'],'group':r['group'],'status':r['status'],
                           'p_empirical':empirical_p(ref,r['lrmsd']) if r['status']=='match' else 1.,
                           'reference_n':len(ref)})
    for item,p,q in zip(summaries,holm([s['family_block_p'] for s in summaries]),holm([s['split_KS_permutation_p'] for s in summaries])):
        item['family_block_p_holm']=float(p);item['split_KS_p_holm']=float(q)
    macro=np.array([r['auc'] for r in summaries])
    macro_bs=rng.choice(macro,(10000,len(macro)),replace=True).mean(1)
    report={'searches':len(rows),'statuses':dict(Counter(r['status'] for r in rows)),
            'macro_auc':float(macro.mean()),'macro_auc_motif_bootstrap_95CI':np.quantile(macro_bs,[.025,.975]).tolist(),
            'cognate_correct':sum(s['cognate_correct'] for s in summaries),'positive_total':73,'motifs':summaries}
    (OUT/'analysis.json').write_text(json.dumps(report,indent=2)+'\n')
    with (OUT/'empirical_pvalues.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(p_rows[0]));w.writeheader();w.writerows(p_rows)
    # Numeric exports accompany every figure.
    np.savez_compressed(OUT/'sampling_errors.npz',errors=np.array(sampling))
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    figs=OUT/'figures';figs.mkdir(exist_ok=True)
    def save(fig,name):
        fig.savefig(figs/(name+'.pdf'),bbox_inches='tight');fig.savefig(figs/(name+'.png'),dpi=220,bbox_inches='tight');plt.close(fig)
    colors={'positive':'#0072B2','negative':'#D55E00'}
    fig,axes=plt.subplots(3,4,figsize=(12,8),sharey=True)
    for ax,m in zip(axes.flat,motifs):
        for gi,g in enumerate(colors):
            rs=[r for r in rows if r['motif']==m['id'] and r['vicinity']==6 and r['group']==g]
            for r in rs:
                y=score(r) if r['status'] in ('match','no_match') else 3.35
                ax.scatter(gi+rng.uniform(-.17,.17),y,s=13,color=colors[g],alpha=.65,
                           marker='o' if r['status']=='match' else 'x')
        ax.set_title(m['id']);ax.set_xticks([0,1],['Same family','Other families']);ax.axhline(3,ls=':',color='gray',lw=.7)
        ax.set_ylim(-.08,3.5)
    fig.supylabel('LRMSD (Å); × at 3.1 = no complete match, 3.35 = unresolved')
    fig.suptitle('Frozen reconstructed CA motifs: all 876 original-target searches');fig.tight_layout();save(fig,'01_lrmsd')
    fig,ax=plt.subplots(figsize=(8,5))
    for i,s in enumerate(summaries):
        ax.errorbar(s['auc'],i,xerr=[[s['auc']-s['auc_ci_low']],[s['auc_ci_high']-s['auc']]],fmt='o',color='#0072B2')
    ax.set_yticks(range(12),[s['motif']+' ['+s['kind']+']' for s in summaries]);ax.invert_yaxis()
    ax.axvline(.5,color='gray',ls='--');ax.set_xlim(0,1.02);ax.set_xlabel('AUC; conditional target bootstrap 95% intervals (exploratory)')
    fig.tight_layout();save(fig,'02_auc')
    fig,axes=plt.subplots(3,4,figsize=(12,8),sharex=True,sharey=True)
    for ax,s in zip(axes.flat,summaries):
        c=curves[s['motif']];ax.fill_between(grid,c['low'],c['high'],alpha=.25,color='#56B4E9',label='5% subsample pointwise 95% band')
        ax.plot(grid,c['ecdf'],color='#0072B2',label='Full resolved panel ECDF')
        if c['kde'] is not None:ax.plot(grid,c['kde'],color='#D55E00',ls='--',label='Truncated Gaussian ISJ KDE')
        ax.set_title(f"{s['motif']}: {s['finite_reference_matches']}/{s['reference_resolved']} finite")
    fig.supxlabel('LRMSD (Å)');fig.supylabel('Unconditional probability of match LRMSD ≤ r')
    axes.flat[0].legend(fontsize=6);fig.tight_layout();save(fig,'03_reference_cdf')
    fig,ax=plt.subplots(figsize=(9,4));ax.boxplot(sampling,tick_labels=[s['motif'] for s in summaries],showfliers=False)
    ax.axhline(.1,color='#D55E00',ls='--',label='Prespecified adequacy tolerance δ=0.10')
    ax.set_ylabel('Supremum CDF error: 5% sample vs resolved panel');ax.tick_params(axis='x',rotation=40)
    ax.legend(fontsize=8);fig.tight_layout();save(fig,'04_sampling')
    fig,axes=plt.subplots(1,2,figsize=(11,4))
    for gi,g in enumerate(colors):
        ps=[r['p_empirical'] for r in p_rows if r['group']==g]
        axes[0].scatter(np.full(len(ps),gi)+rng.uniform(-.15,.15,len(ps)),ps,s=10,alpha=.4,color=colors[g])
    axes[0].set_xticks([0,1],['Same family','Other families']);axes[0].set_yscale('log');axes[0].set_ylabel('Empirical lower-tail p-value (pooled display only)')
    vs=[3.,6.,9.];rates=[]
    for v in vs:
        rs=[r for r in rows if r['group']=='positive' and r['vicinity']==v]
        rates.append(sum(r.get('cognate_exact',False) for r in rs)/73)
    axes[1].plot(vs,rates,'o-',color='#009E73');axes[1].set_xlabel('Augmentation vicinity (Å)');axes[1].set_ylabel('Exact cognate mapping fraction (73 pairs)')
    axes[1].set_ylim(0,1);fig.tight_layout();save(fig,'05_pvalues_sensitivity')
    print(json.dumps({k:v for k,v in report.items() if k!='motifs'},indent=2))


if __name__=='__main__':main()
