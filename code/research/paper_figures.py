"""Claim-by-claim paper figures, including density resampling at 5% and 10%."""
import json,csv
from collections import Counter
import numpy as np
from scipy import special,stats
from KDEpy.bw_selection import improved_sheather_jones
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from analyze_study import score,kde_model
from run_study import OUT,DATA

ORDER=['1finA','1a3k','1a6m','1aky','1amk','1bqk','1f8eA','3lzt','7a3hA','1ukrA','16pk','1juk']


def density_basis(values,grid,bw):
    """Each Gaussian kernel is normalized over physical finite-match [0,3]."""
    z=(np.asarray(grid)[:,None]-values[None,:])/bw
    norm=special.ndtr((3-values)/bw)-special.ndtr(-values/bw)
    return np.exp(-.5*z*z)/(np.sqrt(2*np.pi)*bw*norm)


def main():
    rows=[json.loads(s) for s in (OUT/'searches.jsonl').read_text().splitlines()]
    metrics=json.loads((OUT/'analysis.json').read_text())
    by_motif={m['motif']:m for m in metrics['motifs']}
    families=json.loads((DATA/'families.json').read_text())
    panel=json.loads((OUT/'reference_panel.json').read_text()); n=len(panel)
    figs=OUT/'paper_figures';figs.mkdir(exist_ok=True)
    rng=np.random.default_rng(5262026)
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    def save(fig,name):
        fig.savefig(figs/(name+'.pdf'),bbox_inches='tight');fig.savefig(figs/(name+'.png'),dpi=220,bbox_inches='tight');plt.close(fig)
    fig,ax=plt.subplots(figsize=(12,7));ax.axis('off')
    cells=[[f['major'],str(len(f['minors'])),', '.join(f['minors'])] for f in families]
    table=ax.table(cellText=cells,colLabels=['Major / motif','Minor count','Minor structures'],loc='center',cellLoc='left',colWidths=[.12,.1,.78])
    table.auto_set_font_size(False);table.set_fontsize(8);table.scale(1,2)
    ax.set_title('Figure 1 reproduction: twelve families, 73 minor targets')
    save(fig,'Fig1_families')
    fig,ax=plt.subplots(figsize=(11,4.8))
    for i,mid in enumerate(ORDER):
        for g,offset,col in [('positive',-.11,'#0072B2'),('negative',.11,'#D55E00')]:
            rs=[r for r in rows if r['motif']==mid and r['group']==g and r['vicinity']==6]
            for r in rs:
                y=score(r) if r['status'] in ('match','no_match') else 3.4
                ax.plot(i+offset,y,'_' if r['status']=='match' else 'x',color=col,alpha=.7,markersize=5)
    ax.set_xticks(range(12),ORDER,rotation=45);ax.set_ylabel('LRMSD (Å)');ax.set_ylim(-.04,3.5)
    ax.axhline(3.1,color='gray',ls=':',lw=.7);ax.text(11.5,3.13,'× no complete match',ha='right',fontsize=8)
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([],[],color='#0072B2',marker='_',ls='',label='Same family (HP)'),
                       Line2D([],[],color='#D55E00',marker='_',ls='',label='Other families (NHP)')],loc='upper left')
    ax.set_title('Figure 2 reproduction: reconstructed CA motifs, unchanged target families');fig.tight_layout();save(fig,'Fig2_LRMSD')
    grid=np.linspace(0,3,181); all_sampling=[]; density_records={}
    for mid in ORDER:
        refs=[r for r in rows if r['motif']==mid and r['group']=='reference']
        resolved=[r for r in refs if r['status'] in ('match','no_match')]
        values=np.array([score(r) for r in resolved]); finite=values[values<3]
        _,bw=kde_model(values,grid)
        pts=np.unique(values);full_ecdf=np.searchsorted(np.sort(values),pts,side='right')/len(values)
        cdf=np.searchsorted(np.sort(finite),grid,side='right')/max(1,len(finite))
        basis=density_basis(finite,grid,bw) if bw else None
        for fraction in (.05,.10):
            size=max(1,round(fraction*len(values)))
            reps=[];sup=[];small=0;empty=0;times=[];condsup=[]
            full_times=np.array([r['seconds'] for r in resolved])
            full_sum=full_times.sum()
            finite_pts=np.unique(finite)
            finite_cdf=np.searchsorted(np.sort(finite),finite_pts,side='right')/max(1,len(finite))
            # Fixed full-panel ISJ bandwidth: conditional sampling variability,
            # not uncertainty from re-estimating bandwidth on sparse samples.
            index_to_finite=np.full(len(values),-1,int);index_to_finite[np.flatnonzero(values<3)]=np.arange(len(finite))
            for _ in range(5000):
                ix=rng.choice(len(values),size,replace=False);v=values[ix]
                sup.append(float(np.max(np.abs(np.searchsorted(np.sort(v),pts,side='right')/size-full_ecdf))))
                fi=index_to_finite[ix];fi=fi[fi>=0]
                empty+=len(fi)==0;small+=len(fi)<10
                if len(fi):
                    fc=np.sort(finite[fi]);condsup.append(float(np.max(np.abs(np.searchsorted(fc,finite_pts,side='right')/len(fc)-finite_cdf))))
                if basis is not None and len(fi)>=2:
                    if mid=='3lzt':
                        # Primary Figure 3 refits smoothing on every usable draw.
                        # Failed sparse-sample bandwidth estimates are counted,
                        # not silently replaced with a reassuring narrow band.
                        try:
                            sbw=float(improved_sheather_jones(finite[fi,None]))
                            if np.isfinite(sbw) and sbw>0:
                                reps.append(density_basis(finite[fi],grid,sbw).mean(1))
                        except (ValueError,RuntimeError):
                            pass
                    else:
                        reps.append(basis[:,fi].mean(1))
                times.append(1-full_times[ix].sum()/full_sum if full_sum else 0)
            d={'motif':mid,'fraction':fraction,'resolved_n':len(values),'finite_n':len(finite),
               'sample_size':size,'replicates':5000,'zero_finite_rate':empty/5000,
               'density_bandwidth_rule':'ISJ refit each usable subsample' if mid=='3lzt' else 'fixed full-panel ISJ',
               'under10_finite_rate':small/5000,'density_replicates_usable':len(reps),
               'cdf_sup_error_q95':float(np.quantile(sup,.95)),
               'conditional_cdf_sup_error_q95':float(np.quantile(condsup,.95)) if condsup else None,
               'replayed_search_time_saving_median':float(np.median(times)),
               'cdf_adequate_delta_0_10':bool(np.quantile(sup,.95)<=.10)}
            all_sampling.append(d)
            if reps:
                low,high=np.quantile(reps,[.025,.975],axis=0)
                density_records[(mid,fraction)]={'mean':basis.mean(1),'low':low,'high':high,'bandwidth':bw}
    fig,axes=plt.subplots(1,2,figsize=(10,4),sharey=True)
    for ax,fraction in zip(axes,[.05,.10]):
        mid='3lzt';d=density_records.get((mid,fraction))
        row=next(r for r in all_sampling if r['motif']==mid and r['fraction']==fraction)
        if d:
            ax.fill_between(grid,d['low'],d['high'],color='#56B4E9',alpha=.35,label='Pointwise 95% subsampling band')
            ax.plot(grid,d['mean'],color='black',label='Full-panel finite-match density')
        ax.set_title(f"3lzt: {fraction:.0%} samples, {row['finite_n']} finite reference matches")
        ax.set_xlabel('LRMSD (Å)');ax.legend(fontsize=7)
    axes[0].set_ylabel('Conditional finite-match density (Å⁻¹)')
    fig.suptitle('Figure 3 reproduction: 5,000 draws; ISJ refit per usable subsample')
    fig.tight_layout();save(fig,'Fig3_density_sampling')
    # Diagnostic: all motifs, so 3lzt is not selected post hoc as an easy case.
    fig,axes=plt.subplots(3,4,figsize=(12,8))
    for ax,mid in zip(axes.flat,ORDER):
        for fraction,col in [(.05,'#0072B2'),(.10,'#D55E00')]:
            d=density_records.get((mid,fraction))
            if d:
                ax.fill_between(grid,d['low'],d['high'],color=col,alpha=.15)
                ax.plot(grid,d['mean'],color=col,lw=.8,label=f'{fraction:.0%}')
        ax.set_title(mid)
    axes.flat[0].legend();fig.supxlabel('LRMSD (Å)');fig.supylabel('Conditional finite-match density (Å⁻¹)')
    fig.tight_layout();save(fig,'Fig3_all_motifs')
    pvalues=[]
    fig,axes=plt.subplots(2,1,figsize=(11,8),sharex=True)
    for i,mid in enumerate(ORDER):
        refs=[score(r) for r in rows if r['motif']==mid and r['group']=='reference' and r['status'] in ('match','no_match')]
        refs=np.array(refs);finite=refs[refs<3]
        for r in rows:
            if r['motif']!=mid or r['vicinity']!=6 or r['group'] not in ('positive','negative'):continue
            if r['status'] not in ('match','no_match'):continue
            c=np.count_nonzero(finite<=r['lrmsd']) if r['status']=='match' else 0
            p=(1+c)/(len(refs)+1) if r['status']=='match' else 1
            pc=(1+c)/(len(finite)+1) if r['status']=='match' else 1
            col='#0072B2' if r['group']=='positive' else '#D55E00';offset=-.1 if r['group']=='positive' else .1
            for ax,val in zip(axes,[p,pc]):ax.plot(i+offset,val,'_',color=col,alpha=.65,markersize=5)
            pvalues.append({'motif':mid,'target':r['target'],'group':r['group'],'p_unconditional':p,'p_conditional':pc})
    for ax,label in zip(axes,['Unconditional: nonmatches retained','Conditional on finite reference match']):
        ax.set_yscale('log');ax.set_ylim(1e-4,1.2);ax.axhline(.1,color='gray',ls=':',lw=.7)
        ax.axhline(.01,color='gray',ls=':',lw=.7);ax.set_ylabel('Empirical lower-tail p');ax.set_title(label)
    axes[-1].set_xticks(range(12),ORDER,rotation=45)
    fig.suptitle('Figure 4 reproduction: same target pairs as Figure 2; HP blue / NHP orange')
    fig.tight_layout();save(fig,'Fig4_pvalues')
    fig,axes=plt.subplots(1,2,figsize=(11,4))
    x=np.arange(12)
    for fraction,col in [(.05,'#0072B2'),(.10,'#D55E00')]:
        rr=[next(r for r in all_sampling if r['motif']==m and r['fraction']==fraction) for m in ORDER]
        axes[0].plot(x,[r['cdf_sup_error_q95'] for r in rr],'o-',label=f'{fraction:.0%}',color=col)
        axes[1].plot(x,[r['under10_finite_rate'] for r in rr],'o-',label=f'{fraction:.0%}',color=col)
    for ax in axes:ax.set_xticks(x,ORDER,rotation=55);ax.legend()
    axes[0].axhline(.1,ls=':',color='gray');axes[0].set_ylabel('95th percentile unconditional CDF sup error')
    axes[1].set_ylabel('Fraction of samples with <10 finite matches')
    fig.tight_layout();save(fig,'sampling_5_vs_10')
    with (OUT/'paper_sampling.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(all_sampling[0]));w.writeheader();w.writerows(all_sampling)
    with (OUT/'paper_pvalues.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(pvalues[0]));w.writeheader();w.writerows(pvalues)
    np.savez_compressed(OUT/'density_bands.npz',grid=grid,**{f'{m}_{int(fr*100)}_{key}':d[key]
                          for (m,fr),d in density_records.items() for key in ('mean','low','high')})
    # Claim-level auditing is based on fixed criteria, never on visual resemblance.
    summary={'panel_n':n,'fraction_of_subset':n/17121,'reference_tasks':12*n,
             'positive_n':73,'cognate_correct':metrics['cognate_correct'],
             'auc_above_half':[m for m in ORDER if by_motif[m]['auc']>.5],
             'paper_exception_aucs':{m:by_motif[m]['auc'] for m in ['1amk','1f8eA','1finA']},
             'sampling':all_sampling,
             'HP_p_below_0_01_fraction':float(np.mean([p['p_unconditional']<=.01 for p in pvalues if p['group']=='positive'])),
             'NHP_p_above_0_1_fraction':float(np.mean([p['p_unconditional']>.1 for p in pvalues if p['group']=='negative']))}
    (OUT/'paper_claims.json').write_text(json.dumps(summary,indent=2))
    print(json.dumps({k:v for k,v in summary.items() if k!='sampling'},indent=2))


if __name__=='__main__':main()
