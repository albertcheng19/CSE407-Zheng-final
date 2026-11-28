"""Generate all current report figures directly from frozen numerical artifacts."""
from pathlib import Path
import sys,json,csv
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from v5_features import OUT
from v5_matrix import REPS,evaluation_path

F=ROOT/'course_report/figures';F.mkdir(exist_ok=True)
COLORS={'ca':'#222222','cb':'#0072B2','sc':'#D55E00','tip':'#009E73','dual':'#CC79A7'}
NAMES={'ca':r'C$\alpha$','cb':r'C$\beta$','sc':'Centroid','tip':'Representative atom','dual':'Dual point'}
STYLES={'ca':'-','cb':'--','sc':'-','tip':':','dual':'-.'}
plt.rcParams.update({'font.family':'serif','font.serif':['Times New Roman','DejaVu Serif'],'font.size':9,'axes.titlesize':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'ps.fonttype':42,'legend.frameon':False,'axes.grid':True,'grid.alpha':.13,'savefig.bbox':'tight'})
def read(n):return json.loads((OUT/n).read_text())
def finish(fig,name,title=None):
    if title:fig.suptitle(__import__('textwrap').fill(title,88),fontsize=11)
    fig.tight_layout(rect=(0,0,1,.93) if title else None);fig.savefig(F/(name+'.pdf'));fig.savefig(F/(name+'.png'),dpi=300);plt.close(fig)
def legend(fig):
    fig.legend([Line2D([0],[0],color=COLORS[r],ls=STYLES[r],marker='o',markersize=3) for r in REPS],[NAMES[r] for r in REPS],loc='upper center',ncol=5,bbox_to_anchor=(.5,1.03),fontsize=8)

def main():
    analysis=read('extension_analysis.json');families=sorted({r['motif'] for r in analysis['metrics']});original=[json.loads(s) for s in evaluation_path().read_text().splitlines()]
    candidates=read('validation/clustered_candidates.json');pvals=read('calibrated_targets.json');distributions=read('reference_distributions.json');date=read('date_analysis.json')
    # Original-paper-style CA HP/NHP LRMSD scatter, every original target shown.
    target_order=sorted({r['identifier'] for r in original});tx={t:i for i,t in enumerate(target_order)};fig,axes=plt.subplots(4,3,figsize=(9,10.5),sharex=True,sharey=True)
    for mid,ax in zip(families,axes.flat):
        rows=[r for r in original if r['motif']==mid and r['representation']=='ca']
        for group,color,marker,size in [('NHP','#999999','.',16),('HP','#D55E00','o',24)]:
            rr=[r for r in rows if r['group']==group];ax.scatter([tx[r['identifier']] for r in rr],[r['lrmsd'] if r['status']=='match' else 3.3 for r in rr],s=size,c=color,marker=marker,alpha=.8,label=group)
        ax.axhline(3.,ls=':',color='#aaaaaa');ax.set_title(mid);ax.set_ylim(-.05,3.5)
    for ax in axes[-1]:ax.set_xlabel('Original target index')
    for ax in axes[:,0]:ax.set_ylabel('CA LRMSD (Å)')
    axes[0,0].legend(fontsize=8);finish(fig,'Fig1_original_LRMSD','Original 73 targets: complete matches; no-match shown at 3.3 Å')
    fig,ax=plt.subplots(figsize=(12,4));family_data=json.loads((ROOT/'data/families.json').read_text());table_rows=[]
    for family in family_data:
        mid=family['major'];m=next(m for m in read('matrix_manifest.json')['models'] if m['motif']==mid)
        table_rows.append([mid,str(len(m['source_indices'])),str(len(family['minors'])),', '.join(family['minors'])])
    ax.axis('off');table=ax.table(cellText=table_rows,colLabels=['Major motif','Residues','Minor targets','Minor structure identifiers'],loc='center',cellLoc='left',colWidths=[.1,.08,.1,.72]);table.auto_set_font_size(False);table.set_fontsize(8);table.scale(1,1.5)
    finish(fig,'Fig0_original_families','Original 12 families and 73 minor targets')
    # Pair every representation within each family, separate cohorts.
    fig,axes=plt.subplots(2,1,figsize=(8,7),sharey=True)
    for ax,rows,title in [(axes[0],analysis['original_metrics'],'Original target cohort'),(axes[1],[r for r in analysis['metrics'] if r['cohort']=='main'],'Extended annotated cohort')]:
        for rep in REPS:
            rr={r['motif']:r for r in rows if r['representation']==rep};values=[rr[mid]['auc'] if rr[mid]['auc'] is not None else np.nan for mid in families]
            ax.plot(range(12),values,ls=STYLES[rep],marker='o',ms=3,color=COLORS[rep],label=NAMES[rep])
        ax.set_xticks(range(12),families,rotation=60,ha='right');ax.set_ylim(0,1.025);ax.set_title(title)
    axes[0].set_ylabel('Within-family AUC');axes[1].legend(fontsize=7);finish(fig,'Fig2_AUC','Fixed 12 families; extended point estimates use a common resolved cohort')
    # All files/chains are searched; views are weighting/exclusion analyses.
    fig,axes=plt.subplots(4,3,figsize=(9,10.5),sharex=True,sharey=True)
    for mid,ax in zip(families,axes.flat):
        for rep in REPS:
            r=next(r for r in distributions if (r['motif'],r['representation'],r['view'])==(mid,rep,'nonhomolog_entry_balanced'));ax.plot(r['grid'],r['rank_cdf_lower'],color=COLORS[rep],ls=STYLES[rep]);ax.fill_between(r['grid'],r['rank_cdf_lower'],r['rank_cdf_upper'],color=COLORS[rep],alpha=.13)
        ax.set_title(mid);ax.set_ylim(0,1)
    for ax in axes[-1]:ax.set_xlabel('LRMSD threshold (Å)')
    for ax in axes[:,0]:ax.set_ylabel('Empirical rarity rank')
    legend(fig);finish(fig,'Fig3_reference_CDF')
    # Original-target p values retain intervals and resolved failures at p=1.
    fig,axes=plt.subplots(4,3,figsize=(9,10.5),sharey=True)
    for mid,ax in zip(families,axes.flat):
        for k,rep in enumerate(REPS):
            rr=[r for r in pvals if r['group']=='HP' and (r['motif'],r['representation'])==(mid,rep)]
            for i,r in enumerate(rr):
                lo,hi=r['p_bounds']['nonhomolog_entry_balanced'];xx=k+(i-(len(rr)-1)/2)*.035;ax.plot([xx,xx],[max(lo,1e-6),max(hi,1e-6)],color=COLORS[rep],alpha=.6);ax.scatter([xx],[max(hi,1e-6)],s=10,color=COLORS[rep])
        ax.axhline(.01,color='#777777',ls=':',lw=.8);ax.set_yscale('log');ax.set_ylim(1e-5,1.4);ax.set_xticks(range(5),['CA','CB','SC','Atom','Dual'],rotation=45);ax.set_title(mid)
    for ax in axes[:,0]:ax.set_ylabel('Upper empirical p (intervals shown)')
    finish(fig,'Fig4_original_pvalues','Entry-balanced, detected homologs excluded; source and target entries left out')
    fig,axes=plt.subplots(4,3,figsize=(9,10.5),sharex=True,sharey=True)
    for mid,ax in zip(families,axes.flat):
        rr=[r for r in pvals if r['representation']=='ca' and r['motif']==mid and r['group'] in ('HP','NHP')]
        for group,color in [('NHP','#999999'),('HP','#0072B2')]:
            v=[r for r in rr if r['group']==group];ax.scatter([tx[r['identifier']] for r in v],[r['p_bounds']['nonhomolog_entry_balanced'][1] for r in v],s=12,c=color,label=group,alpha=.8)
        ax.axhline(.01,color='#777777',ls=':');ax.set_yscale('log');ax.set_ylim(1e-5,1.4);ax.set_title(mid)
    for ax in axes[-1]:ax.set_xlabel('Original target index')
    for ax in axes[:,0]:ax.set_ylabel('Upper empirical CA p')
    axes[0,0].legend(fontsize=8);finish(fig,'Fig4b_original_HP_NHP_pvalues','All original HP/NHP comparisons, calibrated against the full current reference')
    kde=read('kde_targets.json');fig,axes=plt.subplots(4,3,figsize=(9,10.5),sharex=True,sharey=True)
    for mid,ax in zip(families,axes.flat):
        rr=[r for r in kde if r['representation']=='ca' and r['motif']==mid and r['group'] in ('HP','NHP')]
        for group,color in [('NHP','#999999'),('HP','#0072B2')]:
            v=[r for r in rr if r['group']==group];ax.scatter([tx[r['identifier']] for r in v],[r['allchain_mixture_KDE_bounds'][1] for r in v],s=12,c=color,label=group,alpha=.8)
        ax.axhline(.01,color='#777777',ls=':');ax.set_yscale('symlog',linthresh=1e-5);ax.set_ylim(0,1.2);ax.set_title(mid)
    for ax in axes[-1]:ax.set_xlabel('Original target index')
    for ax in axes[:,0]:ax.set_ylabel('Scaled SJ-DPI integral upper estimate')
    axes[0,0].legend(fontsize=8);finish(fig,'Fig4c_original_KDE','Chain-equal inclusive background; whole source/target entries excluded; zero estimates are not true zero probabilities')
    # Cohort validation: facts from metadata and independent MSA mapping.
    statuses=['function_supported_EC','function_supported_name','broader_family_supported','function_conflict','sequence_homolog_function_unresolved'];labels=['EC supported','Name supported','Broader family','Conflicting function','Unresolved function'];colors=['#0072B2','#56B4E9','#009E73','#D55E00','#999999']
    fig,axes=plt.subplots(2,1,figsize=(8,7));bottom=np.zeros(12)
    for s,label,color in zip(statuses,labels,colors):
        values=np.array([sum(r['motif']==mid and r['candidate_status']==s for r in candidates) for mid in families]);axes[0].bar(range(12),values,bottom=bottom,label=label,color=color);bottom+=values
    axes[0].set_ylabel('Unique sequence-family candidates');axes[0].legend(fontsize=7)
    for k,(status,label,color) in enumerate([('unique','Two-mode MSA consensus','#0072B2'),('msa_disagreement','MSA disagreement','#D55E00'),('sequence_gap','MSA gap','#999999')]):
        vals=np.array([sum(r['motif']==mid and r['sequence_truth_status']==status for r in candidates) for mid in families]);bot=sum(np.array([sum(r['motif']==mid and r['sequence_truth_status']==ss for r in candidates) for mid in families]) for ss in ['unique','msa_disagreement','sequence_gap'][:k]) if k else np.zeros(12);axes[1].bar(range(12),vals,bottom=bot,label=label,color=color)
    axes[1].legend(fontsize=7)
    for ax in axes:ax.set_xticks(range(12),families,rotation=60,ha='right')
    finish(fig,'Fig5_candidate_validation','224 candidates, 389 chain/model records; adjudication independent of search scores')
    # Primary extended cognate fractions, unknown truth remains as a band.
    fig,axes=plt.subplots(4,3,figsize=(9,10.5),sharey=True)
    for mid,ax in zip(families,axes.flat):
        for k,rep in enumerate(REPS):
            r=next(r for r in analysis['metrics'] if (r['cohort'],r['motif'],r['representation'])==('main',mid,rep));a=r['accuracy']
            if not a:continue
            lo,hi=a['cluster_weighted_bounds'];ci=a['conservative_cluster_event_95_envelope'];ax.plot([k,k],ci,color=COLORS[rep],lw=1);ax.bar(k,lo,color=COLORS[rep],alpha=.8,width=.65);ax.bar(k,hi-lo,bottom=lo,color=COLORS[rep],alpha=.2,width=.65,hatch='///')
        ax.set_title(mid+f' (n={r["positive_sequences"]})');ax.set_xticks(range(5),['CA','CB','SC','Atom','Dual'],rotation=45);ax.set_ylim(0,1.05)
    for ax in axes[:,0]:ax.set_ylabel('Cluster-weighted exact cognate rate')
    finish(fig,'Fig6_extended_cognate','Hatching: unknown-truth/search interval; whiskers: conservative cluster-event envelope')
    # Release strata are current coordinate distributions, never historic files.
    fig,axes=plt.subplots(4,3,figsize=(9,10.5),sharex=True,sharey=True)
    for mid,ax in zip(families,axes.flat):
        for era,color in [('pre2003','#0072B2'),('post2003','#D55E00')]:
            r=next(r for r in date['distributions'] if (r['motif'],r['representation'],r['period'])==(mid,'ca',era));ax.plot(r['grid'],r['cdf_lower'],color=color,label=f'{era}: {r["entry_count"]:,} entries');ax.fill_between(r['grid'],r['cdf_lower'],r['cdf_upper'],color=color,alpha=.2)
        ax.set_title(mid);ax.legend(fontsize=6,loc='upper left');ax.set_ylim(0,1)
    for ax in axes[-1]:ax.set_xlabel('CA LRMSD threshold (Å)')
    for ax in axes[:,0]:ax.set_ylabel('Entry-balanced CDF')
    finish(fig,'Fig7_release_date_CDF','Initial release split at 2003-08-17, using current frozen coordinates')
    fig,axes=plt.subplots(4,3,figsize=(9,10.5),sharey=True)
    for mid,ax in zip(families,axes.flat):
        rr=[r for r in date['original_target_p'] if r['motif']==mid and r['representation']=='ca']
        for r in rr:
            vals=[r['p_bounds'][s][1] for s in ['pre2003','post2003']];ax.plot([0,1],vals,'o-',alpha=.7,ms=3,lw=.8)
        ax.set_yscale('log');ax.set_ylim(1e-5,1.4);ax.axhline(.01,color='#777777',ls=':');ax.set_xticks([0,1],['Pre-2003','Post-2003']);ax.set_title(mid)
    for ax in axes[:,0]:ax.set_ylabel('Original target upper CA p')
    finish(fig,'Fig8_release_date_pvalues','Paired targets, separate entry-balanced geometric rarity distributions')
    # Held-out calibration, both folds visible; intervals reflect entry units.
    cal=read('calibration.json');fig,axes=plt.subplots(4,3,figsize=(9,10.5),sharex=True,sharey=True)
    for mid,ax in zip(families,axes.flat):
        ax.plot([.0001,.1],[.0001,.1],color='#999999',ls=':')
        for k,rep in enumerate(REPS):
            rr=next(r for r in cal['models'] if (r['motif'],r['representation'])==(mid,rep))
            for f in rr['folds']:
                dd=sorted(f['diagnostics'],key=lambda d:d['alpha']);xx=np.array([d['alpha'] for d in dd])*(1+(k-2)*.035);yy=[d['entry_balanced_event_bounds'][1] for d in dd]
                ax.scatter(xx,yy,color=COLORS[rep],s=12,marker='o' if f['test_fold']==0 else '^')
                for x,d in zip(xx,dd):lo,hi=d['conservative_entry_event_95_envelope'];ax.plot([x,x],[lo,hi],color=COLORS[rep],alpha=.25,lw=.6)
        ax.set_xscale('log');ax.set_yscale('symlog',linthresh=.0002);ax.set_xlim(.0007,.08);ax.set_ylim(0,.12);ax.set_yticks([0,.0001,.001,.01,.1],['0','0.0001','0.001','0.01','0.1']);ax.set_title(mid)
    for ax in axes[-1]:ax.set_xlabel('Nominal rarity threshold α')
    for ax in axes[:,0]:ax.set_ylabel('Held-out entry event fraction')
    legend(fig);finish(fig,'Fig9_calibration')
    # Sampling bands and re-fitted SJ-DPI densities, numerical artifacts only.
    for kind in ('cdf','density'):
        fig,axes=plt.subplots(2,2,figsize=(8,6))
        for row,rep in enumerate(('ca','sc')):
            zz=np.load(OUT/f'sampling/3lzt_{rep}.npz')
            for col,tag in enumerate(('5','10')):
                ax=axes[row,col]
                if kind=='cdf':ax.plot(zz['grid'],zz['full_cdf_lower'],color='black');ax.fill_between(zz['grid'],zz['cdf_low_'+tag],zz['cdf_high_'+tag],color=COLORS[rep],alpha=.3);ax.set_ylabel('Entry-balanced CDF')
                else:
                    if 'density_grid' in zz:ax.plot(zz['density_grid'],zz['finite_conditional_density'],color='black')
                    if 'refit_density_low_'+tag in zz:ax.fill_between(zz['refit_density_grid'],zz['refit_density_low_'+tag],zz['refit_density_high_'+tag],color=COLORS[rep],alpha=.3)
                    ax.set_ylabel('Finite-match conditional density')
                ax.set_title(f'3lzt {NAMES[rep]}, {tag}% entries');ax.set_xlabel('LRMSD (Å)')
        finish(fig,'Fig10_sampling_'+kind,'5,000 entry-cluster draws; pointwise 95% sampling bands')
    benchmark=read('benchmark.json');fig,ax=plt.subplots(figsize=(7,4))
    for rep in REPS:
        rr=[r for r in benchmark['summary'] if r['representation']==rep];xx=[np.mean(r['length_bin']) for r in rr];med=[r['median_seconds']*1000 for r in rr];ax.plot(xx,med,marker='o',color=COLORS[rep],ls=STYLES[rep],label=NAMES[rep]);ax.scatter(xx,[r['p95_seconds']*1000 for r in rr],marker='_',color=COLORS[rep],s=50)
    ax.set_yscale('log');ax.set_xlabel('Chain length stratum midpoint (residues)');ax.set_ylabel('Fresh wall time (ms)');ax.legend(fontsize=8);finish(fig,'Fig11_runtime','Sequential, warmed, interleaved: medians and 95th percentiles')
    # CSV endpoints make figures reviewable and reusable without extracting pixels.
    with (F.parent/'current_metrics.csv').open('w',newline='',encoding='utf-8') as f:
        fields=['cohort','motif','representation','positive_sequences','positive_clusters','common_resolved_positives','null_chain_models','null_entries','auc'];writer=csv.DictWriter(f,fields,extrasaction='ignore');writer.writeheader();writer.writerows(analysis['metrics'])
    print('Current figures saved as vector PDF and 300 dpi PNG',flush=True)
if __name__=='__main__':main()
