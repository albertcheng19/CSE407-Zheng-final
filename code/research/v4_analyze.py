"""Paired motif inference and correspondence sensitivity for five representations."""
import json,sqlite3,csv
from collections import Counter
import numpy as np
from v3_analyze import auc,signed_rank_exact
from analyze_study import holm
from fast_ma import fit
from v4_run import validate,geometry_feature,engine,REPS
from v4_dual import layout
from v4_features import OUT
from run_pilot import ROOT
from v3_features import digest

UNIQUE={'msa_consensus_unique','metal_role_supported_unique','identical_sequence_metal_role_transfer'}

def main():
    features=json.loads((OUT/'evaluation_features.json').read_text());models=json.loads((OUT/'models.json').read_text());tasks=json.loads((OUT/'tasks.json').read_text())
    truths={'pairwise':json.loads((ROOT/'proposal_audit_20261105/original_pilot/truth.json').read_text()),
        'msa':json.loads((OUT/'msa_truth.json').read_text()),'operational':json.loads((OUT/'operational_truth.json').read_text())}
    db=sqlite3.connect(OUT/'geometry_cache.sqlite');lookup={(m['motif'],m['representation']):m for m in models};rows=[]
    for task in tasks:
        m=lookup[task['motif'],task['representation']];c=features[task['target']];rep=m['representation'];rs=c['residues']
        assert task['key']==digest([engine(rep),m['model_hash'],digest(geometry_feature(c,rep))])
        record=db.execute('SELECT result FROM cache WHERE key=?',(task['key'],)).fetchone();assert record
        result=json.loads(record[0]);validate(m,c,result)
        base=truths['pairwise'][m['motif']+'|'+task['identifier']];row={**task,**result,'group':base['group']}
        source=features[m['source']];row['source_incomplete_nongly_sites']=sum(source['residues'][i]['label']!='G' and not source['residues'][i]['complete'] for i in m['source_indices'])
        for name,truth in truths.items():
            t=truth.get(m['motif']+'|'+task['identifier']);unique=t is not None and (t['status']=='unique' if name=='pairwise' else t['status'] in UNIQUE)
            row[name+'_truth_unique']=unique;row[name+'_cognate']=bool(unique and result['status']=='match' and result['indices']==t['indices'])
        if row['group']=='HP':
            t=truths['operational'][m['motif']+'|'+task['identifier']]
            if not row['operational_truth_unique']:reason='truth_uncertain'
            else:
                ix=t['indices'];compatible=all(rs[j]['label'] in allowed for j,allowed in zip(ix,m['allowed']))
                if rep=='dual':
                    x=np.array([(m['points'] if typ==0 else m['secondary'])[i] for i,typ in layout(len(ix))]);y=np.array([rs[ix[i]]['ca' if typ==0 else 'sc'] for i,typ in layout(len(ix))])
                else:x=np.array(m['points']);y=np.array([rs[j][rep] for j in ix])
                _,_,rr,err=fit(x,y);row.update(cognate_lrmsd=float(rr),cognate_max_residual=float(max(err)),cognate_labels_compatible=compatible,
                    cognate_missing_nongly_sites=sum(rs[i]['label']!='G' and not rs[i]['complete'] for i in ix))
                if row['operational_cognate']:reason='exact_cognate'
                elif not compatible:reason='cognate_labels_incompatible'
                elif max(err)>=3.:reason='cognate_geometry_outside_tolerance'
                elif result['status'] not in ('match','no_match'):reason='search_unresolved_or_error'
                elif result['status']=='match' and result['lrmsd']<=rr+1e-8:reason='equal_or_better_alternative'
                else:reason='feasible_cognate_missed_or_worse'
            row['diagnosis']=reason
        rows.append(row)
    metrics=[]
    for m in models:
        rr=[r for r in rows if (r['motif'],r['representation'])==(m['motif'],m['representation'])];hp=[r for r in rr if r['group']=='HP']
        scores=lambda group,unknown:[r['lrmsd'] if r['status']=='match' else (3.1 if r['status']=='no_match' else unknown) for r in rr if r['group']==group]
        record={'motif':m['motif'],'representation':m['representation'],'auc_lower':auc(scores('HP',3.1),scores('NHP',0.)),
            'auc_upper':auc(scores('HP',0.),scores('NHP',3.1)),'HP_total':len(hp),'unresolved':sum(r['status'] not in ('match','no_match') for r in rr)}
        for name in truths:
            record[name+'_cognate']=sum(r[name+'_cognate'] for r in hp);record[name+'_unknown']=sum(not r[name+'_truth_unique'] for r in hp)
        record['diagnoses']=dict(Counter(r['diagnosis'] for r in hp));metrics.append(record)
    mids=[m['motif'] for m in models if m['representation']=='ca'];by={(r['motif'],r['representation']):r for r in metrics};rng=np.random.default_rng(27111);contrasts=[]
    for rep in ('sc','cb','tip','dual'):
        delta=np.array([by[mid,rep]['auc_lower']-by[mid,'ca']['auc_lower'] for mid in mids]);boot=rng.choice(delta,(10000,12),replace=True).mean(1)
        unknown=sum(by[mid,rep]['unresolved']+by[mid,'ca']['unresolved'] for mid in mids)
        contrasts.append({'representation':rep,'role':'primary' if rep=='sc' else 'secondary','mean_delta_auc':float(delta.mean()),'median_delta_auc':float(np.median(delta)),
            'motif_bootstrap_95CI':np.quantile(boot,[.025,.975]).tolist(),'exact_signed_rank_p':signed_rank_exact(delta) if not unknown else None,
            'delta_by_motif':delta.tolist(),'unresolved_searches':unknown,'assumption':'paired nonzero differences exchangeable in sign under symmetric null; 12 selected motifs; exploratory'})
    if all(c['exact_signed_rank_p'] is not None for c in contrasts[1:]):
        for c,p in zip(contrasts[1:],holm([c['exact_signed_rank_p'] for c in contrasts[1:]])):c['Holm_secondary_p']=float(p)
    summary={'searches':len(rows),'status_counts':dict(Counter(r['status'] for r in rows)),'metrics':metrics,'contrasts':contrasts,'macro':{},
        'truth':'MSA-only and MSA+independent metal-ligand role correspondences are operational evidence, not historical original ground truth; pairwise baseline retained'}
    for rep in REPS:
        mm=[m for m in metrics if m['representation']==rep];summary['macro'][rep]={'auc_lower':float(np.mean([m['auc_lower'] for m in mm])),'auc_upper':float(np.mean([m['auc_upper'] for m in mm])),'HP_total':73,
            **{name+'_cognate':sum(m[name+'_cognate'] for m in mm) for name in truths},**{name+'_unknown':sum(m[name+'_unknown'] for m in mm) for name in truths},
            'diagnoses':dict(Counter(r['diagnosis'] for r in rows if r['representation']==rep and r['group']=='HP'))}
    (OUT/'analysis.json').write_text(json.dumps(summary,indent=2));(OUT/'evaluation_results.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in rows))
    with (OUT/'motif_metrics.csv').open('w',newline='') as f:
        fields=[k for k in metrics[0] if k!='diagnoses'];w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows({k:r[k] for k in fields} for r in metrics)
    make_plots(summary,mids)
    print(summary['macro'],flush=True);print(contrasts,flush=True)

def make_plots(summary,mids):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'serif','font.serif':['Times New Roman','DejaVu Serif'],'font.size':10,'legend.fontsize':8,'legend.frameon':False,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
    folder=OUT/'figures';folder.mkdir(exist_ok=True);colors=['#264653','#0072B2','#E76F51','#2A9D8F','#8B6BB1'];names={'ca':'CA','cb':'CB (virtual Gly)','sc':'SC centroid','tip':'Chemical-tip atom','dual':'CA + SC (residue-bound)'}
    fig,axes=plt.subplots(1,2,figsize=(12,5.3),gridspec_kw={'width_ratios':[1.45,1]})
    for j,(rep,color,marker) in enumerate(zip(REPS,colors,['o','s','x','^','D'])):
        data=[next(r['auc_lower'] for r in summary['metrics'] if r['motif']==mid and r['representation']==rep) for mid in mids]
        axes[0].scatter(data,np.arange(12)+(j-2)*.13,s=26,color=color,marker=marker,label=names[rep])
    axes[0].set_yticks(range(12),mids);axes[0].set_xlim(-.02,1.04);axes[0].set_xlabel('HP/NHP AUC (unmatched = worst score)');axes[0].legend(loc='upper left',bbox_to_anchor=(0,-.12),ncol=2)
    axes[0].grid(axis='x',alpha=.15)
    for j,c in enumerate(summary['contrasts']):
        lo,hi=c['motif_bootstrap_95CI'];v=c['mean_delta_auc'];axes[1].errorbar(v,j,xerr=[[v-lo],[hi-v]],fmt='o',capsize=4,color=colors[list(REPS).index(c['representation'])])
    axes[1].axvline(0,color='0.5',lw=1);axes[1].set_yticks(range(4),[names[c['representation']] for c in summary['contrasts']]);axes[1].invert_yaxis();axes[1].set_xlabel('Mean paired ΔAUC vs CA\n95% motif-bootstrap interval')
    fig.suptitle('Original author motif inputs: five frozen representations; 12 motifs')
    fig.tight_layout();fig.savefig(folder/'five_representations.pdf',bbox_inches='tight');fig.savefig(folder/'five_representations.png',dpi=220,bbox_inches='tight');plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,3.8));x=np.arange(5);bottom=np.zeros(5)
    for key,label,color in [('operational_cognate','Exact operational cognate','#2A9D8F'),('operational_unknown','Uncertain correspondence','#E9C46A'),('other','Other outcome','#8C8C8C')]:
        vals=np.array([summary['macro'][rep][key] if key!='other' else 73-summary['macro'][rep]['operational_cognate']-summary['macro'][rep]['operational_unknown'] for rep in REPS])
        ax.bar(x,vals,bottom=bottom,label=label,color=color,edgecolor='white');bottom+=vals
    ax.set_xticks(x,[names[r] for r in REPS],rotation=12,ha='right');ax.set_ylabel('Original same-family targets (n = 73)');ax.legend(loc='upper left',bbox_to_anchor=(1,1));fig.tight_layout();fig.savefig(folder/'correspondence_outcomes.pdf',bbox_inches='tight');fig.savefig(folder/'correspondence_outcomes.png',dpi=220,bbox_inches='tight');plt.close(fig)

if __name__=='__main__':main()
