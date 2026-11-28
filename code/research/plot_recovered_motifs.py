"""Saved original-input diagnostics, with explicit separation from proxy inputs."""
import json,csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from original_motif_recheck import OUT

def main():
    summary=json.loads((OUT/'summary.json').read_text());metrics=summary['metrics']
    ids=[r['motif'] for r in metrics if r['representation']=='ca']
    rows=[json.loads(s) for s in (OUT/'results.jsonl').read_text().splitlines()]
    folder=OUT/'figures';folder.mkdir(exist_ok=True)
    plt.rcParams.update({'font.size':10,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
    metric=lambda mid,rep:next(r for r in metrics if (r['motif'],r['representation'])==(mid,rep))
    fig,axes=plt.subplots(1,2,figsize=(11,5.3))
    for i,mid in enumerate(ids):
        a,b=[metric(mid,rep)['auc_lower'] for rep in ('ca','sc')]
        axes[0].plot([a,b],[i,i],color='0.65',lw=1)
        axes[0].scatter(a,i,color='#0072B2',s=28,label='CA' if i==0 else None)
        axes[0].scatter(b,i,color='#D55E00',s=35,marker='x',label='SC centroid (incl. CB)' if i==0 else None)
        axes[1].barh(i,b-a,color='#0072B2' if b>=a else '#D55E00')
    for ax in axes:ax.set_yticks(range(12),ids)
    axes[0].set_xlim(0,1.03);axes[0].set_xlabel('HP/NHP AUC');axes[0].legend(fontsize=8,loc='lower left')
    axes[1].axvline(0,color='0.4',lw=1);axes[1].set_xlabel('Paired AUC difference (SC - CA)')
    fig.suptitle('Recovered author motif inputs; current coordinates; 73 targets per motif')
    fig.tight_layout();fig.savefig(folder/'original_input_paired.pdf',bbox_inches='tight');fig.savefig(folder/'original_input_paired.png',dpi=220,bbox_inches='tight');plt.close(fig)
    cases={mid:{'metrics':[r for r in metrics if r['motif']==mid],'positive_searches':[r for r in rows if r['motif']==mid and r['group']=='HP']} for mid in ('1amk','1f8eA','1finA')}
    (OUT.parent/'H2_H3_original_inputs.json').write_text(json.dumps(cases,indent=2))
    fig,axes=plt.subplots(1,3,figsize=(11,3.4),sharey=True)
    for ax,(mid,case) in zip(axes,cases.items()):
        ax.bar(['CA','SC'],[metric(mid,rep)['auc_lower'] for rep in ('ca','sc')],color=['#0072B2','#D55E00'])
        ax.set_ylim(0,1.05);ax.set_title(mid);ax.set_ylabel('HP/NHP AUC')
        for i,rep in enumerate(('ca','sc')):
            m=metric(mid,rep);ax.text(i,.04,f"cognate {m['cognate']}/{m['HP_total']}",ha='center',fontsize=9,color='white')
    fig.suptitle('Mechanism cases: one/two/three HP targets; descriptive, no individual p-tests')
    fig.tight_layout();fig.savefig(folder/'mechanism_cases.pdf',bbox_inches='tight');fig.savefig(folder/'mechanism_cases.png',dpi=220,bbox_inches='tight');plt.close(fig)
    with (OUT/'motif_metrics.csv').open('w',newline='') as f:
        fields=[k for k in metrics[0] if k!='statuses'];w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows({k:r[k] for k in fields} for r in metrics)
    print('Saved paired original-input figure, case figure, metrics CSV and case diagnostics')

if __name__=='__main__':main()
