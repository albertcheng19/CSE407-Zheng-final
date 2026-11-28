"""Descriptive H2/H3 cases, distinguishing score separation from cognate repair."""
import json
from collections import Counter
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from v4_features import OUT
from v4_run import REPS

def main():
    rows=[json.loads(s) for s in (OUT/'evaluation_results.jsonl').read_text().splitlines()];analysis=json.loads((OUT/'analysis.json').read_text());cases={};rng=np.random.default_rng(71)
    names={'ca':'CA','cb':'CB','sc':'SC','tip':'Tip','dual':'CA+SC'}
    fig,axes=plt.subplots(1,3,figsize=(12,4.1),sharey=True)
    for ax,mid in zip(axes,('1amk','1f8eA','1finA')):
        cases[mid]={}
        for j,rep in enumerate(REPS):
            selected=[r for r in rows if (r['motif'],r['representation'])==(mid,rep)];hp=[r for r in selected if r['group']=='HP'];nhp=[r for r in selected if r['group']=='NHP']
            score=lambda r:r['lrmsd'] if r['status']=='match' else 3.1
            ax.scatter(j+rng.uniform(-.18,.18,len(nhp)),[score(r) for r in nhp],s=9,color='0.6',alpha=.5,zorder=1)
            for r in hp:
                marker='o' if r['operational_cognate'] else 'x'
                ax.scatter(j,score(r),color='#0072B2',marker=marker,s=40,zorder=3)
            metric=next(m for m in analysis['metrics'] if (m['motif'],m['representation'])==(mid,rep))
            cases[mid][rep]={'auc':metric['auc_lower'],'HP_statuses':dict(Counter(r['status'] for r in hp)),
                'NHP_statuses':dict(Counter(r['status'] for r in nhp)),'HP_predicted_lrmsd':[r['lrmsd'] for r in hp],
                'HP_cognate_lrmsd':[r.get('cognate_lrmsd') for r in hp],'HP_operational_cognate':sum(r['operational_cognate'] for r in hp),'HP_n':len(hp)}
        ax.set_xticks(range(5),[names[r] for r in REPS]);ax.set_title(mid);ax.axhline(3.1,color='0.7',lw=.6,ls='--');ax.set_ylim(-.1,3.25)
    axes[0].set_yticks([0,1,2,3.1],['0','1','2','No full match']);axes[0].set_ylabel('Best-match LRMSD (Å) / unmatched state')
    fig.suptitle('Gray: other-family targets; blue: same-family targets (circle = exact cognate, cross = other)')
    fig.tight_layout();fig.savefig(OUT/'figures/mechanism_cases.pdf',bbox_inches='tight');fig.savefig(OUT/'figures/mechanism_cases.png',dpi=220,bbox_inches='tight');plt.close(fig)
    (OUT/'mechanism_cases.json').write_text(json.dumps(cases,indent=2));print('Saved H2/H3 score and correspondence diagnostics')

if __name__=='__main__':main()
