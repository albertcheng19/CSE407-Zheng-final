"""Paired motif-level inference, error accounting and union-library reports."""
import json,sqlite3,itertools,csv,hashlib
from collections import Counter
import numpy as np
from scipy import stats,special,ndimage
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from v3_features import OUT,digest
from v3_run import engine_key
from run_pilot import DATA,ROOT
from sj_bandwidth import sj_dpi


def auc(p,n):
    p=np.asarray(p);n=np.asarray(n)
    return float(((p[:,None]<n)+.5*(p[:,None]==n)).mean())


def signed_rank_exact(delta):
    d=np.asarray(delta,float);d=d[np.abs(d)>1e-12]
    if not len(d):return 1.
    ranks=stats.rankdata(np.abs(d));observed=abs(np.dot(np.sign(d),ranks))
    null=np.array([abs(np.dot(s,ranks)) for s in itertools.product((-1,1),repeat=len(d))])
    return float(np.mean(null>=observed-1e-12))


def main():
    from v3_environment import verify_environment
    verify_environment()
    models=json.loads((OUT/'models.json').read_text());truth=json.loads((OUT/'truth.json').read_text())
    evaluation=json.loads((OUT/'evaluation_features.json').read_text());families=json.loads((DATA/'families.json').read_text())
    engine=engine_key();db=sqlite3.connect(OUT/'cache.sqlite');rng=np.random.default_rng(1006)
    configurations=sorted({m['config'] for m in models});results=[];metrics=[]
    for m in models:
        source=evaluation[m['source']]
        for family in families:
            for identifier in family['minors']:
                t=truth[digest([m['motif'],identifier,m['site_version']])];target=evaluation[t['target']]
                key=digest([engine,m['model_hash'],digest(target)])
                found=db.execute('SELECT result FROM cache WHERE key=?',(key,)).fetchone()
                if not found:raise RuntimeError(f'Missing cached evaluation: {m["config"]} {identifier}')
                r=json.loads(found[0]);expected=[t['indices'][j] for j in m['permutation']]
                row={'config':m['config'],'motif':m['motif'],'target':identifier,'group':'HP' if family['major']==m['motif'] else 'NHP',
                     'status':r['status'],'lrmsd':r['lrmsd'],'seconds':r['seconds'],'cache_key':key,
                     'truth_status':t['status'],'cognate':bool(t['status']=='unique' and r['status']=='match' and r['indices']==expected),
                     'truth_indices':expected,'predicted_indices':r['indices'],
                     'source_missing_sidechains':sum(source['residues'][i]['fallback'] and source['residues'][i]['label']!='G' for i in m['source_indices']),
                     'matched_fallback':r.get('fallback_matched',0)}
                if t['status']=='unique':
                    row['cognate_labels_compatible']=all(target['residues'][j]['label'] in allowed for j,allowed in zip(expected,m['allowed']))
                results.append(row)
        rs=[r for r in results if r['config']==m['config'] and r['motif']==m['motif']]
        def scores(group,best):
            return [r['lrmsd'] if r['status']=='match' else (3.1 if r['status']=='no_match' else best) for r in rs if r['group']==group]
        uncertain=sum(r['status'] not in ('match','no_match') for r in rs)
        lower=auc(scores('HP',3.1),scores('NHP',0.));upper=auc(scores('HP',0.),scores('NHP',3.1))
        hp=[r for r in rs if r['group']=='HP']
        metrics.append({'config':m['config'],'motif':m['motif'],'auc':lower,'auc_upper':upper,'unresolved':uncertain,
                        'cognate':sum(r['cognate'] for r in hp),'positive_n':len(hp),
                        'ambiguous_or_missing_truth':sum(r['truth_status']!='unique' for r in hp),
                        'label_compatible':sum(r.get('cognate_labels_compatible',False) for r in hp),
                        'matched_fallback':sum(r['matched_fallback'] for r in hp),'source_missing_sidechains':hp[0]['source_missing_sidechains']})
    matrix={(m['config'],m['motif']):m for m in metrics};motif_ids=[f['major'] for f in families]
    contrasts=[]
    for a,b,name in [('hybrid_CA','hybrid_SC','primary: side-chain centroid vs CA'),('hybrid_CA','learned_CA','secondary: learned labels'),('learned_CA','entropy_CA','secondary: entropy ranking')]:
        delta=np.array([matrix[b,mid]['auc']-matrix[a,mid]['auc'] for mid in motif_ids])
        boot=rng.choice(delta,(10000,12),replace=True).mean(1)
        contrasts.append({'contrast':name,'a':a,'b':b,'mean_auc_difference':float(delta.mean()),'median_auc_difference':float(np.median(delta)),
                          'motif_bootstrap_95CI':np.quantile(boot,[.025,.975]).tolist(),'exact_signed_rank_two_sided_p':signed_rank_exact(delta),
                          'delta_by_motif':delta.tolist(),'assumption':'paired nonzero differences have exchangeable signs under symmetric null; 12 selected motifs, exploratory inference'})
    from analyze_study import holm
    for c,p in zip(contrasts[1:],holm([c['exact_signed_rank_two_sided_p'] for c in contrasts[1:]])):c['secondary_Holm_p']=float(p)
    report={'evaluations':len(results),'configurations':configurations,'status_counts':dict(Counter(r['status'] for r in results)),
            'metrics':metrics,'contrasts':contrasts,'macro':{c:{'mean_auc':float(np.mean([m['auc'] for m in metrics if m['config']==c])),
              'cognate':sum(m['cognate'] for m in metrics if m['config']==c),'positive_total':73,
              'truth_unavailable':sum(m['ambiguous_or_missing_truth'] for m in metrics if m['config']==c)} for c in configurations}}
    curated_ids={m['id'] for m in json.loads((ROOT/'mcsa_pilot/motifs.json').read_text())}
    curated_delta=[matrix['hybrid_SC',mid]['auc']-matrix['hybrid_CA',mid]['auc'] for mid in motif_ids if mid in curated_ids]
    report['annotation_covered_sensitivity']={'motifs':sorted(curated_ids),'mean_delta_auc':float(np.mean(curated_delta)),
        'exact_signed_rank_p':signed_rank_exact(curated_delta),'scope':'predefined by independent annotation coverage, not outcome selection; only four motifs'}
    (OUT/'evaluation_analysis.json').write_text(json.dumps(report,indent=2))
    with (OUT/'evaluation_results.jsonl').open('w') as f:
        for r in results:f.write(json.dumps(r)+'\n')
    with (OUT/'motif_metrics.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(metrics[0]));w.writeheader();w.writerows(metrics)
    figs=OUT/'figures';figs.mkdir(exist_ok=True);plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
    def save(fig,name):
        fig.savefig(figs/(name+'.pdf'),bbox_inches='tight');fig.savefig(figs/(name+'.png'),dpi=220,bbox_inches='tight');plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(11,5))
    for i,mid in enumerate(motif_ids):
        vals=[matrix[c,mid]['auc'] for c in ('hybrid_CA','hybrid_SC')]
        axes[0].plot(vals,[i,i],color='gray',lw=1)
        axes[0].scatter(vals[0],i,color='#0072B2',s=25,label='CA' if i==0 else None)
        axes[0].scatter(vals[1],i,color='#D55E00',marker='x',s=30,label='SC centroid' if i==0 else None)
    axes[0].set_yticks(range(12),[mid+('*' if mid in curated_ids else '') for mid in motif_ids]);axes[0].set_xlim(0,1.04)
    axes[0].set_xlabel('AUC (* independently curated site input)');axes[0].legend(fontsize=8)
    delta=np.array(contrasts[0]['delta_by_motif']);axes[1].barh(motif_ids,delta,color=['#0072B2' if x>=0 else '#D55E00' for x in delta]);axes[1].axvline(0,color='gray')
    axes[1].set_xlabel('Paired ΔAUC (SC − CA)');fig.tight_layout();save(fig,'paired_representation')
    fig,ax=plt.subplots(figsize=(10,4));xs=np.arange(len(configurations))
    vals=[report['macro'][c]['cognate'] for c in configurations];ax.bar(xs,vals,color='#0072B2')
    ax.set_xticks(xs,configurations,rotation=25);ax.set_ylabel('Exact cognate pairs / 73');ax.set_ylim(0,73)
    for i,v in enumerate(vals):ax.text(i,v+1,str(v),ha='center')
    fig.tight_layout();save(fig,'input_and_label_effects')
    # A background is analyzed only after the full run is complete. Evaluation
    # summaries remain usable while reference tasks are still being computed.
    full_path=OUT/'full_run.json';reference=[]
    if full_path.exists() and json.loads(full_path.read_text())['engine']==engine:
        fd=sqlite3.connect(OUT/'features.sqlite');chain_rows=fd.execute("SELECT target,entry,stratum,feature_hash FROM chains WHERE stratum!='evaluation' ORDER BY target").fetchall()
        report['reference_chains']=len(chain_rows);report['reference_files']=len({r[1] for r in chain_rows})
        print('Analyzing union reference',len(chain_rows),'chains',flush=True)
        for config in ('legacy_CA','hybrid_CA','hybrid_SC'):
            for mid in motif_ids:
                m=next(m for m in models if m['config']==config and m['motif']==mid)
                stored={r[0]:json.loads(r[1]) for r in db.execute('SELECT feature_hash,result FROM cache WHERE model_hash=? AND engine=?',(m['model_hash'],engine))}
                finite=[];by_stratum={};counts=Counter();unknown=0;entry_finite={};entry_n=Counter();entry_unknown=Counter()
                for target,entry,stratum,fh in chain_rows:
                    if fh not in stored:raise RuntimeError(f'Missing reference {config}/{mid}/{target}')
                    r=stored[fh];counts[r['status']]+=1;entry_n[entry]+=1
                    if r['status']=='match':
                        finite.append(r['lrmsd']);by_stratum.setdefault(stratum,[]).append(r['lrmsd']);entry_finite.setdefault(entry,[]).append(r['lrmsd'])
                    elif r['status']!='no_match':unknown+=1;entry_unknown[entry]+=1
                finite=np.sort(finite);N=len(chain_rows)
                try:bw=sj_dpi(finite)
                except ValueError:bw=None
                item={'config':config,'motif':mid,'N':N,'finite':len(finite),'unknown':unknown,'statuses':dict(counts),'sj_dpi_bw':bw,
                      'finite_by_stratum':{s:len(v) for s,v in by_stratum.items()}}
                reference.append(item)
                for r in results:
                    if r['config']!=config or r['motif']!=mid:continue
                    if r['status']=='match':
                        c=np.searchsorted(finite,r['lrmsd'],side='right');r['p_lower']=(1+int(c))/(N+1);r['p_upper']=(1+int(c)+unknown)/(N+1)
                        excluded={r['target'][:4].upper(),mid[:4].upper()}
                        ex_n=sum(entry_n[e] for e in excluded);ex_unknown=sum(entry_unknown[e] for e in excluded)
                        ex_hits=sum(np.count_nonzero(np.array(entry_finite.get(e,[]))<=r['lrmsd']) for e in excluded)
                        r['p_source_target_entry_excluded_upper']=(1+int(c)-int(ex_hits)+unknown-ex_unknown)/(N-ex_n+1)
                    else:r['p_lower']=r['p_upper']=r['p_source_target_entry_excluded_upper']=1.
                # Density and CDF are stored as small numeric artifacts, not
                # regenerated by rerunning expensive searches.
                grid=np.linspace(0,3,241);cdf=np.searchsorted(finite,grid,side='right')/N
                h,edges=np.histogram(finite,bins=241,range=(0,3));density=None
                if bw:
                    density=ndimage.gaussian_filter1d(h.astype(float),max(bw/(3/241),.01),mode='constant',truncate=5.)
                    density/=np.trapezoid(density,grid)
                balanced=sum(np.searchsorted(np.sort(v),grid,side='right')/entry_n[e] for e,v in entry_finite.items())/len(entry_n)
                stratum_cdfs={s:np.searchsorted(np.sort(v),grid,side='right')/sum(1 for row in chain_rows if row[2]==s) for s,v in by_stratum.items()}
                np.savez_compressed(OUT/f'reference_{config}_{mid}.npz',grid=grid,cdf=cdf,entry_balanced_cdf=balanced,
                                    density=np.array([]) if density is None else density,finite=finite,**stratum_cdfs)
            print('Reference summaries',config,flush=True)
        report['reference']=reference
        fig,axes=plt.subplots(3,4,figsize=(12,8),sharex=True)
        for ax,mid in zip(axes.flat,motif_ids):
            for config,col in [('hybrid_CA','#0072B2'),('hybrid_SC','#D55E00')]:
                z=np.load(OUT/f'reference_{config}_{mid}.npz');ax.plot(z['grid'],z['cdf'],label=config,color=col)
            ax.set_title(mid)
        axes.flat[0].legend(fontsize=7);fig.supxlabel('LRMSD (Å)');fig.supylabel('Full-union unconditional match CDF');fig.tight_layout();save(fig,'union_reference_CDF')
        fd.close()
    (OUT/'analysis.json').write_text(json.dumps(report,indent=2))
    (OUT/'evaluation_results.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in results))
    text=f'''# Pipeline v3: audited, cached, paired experiments

## Completed evaluation

{len(results)} evaluations: six configurations × twelve motifs × 73 original targets.
States: {report['status_counts']}.

|Configuration|Exact cognate /73|Unavailable truth|Macro AUC|
|---|---:|---:|---:|
'''
    for c in configurations:
        r=report['macro'][c];text+=f"|{c}|{r['cognate']}|{r['truth_unavailable']}|{r['mean_auc']:.4f}|\n"
    text+='\n## Paired motif-level contrasts\n\n'
    for c in contrasts:text+=f"- {c['contrast']}: mean ΔAUC={c['mean_auc_difference']:.4f}, motif-bootstrap 95% interval={c['motif_bootstrap_95CI']}, exact signed-rank p={c['exact_signed_rank_two_sided_p']:.5g}; secondary Holm={c.get('secondary_Holm_p','not applicable for the single primary contrast')}.\n"
    text+='\nIndependently annotation-covered four-motif sensitivity: '+json.dumps(report['annotation_covered_sensitivity'])+'\n'
    text+='''
The primary test holds sites, labels, ranks, targets, epsilon, k and vicinity fixed. Tests use 12 motifs, not thousands of dependent searches. Signed-rank inference assumes symmetry/sign exchangeability; these selected families are not a random sample of protein function space. Labels and ranking comparisons are secondary and Holm adjusted.

Canonical SEQRES/entity sequences are aligned with BLOSUM62 and affine gaps (-10,-0.5). All optimal maps are checked up to 128; excess/discordant optima and gaps are flagged, not guessed from the geometric search. Nonstandard sequence symbols retain their positions as X. The original 1lz3 chain requires a recorded peptide-bond annotation repair; observed-only canonical sequences are flagged.

Shared-UniProt RCSB/SIFTS mappings are independently audited only when entity canonical sequences exactly match the local constructs. Conflicts are flagged; no geometric result is used to choose a correspondence. See sifts_audit.json and truth_alignment_only.json.

Side-chain centroids include CB, exclude backbone/OXT and hydrogens, resolve coherent residue altlocs, and require the full expected standard side chain. Glycine and incomplete/unsupported side chains fall back to CA with explicit flags; no motif point is dropped. This clarifies an ambiguous beyond-CB sentence in the proposal and must not be silently compared with a definition excluding CB.

Hybrid sites replace exactly the four independently M-CSA-covered motifs; other sites remain the frozen controls/proxies. Learned labels use reviewed same-EC/name sequences, anchor identity≥30% and coverage≥70%, remove exact duplicates and sequences ≥95% identical with ≥90% coverage to any of all 73 held-out targets across every family. Per-site alternates need ≥5 retained sequences overall, ≥80% mapped coverage, count≥2 and frequency≥10%. Entropy is a ranking surrogate, NOT recovered ET. These filters reduce obvious leakage but are not a phylogeny-disjoint validation design.

SJ-DPI implements the Sheather–Jones 1991 direct plug-in derivative-pilot formula with binned distances. It is distinct from ISJ and from SJ solve-the-equation, and is not claimed bitwise-equivalent to R binning. Empirical CDF/p bounds remain primary; Gaussian smoothing is supplementary. Missing/unresolved records retain uncertainty mass rather than becoming negative matches.

Feature SQLite caches bind source hashes and parser semantics. Search SQLite cache keys bind engine code/library versions, full search budgets/parameters, motif geometry/allowed labels/order/representation, and complete target-feature hashes. A cached duration is a prior execution time, not a fresh-run timing. Resolved negative results can be reused; unresolved/error states remain explicit. Old experiments are preserved separately.

The full background calibration is run only for legacy_CA, hybrid_CA and hybrid_SC. Learned-label p-values are deliberately not borrowed from the strict-label null; those two learned-label configurations remain evaluation-only exploratory comparisons. Gaussian density bandwidths are not re-estimated in old fixed-bandwidth bootstrap plots, so their interpretation remains conditional.

The raw inclusive background retains every chain/model and its unknown mass. Source/target-entry-excluded p-values and entry-balanced CDFs are separately saved to diagnose self-inclusion and unequal chain multiplicity. Entry strata are kept in the numeric artifacts; adding entries changes the population mixture, not necessarily the direction of p-values.

References: [original paper](https://www.cse.lehigh.edu/~chen/papers/2005PSB/psb2005.pdf), [Biopython alignments](https://biopython.org/docs/latest/Tutorial/chapter_pairwise.html), [M-CSA annotation criteria](https://www.ebi.ac.uk/thornton-srv/m-csa/documentation/), [R SJ documentation](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/bandwidth.html).
'''
    if reference:text+=f"\n## Full union\n\nAll {report['reference_files']:,} entry files, all {report['reference_chains']:,} protein-chain/model records included for the three primary reference configurations. Per-model counts and unknown mass are in analysis.json. No sequence deduplication or chain-length cap was imposed.\n"
    text+='\n![Paired AUC](figures/paired_representation.png)\n![Input effects](figures/input_and_label_effects.png)\n'
    if reference:text+='\n![Union reference CDF](figures/union_reference_CDF.png)\n'
    (OUT/'REPORT.md').write_text(text,encoding='utf-8');print(report['macro']);print(contrasts);db.close()


if __name__=='__main__':main()
