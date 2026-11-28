"""Exact finite-population entry-cluster sampling, 5000 draws per condition."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import json,hashlib
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.ndimage import gaussian_filter1d
from v5_features import OUT
from v5_analysis import setup
from v5_matrix import save,sha
from v3_features import digest
from sj_bandwidth import sj_dpi

DATA=None
def rank_after_entry_removal(known,unknown,n,removed,own_known,own_unknown):
    return (1+n*(known+unknown)-removed*(own_known+own_unknown))/(n+1-removed)

class EntryECDF:
    """Exact weighted ECDF differences at every finite-score jump, ties intact."""
    def __init__(self,x,inverse,counts,cuts):
        x=np.asarray(x);self.E=len(counts);self.unknown=np.bincount(inverse,weights=np.isnan(x).astype(float),minlength=self.E)/counts
        finite=np.isfinite(x);order=np.argsort(x[finite],kind='stable');self.x=x[finite][order];self.entries=inverse[finite][order];self.weights=1/counts[self.entries]
        self.full=np.cumsum(self.weights)/self.E;self.full_unknown=float(self.unknown.mean());self.positions=np.searchsorted(self.x,cuts,'right')
        self.ends=np.r_[np.flatnonzero(self.x[1:]!=self.x[:-1]),len(self.x)-1] if len(self.x) else np.array([],int)
    def draw(self,chosen):
        n=int(chosen.sum());cdf=np.cumsum(self.weights*chosen[self.entries])/n;unknown=float(self.unknown[chosen].mean());d=(cdf-self.full)[self.ends]
        point=float(np.max(np.abs(d))) if len(d) else 0.
        upper=max(self.full_unknown,unknown,float(np.max(np.abs(d-self.full_unknown))) if len(d) else 0.,float(np.max(np.abs(d+unknown))) if len(d) else 0.)
        return np.r_[np.r_[0.,cdf][self.positions],unknown],point,upper

def init():
    global DATA
    DATA=setup()

def worker(j):
    z,manifest,info,models,entries,ei,entry,targets,masks=DATA;m=models[j];mid=m['motif'];rep=m['representation'];x=z['scores'][j];mask=masks[mid];ee=entry[mask];xx=x[mask]
    folder=OUT/'sampling';folder.mkdir(exist_ok=True);path=folder/f'{mid}_{rep}.json';npz=path.with_suffix('.npz');key=digest([manifest['matrix_sha256'],mid,rep,sha(__import__('pathlib').Path(__file__)),mask.tolist()])
    if path.exists() and npz.exists():
        r=json.loads(path.read_text())
        if r.get('key')==key and r.get('npz_sha256')==sha(npz):return mid,rep,'cached'
    original=[r for r in json.loads((OUT/'calibrated_targets.json').read_text()) if r['group']=='HP' and (r['motif'],r['representation'])==(mid,rep)]
    finite_hp=[r for r in original if r['status']=='match'];grid=np.linspace(0,3,61);cuts=np.r_[grid,[r['lrmsd'] for r in finite_hp]]
    groups,inverse,counts=np.unique(ee,return_inverse=True,return_counts=True);E=len(groups);v=np.empty((E,len(cuts)+1))
    for k,q in enumerate(cuts):v[:,k]=np.bincount(inverse,weights=((xx<=q)&~np.isnan(xx)).astype(float),minlength=E)/counts
    v[:,-1]=np.bincount(inverse,weights=np.isnan(xx).astype(float),minlength=E)/counts
    full=v.mean(0);seed=int(key[:12],16);rng=np.random.default_rng(seed);summaries=[];arrays={'grid':grid,'full_cdf_lower':full[:len(grid)],'full_cdf_upper':full[:len(grid)]+full[-1]};ecdf=EntryECDF(xx,inverse,counts,cuts)
    group_lookup={g:i for i,g in enumerate(groups)};hp_group=np.array([group_lookup.get(ei.get(r['target'].replace('eval:','').split('/')[0].upper(),-1),-1) for r in finite_hp],int);hp_valid=hp_group>=0;hp_safe=np.maximum(hp_group,0)
    remove_known=np.array([v[g,len(grid)+i] if g>=0 else 0. for i,g in enumerate(hp_group)]);remove_unknown=np.array([v[g,-1] if g>=0 else 0. for g in hp_group])
    for fraction in (.05,.10):
        n=max(1,round(E*fraction));samples=np.empty((5000,len(cuts)+1));removed=np.zeros((5000,len(finite_hp)),bool);exact_error=np.zeros(5000);unknown_error=np.zeros(5000)
        for a in range(5000):
            chosen=np.zeros(E,bool);chosen[rng.choice(E,n,replace=False)]=True;samples[a],exact_error[a],unknown_error[a]=ecdf.draw(chosen);removed[a]=chosen[hp_safe]&hp_valid
        error=np.max(np.abs(samples[:,:len(grid)]-full[:len(grid)]),axis=1);tag=str(int(fraction*100));arrays['cdf_low_'+tag]=np.quantile(samples[:,:len(grid)],.025,axis=0);arrays['cdf_high_'+tag]=np.quantile(samples[:,:len(grid)]+samples[:,-1,None],.975,axis=0)
        # Independent observed random partition, compared to its complement.
        # Randomization distribution honors entry clustering and the overlap
        # with the full set; a textbook independent-chain K-S p is inappropriate.
        observed_chosen=np.zeros(E,bool);observed_chosen[rng.choice(E,n,replace=False)]=True;_,observed_error,_=ecdf.draw(observed_chosen);observed_D=observed_error*E/(E-n);D=exact_error*E/(E-n)
        hp_samples=rank_after_entry_removal(samples[:,len(grid):-1],samples[:,-1,None],n,removed,remove_known,remove_unknown)
        fullp=rank_after_entry_removal(full[len(grid):-1],full[-1],E,hp_valid,remove_known,remove_unknown)
        summaries.append({'fraction_entries':fraction,'entries_per_draw':n,'replicates':5000,'grid_CDF_sup_error_q95':float(np.quantile(error,.95)),
            'exact_CDF_sup_error_q95':float(np.quantile(exact_error,.95)),'CDF_sup_error_with_unknown_upper_q95':float(np.quantile(unknown_error,.95)),
            'practical_sup_margin_0_1_met':bool(np.quantile(unknown_error,.95)<=.1),'observed_entry_partition_KS_D':observed_D,
            'entry_permutation_KS_p':float((1+np.sum(D>=observed_D-1e-12))/5001),
            'HP_upper_p_sampling':{'targets':[r['target'] for r in finite_hp],'full_reference_upper_p':fullp.tolist(),
                'sample_95_low':np.quantile(hp_samples,.025,axis=0).tolist() if finite_hp else [],'sample_95_high':np.quantile(hp_samples,.975,axis=0).tolist() if finite_hp else [],
                'decision_0_01_agreement':np.mean((hp_samples<=.01)==(fullp<=.01),axis=0).tolist() if finite_hp else []}})
    # SJ-DPI is explicitly conditional on finite matches, all-chain equal weight.
    # It is supplementary; p-values use the full empirical mass and uncertainties.
    finite=xx[np.isfinite(xx)];density_grid=np.linspace(0,3,301);bandwidth=None
    try:bandwidth=sj_dpi(finite)
    except ValueError:pass
    if bandwidth:
        density=np.zeros(len(density_grid))
        for a in range(0,len(finite),4096):density+=np.exp(-.5*((density_grid[:,None]-finite[None,a:a+4096])/bandwidth)**2).sum(1)
        density/=len(finite)*bandwidth*np.sqrt(2*np.pi);arrays['density_grid']=density_grid;arrays['finite_conditional_density']=density
    density_refit=[]
    if mid=='3lzt':
        finite_entries=inverse[np.isfinite(xx)];edges=np.linspace(0,3,302);centers=(edges[1:]+edges[:-1])/2;arrays['refit_density_grid']=centers
        for fraction in (.05,.10):
            densities=[];bws=[];finite_n=[];n=max(1,round(E*fraction))
            for _ in range(5000):
                chosen=np.zeros(E,bool);chosen[rng.choice(E,n,replace=False)]=True;values=finite[chosen[finite_entries]];finite_n.append(len(values))
                try:
                    bw=sj_dpi(values);hist=np.histogram(values,bins=edges)[0];den=gaussian_filter1d(hist.astype(float),max(bw/(3/301),.01),mode='constant',truncate=5)/(len(values)*(3/301));densities.append(den);bws.append(bw)
                except ValueError:pass
            tag=str(round(100*fraction))
            if densities:arrays['refit_density_low_'+tag],arrays['refit_density_high_'+tag]=np.quantile(densities,[.025,.975],axis=0)
            density_refit.append({'fraction_entries':fraction,'draws':5000,'usable_SJ_refits':len(densities),'median_finite_matches':float(np.median(finite_n)),
                'under10_finite_fraction':float(np.mean(np.array(finite_n)<10)),'bandwidth_95_range':np.quantile(bws,[.025,.975]).tolist() if bws else None})
    np.savez_compressed(npz,**arrays);save(path,{'key':key,'motif':mid,'representation':rep,'reference_entries':E,'reference_chain_models':len(xx),'finite_matches':len(finite),
        'SJ_DPI_bandwidth':bandwidth,'sampling':summaries,'lysozyme_SJ_refits':density_refit,'npz_sha256':sha(npz),'design':'entry-equal, 5000 without-replacement draws; exact ECDF sup over all tied-score jumps; independent entry-partition K-S randomization; whole target entry excluded in HP p diagnostics',
        'interpretation':'random-partition p is a sampling diagnostic, not evidence of equivalence; K-S statistic uses the known-finite lower sub-CDF and reports a separate unknown-mass envelope; KDE is finite-match conditional, not full null probability'})
    return mid,rep,'computed'

def main():
    with ProcessPoolExecutor(4,initializer=init) as pool:
        for r in pool.map(worker,range(60),chunksize=1):print('Entry sampling',*r,flush=True)
    rows=[json.loads(p.read_text()) for p in sorted((OUT/'sampling').glob('*.json'))];assert len(rows)==60;save(OUT/'sampling_summary.json',rows)
if __name__=='__main__':main()
