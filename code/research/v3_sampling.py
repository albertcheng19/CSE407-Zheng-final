"""Cached full-union entry-cluster sampling and SJ-DPI density uncertainty."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import sqlite3,json,hashlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter1d
from v3_features import OUT,digest
from v3_run import engine_key
from sj_bandwidth import sj_dpi


def worker(job):
    config,mid,mh=job;engine=engine_key();fd=sqlite3.connect(OUT/'features.sqlite');db=sqlite3.connect(OUT/'cache.sqlite')
    info=fd.execute("SELECT target,entry,feature_hash FROM chains WHERE stratum!='evaluation' ORDER BY target").fetchall()
    evaluation=[json.loads(s) for s in (OUT/'evaluation_results.jsonl').read_text().splitlines()]
    hp=[r for r in evaluation if r['config']==config and r['motif']==mid and r['group']=='HP' and r['status']=='match']
    ds_hash=digest([(t,h) for t,e,h in info]);key=digest([engine,mh,ds_hash,[(r['target'],r['lrmsd']) for r in hp],'entry-cluster-5000-SJ-DPI-refit-v1',hashlib.sha256(Path(__file__).read_bytes()).hexdigest()])
    path=OUT/f'sampling_{config}_{mid}.json';npz=OUT/f'sampling_{config}_{mid}.npz'
    if path.exists() and npz.exists() and json.loads(path.read_text()).get('key')==key:return config,mid,'cached'
    entries=sorted({e for t,e,h in info});ei={e:i for i,e in enumerate(entries)};by_hash={h:ei[e] for t,e,h in info}
    E=len(entries);N=len(info);sizes=np.bincount([ei[e] for t,e,h in info],minlength=E)
    thresholds=np.array([r['lrmsd'] for r in hp]);grid=np.linspace(0,3,61);cuts=np.r_[grid,thresholds]
    counts=np.zeros((E,len(cuts)),dtype=np.int32);unknown=np.zeros(E,dtype=np.int32);values=[];value_entries=[]
    for fh,payload in db.execute('SELECT feature_hash,result FROM cache WHERE model_hash=? AND engine=?',(mh,engine)):
        if fh not in by_hash:continue
        e=by_hash[fh];r=json.loads(payload)
        if r['status']=='match':counts[e]+=cuts>=r['lrmsd'];values.append(r['lrmsd']);value_entries.append(e)
        elif r['status']!='no_match':unknown[e]+=1
    values=np.asarray(values);value_entries=np.asarray(value_entries,dtype=int)
    full=counts.sum(0)/N;full_p=(1+counts.sum(0)[len(grid):]+unknown.sum())/(N+1)
    rng=np.random.default_rng(int(key[:12],16));summaries=[];arrays={'grid':grid,'full_cdf':full[:len(grid)]};dgrid=np.linspace(0,3,241);arrays['density_grid']=dgrid
    try:bandwidth=sj_dpi(values)
    except ValueError:bandwidth=None
    if bandwidth:
        h,_=np.histogram(values,bins=241,range=(0,3));d=gaussian_filter1d(h.astype(float),max(bandwidth/(3/241),.01),mode='constant',truncate=5.)
        arrays['full_density']=d/np.trapezoid(d,dgrid)
    for fraction in (.05,.10):
        size=max(1,round(E*fraction));cdf_samples=[];p_samples=[];errors=[];finite_counts=[];densities=[]
        for _ in range(5000):
            selected=rng.choice(E,size,replace=False);den=sizes[selected].sum();c=counts[selected].sum(0)
            ecdf=c/den;cdf_samples.append(ecdf[:len(grid)]);errors.append(np.max(np.abs(ecdf[:len(grid)]-full[:len(grid)])))
            p_samples.append((1+c[len(grid):]+unknown[selected].sum())/(den+1))
            finite_count=int(c[len(grid)-1]);finite_counts.append(finite_count)
            if mid=='3lzt':
                selected_mask=np.zeros(E,bool);selected_mask[selected]=True;v=values[selected_mask[value_entries]]
                try:
                    bw=sj_dpi(v);h,_=np.histogram(v,bins=241,range=(0,3))
                    d=gaussian_filter1d(h.astype(float),max(bw/(3/241),.01),mode='constant',truncate=5.)
                    area=np.trapezoid(d,dgrid)
                    if area>0:densities.append(d/area)
                except ValueError:pass
        low,high=np.quantile(cdf_samples,[.025,.975],axis=0);tag=str(int(100*fraction))
        arrays['cdf_low_'+tag]=low;arrays['cdf_high_'+tag]=high
        p_samples=np.asarray(p_samples)
        row={'fraction_entries':fraction,'entries_per_draw':size,'replicates':5000,'cdf_grid_sup_q95':float(np.quantile(errors,.95)),
             'cdf_delta_0_1_adequate':bool(np.quantile(errors,.95)<=.1),'mean_finite_matches':float(np.mean(finite_counts)),
             'zero_finite_fraction':float(np.mean(np.array(finite_counts)==0)),'under10_finite_fraction':float(np.mean(np.array(finite_counts)<10)),
             'HP_p_thresholds':{'targets':[r['target'] for r in hp],'full_upper_p':full_p.tolist(),
                 'sample_p_95_low':np.quantile(p_samples,.025,axis=0).tolist() if len(hp) else [],
                 'sample_p_95_high':np.quantile(p_samples,.975,axis=0).tolist() if len(hp) else [],
                 'decision_0_01_agreement':np.mean((p_samples<=.01)==(full_p<=.01),axis=0).tolist() if len(hp) else []}}
        if mid=='3lzt':
            row['density_refit_usable']=len(densities)
            if densities:
                dl,dh=np.quantile(densities,[.025,.975],axis=0);arrays['density_low_'+tag]=dl;arrays['density_high_'+tag]=dh
        summaries.append(row)
    result={'key':key,'config':config,'motif':mid,'N':N,'entries':E,'finite_matches':len(values),'SJ_DPI_bandwidth':bandwidth,
            'sampling':summaries,'interpretation':'entry-cluster without replacement; grid CDF errors; pointwise bands; SJ-DPI refit for 3lzt usable draws only'}
    path.write_text(json.dumps(result,indent=2));np.savez_compressed(npz,**arrays);db.close();fd.close();return config,mid,'computed'


def main():
    from v3_environment import verify_environment
    verify_environment()
    models=json.loads((OUT/'models.json').read_text());jobs=[(m['config'],m['motif'],m['model_hash']) for m in models if m['config'] in ('hybrid_CA','hybrid_SC')]
    with ProcessPoolExecutor(4) as pool:
        for r in pool.map(worker,jobs,chunksize=1):print('Sampling',*r,flush=True)
    summaries=[json.loads((OUT/f'sampling_{c}_{mid}.json').read_text()) for c,mid,mh in jobs]
    (OUT/'sampling_summary.json').write_text(json.dumps(summaries,indent=2))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
    fig,axes=plt.subplots(2,2,figsize=(11,7),sharex=True)
    for row,c in enumerate(('hybrid_CA','hybrid_SC')):
        z=np.load(OUT/f'sampling_{c}_3lzt.npz')
        for col,tag in enumerate(('5','10')):
            ax=axes[row,col]
            if 'full_density' in z:ax.plot(z['density_grid'],z['full_density'],color='black',label='Full union')
            if 'density_low_'+tag in z:ax.fill_between(z['density_grid'],z['density_low_'+tag],z['density_high_'+tag],color='#56B4E9',alpha=.3,label='95% pointwise usable-draw band')
            ax.set_title(f'3lzt {c}: {tag}% entry samples');ax.set_xlabel('LRMSD (Å)');ax.set_ylabel('Finite-match conditional density')
    axes[0,0].legend(fontsize=7);fig.suptitle('SJ-DPI refit per usable draw; 5,000 entry-cluster draws');fig.tight_layout()
    fig.savefig(OUT/'figures/SJ_sampling.pdf',bbox_inches='tight');fig.savefig(OUT/'figures/SJ_sampling.png',dpi=220,bbox_inches='tight');plt.close(fig)
    print('Sampling analysis complete',flush=True)


if __name__=='__main__':main()
