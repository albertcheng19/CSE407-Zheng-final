"""Sheather-Jones Gaussian significance sensitivity; all new model scores."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.special import ndtr
from v5_analysis import setup
from v5_features import OUT
from v5_matrix import save,sha
from v3_features import digest
from sj_bandwidth import sj_dpi
from run_pilot import ROOT

DATA=None;TARGETS=None;TARGETS_KEY=None
def init():
    global DATA,TARGETS,TARGETS_KEY
    DATA=setup();TARGETS=json.loads((OUT/'calibrated_targets.json').read_text());TARGETS_KEY=sha(OUT/'calibrated_targets.json')

def worker(j):
    z,manifest,info,models,entries,ei,entry,targets,masks=DATA;m=models[j];mid=m['motif'];rep=m['representation'];x=z['scores'][j]
    code=__import__('pathlib').Path(__file__)
    folder=OUT/'kde';folder.mkdir(exist_ok=True);path=folder/f'{mid}_{rep}.json';key=digest([manifest['matrix_sha256'],mid,rep,sha(code),sha(code.with_name('sj_bandwidth.py')),TARGETS_KEY])
    if path.exists() and json.loads(path.read_text()).get('key')==key:return mid,rep,'cached'
    source=ei.get(m['source'].split(':')[1].split('/')[0].upper(),-1);mask=entry!=source;selected=[r for r in TARGETS if (r['motif'],r['representation'])==(mid,rep)];fit_cache={};rows=[]
    for r in selected:
        pid=r['target'].replace('eval:','').split('/')[0].upper();excluded=ei.get(pid,-1)
        if excluded not in fit_cache:
            mm=mask&(entry!=excluded);values=x[mm&np.isfinite(x)];total=int(mm.sum());unknown=int(np.sum(mm&np.isnan(x)));bandwidth=None
            try:bandwidth=sj_dpi(values)
            except ValueError:pass
            negative_mass=float(np.mean(ndtr(-values/bandwidth))) if bandwidth else None
            fit_cache[excluded]=(values,total,unknown,bandwidth,negative_mass)
        values,total,unknown,h,c0=fit_cache[excluded];status=r['status'];conditional=None
        if status=='no_match':lo=hi=1.
        elif status!='match' or h is None:lo=0.;hi=1.
        else:
            conditional=float(np.clip(np.mean(ndtr((r['lrmsd']-values)/h))-c0,0,1));lo=len(values)/total*conditional;hi=min(1.,lo+unknown/total)
        rows.append({'target':r['target'],'identifier':r['identifier'],'group':r['group'],'representation':rep,'motif':mid,'status':status,'candidate_status':r.get('candidate_status'),
            'representative':r.get('representative'),'SJ_DPI_bandwidth':h,'reference_chains':total,'finite_matches':len(values),'unknown_chains':unknown,
            'Gaussian_negative_mass':c0,'finite_conditional_integral_0_r':conditional,'allchain_mixture_KDE_bounds':[lo,hi],
            'allchain_empirical_bounds':r['p_bounds']['all_chains']})
    save(path,{'key':key,'motif':mid,'representation':rep,'rows':rows,
        'method':'chain-equal inclusive reference, whole source/target entries excluded; bandwidth refitted after each target-entry exclusion; Gaussian SJ-DPI integral from0 to r',
        'scope':'conditional finite-match integral and finite-match-mass-scaled mixture are both retained; unknown mass forms a separate range; Gaussian negative-support leakage reported, no boundary renormalization, no claim of zero true tail probability'})
    return mid,rep,'computed'

def main():
    with ProcessPoolExecutor(4,initializer=init) as pool:
        for r in pool.map(worker,range(60),chunksize=1):print('Gaussian SJ-DPI p-value sensitivity',*r,flush=True)
    rows=[r for p in sorted((OUT/'kde').glob('*.json')) for r in json.loads(p.read_text())['rows']];assert len(rows)==6325;save(OUT/'kde_targets.json',rows)
if __name__=='__main__':main()
