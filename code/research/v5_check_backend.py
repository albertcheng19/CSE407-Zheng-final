"""Fresh interleaved numerical/performance comparison, never outcome tuning."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import json,sqlite3,time
import numpy as np
from v5_features import OUT,unpack
from v5_matrix import save
from v4_run import search as old_search,validate
from v5_planar_run import search as new_search
from run_pilot import ROOT

def main():
    db=sqlite3.connect(OUT/'reference_cache.sqlite',timeout=120);fd=sqlite3.connect(OUT/'features.sqlite');models=json.loads((ROOT/'pipeline_v4/models.json').read_text());targets=[]
    for lo,hi in [(200,300),(600,800)]:
        target=db.execute('SELECT target FROM chain_info WHERE length>=? AND length<? ORDER BY target LIMIT 1',(lo,hi)).fetchone()[0];targets.append(target)
    features={t:unpack(fd.execute('SELECT payload FROM chains WHERE target=?',(t,)).fetchone()[0]) for t in targets};rows=[];differences=[]
    for rep in ('ca','dual'):
        m=next(m for m in models if m['representation']==rep);new_search(m,features[targets[0]],timeout=1000,node_budget=100)
    rng=np.random.default_rng(614)
    for repeat in range(2):
        for target in targets:
            mm=list(models);rng.shuffle(mm)
            for m in mm:
                engines=[('svd',old_search),('planar',new_search)];rng.shuffle(engines);results={}
                for name,search in engines:
                    t=time.perf_counter();r=search(m,features[target]);first=r['status']
                    if first=='unresolved':r=search(m,features[target],timeout=30,node_budget=2000000)
                    duration=time.perf_counter()-t;validate(m,features[target],r);results[name]=r;rows.append({'engine':name,'repeat':repeat,'target':target,'length':len(features[target]['residues']),'motif':m['motif'],'representation':m['representation'],'seconds':duration,'status':r['status']})
                a=results['svd'];b=results['planar']
                if a['status'] in ('match','no_match') and (a['status']!=b['status'] or a['indices']!=b['indices'] or (a['status']=='match' and abs(a['lrmsd']-b['lrmsd'])>1e-9)):differences.append({'target':target,'motif':m['motif'],'representation':m['representation'],'svd':a,'planar':b})
            print('Seed backend comparison',repeat+1,target,flush=True)
    times={name:sum(r['seconds'] for r in rows if r['engine']==name) for name in ('svd','planar')};folder=OUT/'kernel_checks';folder.mkdir(exist_ok=True);save(folder/'seed_backend_benchmark.json',{'records':rows,'differences':differences,'total_seconds':times,'speed_ratio':times['svd']/times['planar']});print(times,'speed ratio',times['svd']/times['planar'],'differences',len(differences),flush=True)
if __name__=='__main__':main()
