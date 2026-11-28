"""Score independently mapped candidate sites without consulting MA matches."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import json,sqlite3
from collections import Counter
import numpy as np
from v5_features import OUT,unpack
from v5_matrix import save,sha
from v4_dual import layout
from fast_ma import fit
from v3_features import digest
from run_pilot import ROOT

def main():
    models=json.loads((ROOT/'pipeline_v4/models.json').read_text());truth=json.loads((OUT/'validation/clustered_candidates.json').read_text());fd=sqlite3.connect(OUT/'features.sqlite')
    key=digest([models,truth,sha(__import__('pathlib').Path(__file__)),json.loads((OUT/'feature_manifest.json').read_text())['parser']]);path=OUT/'validation/cognate_geometry.json'
    if path.exists() and json.loads(path.read_text()).get('key')==key:print('Independent candidate-site geometry cached',flush=True);return
    rows=[]
    for candidate in truth:
        for c in candidate['chains']:
            feature=unpack(fd.execute('SELECT payload FROM chains WHERE target=?',(c['target'],)).fetchone()[0]);rs=feature['residues']
            for m in models:
                if m['motif']!=candidate['motif']:continue
                row={'motif':m['motif'],'representation':m['representation'],'target':c['target'],'sequence_id':candidate['sequence_id'],'truth_status':c['truth_status']}
                if c['truth_status']=='unique':
                    ix=c['indices'];rep=m['representation'];row['target_labels']=[rs[i]['label'] for i in ix];row['label_compatible']=all(rs[i]['label'] in allowed for i,allowed in zip(ix,m['allowed']))
                    if rep=='dual':
                        order=layout(len(ix));x=np.array([(m['points'] if t==0 else m['secondary'])[i] for i,t in order]);y=np.array([rs[ix[i]]['ca' if t==0 else 'sc'] for i,t in order])
                    else:x=np.array(m['points']);y=np.array([rs[i][rep] for i in ix])
                    _,_,r,errors=fit(x,y);row.update(lrmsd=float(r),max_residual=float(max(errors)),geometrically_feasible=bool(max(errors)<3.),nongly_incomplete_sites=sum(rs[i]['label']!='G' and not rs[i]['complete'] for i in ix),
                        CB_fallback_sites=sum(rs[i]['cb_origin']=='CA_missing_backbone_or_CB' for i in ix),TIP_fallback_sites=sum(rs[i]['tip_fallback'] for i in ix))
                rows.append(row)
    assert len(rows)==1945
    save(path,{'key':key,'rows':rows,'policy':'independently mapped positions only; no search outcome used to select or revise truth','summary':{rep:dict(Counter('unknown' if r['truth_status']!='unique' else ('label_incompatible' if not r['label_compatible'] else ('geometrically_infeasible' if not r['geometrically_feasible'] else 'feasible_cognate')) for r in rows if r['representation']==rep)) for rep in ('ca','cb','sc','tip','dual')}})
    print('Independent candidate-site geometry completed',flush=True)
if __name__=='__main__':main()
