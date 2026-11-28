"""Recover the author's exact motif specifications and run a cached target pilot."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import json,re,hashlib,sqlite3,time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import gemmi
from bs4 import BeautifulSoup
from run_pilot import ROOT,DATA
from v3_features import digest
from v3_training import mapping_info
from v3_run import engine_key
from fast_ma import search_fast,fit

OUT=ROOT/'proposal_audit_20261105/original_pilot'
SOURCE=ROOT/'proposal_audit_20261105/sources/lehigh_old.html'
EVAL=None

def get(features,identifier):
    return next(c for c in features.values() if c['entry'].lower()==identifier[:4].lower() and c['model']==1 and (len(identifier)==4 or c['chain']==identifier[4:]))

def prepare():
    OUT.mkdir(exist_ok=True)
    features=json.loads((ROOT/'pipeline_v3/evaluation_features.json').read_text());families=json.loads((DATA/'families.json').read_text())
    text=BeautifulSoup(SOURCE.read_bytes(),'html.parser').get_text(' ',strip=True)
    text=text.split('Protein families, with motifs defined:',1)[1].split('Experimental Protocol',1)[0]
    sections=re.findall(r'Motif:\s*(\w+)\s*:\s*(.*?)Evolutionarily related targets:\s*(.*?)(?=Motif:|$)',text,re.S)
    assert len(sections)==12
    raw=[];models=[];truth={};source_sha=hashlib.sha256(SOURCE.read_bytes()).hexdigest()
    for mid,sites,targets in sections:
        family=next(f for f in families if f['major']==mid);minor_ids=re.findall(r'\b[0-9][a-z0-9]{3}[A-Z]?\b',targets)
        assert minor_ids==family['minors'],(mid,minor_ids,family['minors'])
        rows=[];c=get(features,mid)
        for order,(aa,num,rank,labels) in enumerate(re.findall(r'([A-Z]{3})\s*#(-?\d+),\s*Rank\s*(\d+),\s*Sidechains Accepted:\s*([A-Z]+)',sites)):
            label=gemmi.find_tabulated_residue(aa).one_letter_code
            ix=[i for i,r in enumerate(c['residues']) if r['number']==int(num) and r['icode']=='' and r['label']==label]
            assert len(ix)==1,(mid,aa,num,ix)
            assert label in labels
            rows.append({'author_order':order,'name':aa,'label':label,'number':int(num),'icode':'','rank':int(rank),'allowed':list(labels),'source_index':ix[0]})
        assert 4<=len(rows)<=9
        motif={'motif':mid,'source':c['target'],'residues':rows,'minors':minor_ids,'source_url':'https://www.cse.lehigh.edu/~chen/papers/PSB2005/','source_sha256':source_sha}
        raw.append(motif)
        ordered=sorted(rows,key=lambda r:(r['rank'],r['author_order']))
        for rep in ('ca','sc'):
            points=[c['residues'][r['source_index']][rep] for r in ordered];allowed=[r['allowed'] for r in ordered]
            semantic={'points':points,'allowed':allowed,'representation':rep,'epsilon':3.,'k':30,'vicinity':6.}
            models.append({'motif':mid,'representation':rep,'points':points,'allowed':allowed,'ordered_sites':ordered,'model_hash':digest(semantic)})
        positions=[c['residues'][r['source_index']]['label_seq']-1 for r in ordered]
        for f in families:
            for identifier in f['minors']:
                target=get(features,identifier);_,_,_,choices,count=mapping_info(c['canonical'],target['canonical'],positions)
                lookup={r['label_seq']-1:i for i,r in enumerate(target['residues']) if r['label_seq'] is not None}
                expected=[];status='unique'
                for p in positions:
                    vals=choices[p]
                    if len(vals)!=1 or 'unexamined_optima' in vals:status='ambiguous';expected.append(None)
                    else:
                        j=lookup.get(next(iter(vals)));expected.append(j)
                        if j is None and status=='unique':status='gap_or_missing_coordinates'
                truth[mid+'|'+identifier]={'status':status,'indices':expected,'optimal_alignments':count,'target':target['target'],'group':'HP' if mid==f['major'] else 'NHP'}
    for name,data in [('author_motifs.json',raw),('models.json',models),('truth.json',truth)]:
        (OUT/name).write_text(json.dumps(data,indent=2))
    print('Recovered',len(raw),'motifs /',sum(len(m['residues']) for m in raw),'sites, all uniquely verified against local coordinates',flush=True)
    return features,models,truth

def init():
    global EVAL
    EVAL=json.loads((ROOT/'pipeline_v3/evaluation_features.json').read_text())

def worker(job):
    m,identifier,t,key=job;c=EVAL[t['target']];rs=c['residues'];rep=m['representation']
    x=np.array(m['points']);y=np.array([r[rep] for r in rs]);labels=[r['label'] for r in rs]
    r=search_fast(x,m['allowed'],y,labels)
    if r['status']=='unresolved':r=search_fast(x,m['allowed'],y,labels,timeout=30,node_budget=2000000)
    row={'key':key,'motif':m['motif'],'representation':rep,'target':identifier,**r,'group':t['group'],'truth_status':t['status'],'truth_indices':t['indices']}
    row['cognate']=t['status']=='unique' and r['status']=='match' and r['indices']==t['indices']
    if t['status']=='unique':
        row['cognate_labels_compatible']=all(labels[j] in a for j,a in zip(t['indices'],m['allowed']))
        _,_,rr,err=fit(x,y[t['indices']]);row['cognate_lrmsd']=float(rr);row['cognate_max_residual']=float(max(err))
    if r['status']=='match':
        assert len(r['indices'])==len(set(r['indices']))==len(x)
        assert all(labels[j] in a for j,a in zip(r['indices'],m['allowed']))
        _,_,rr,err=fit(x,y[r['indices']]);assert abs(rr-r['lrmsd'])<1e-10 and max(err)<3.
    return row

def main():
    from v3_environment import verify_environment
    verify_environment();features,models,truth=prepare();engine=engine_key()
    db=sqlite3.connect(OUT/'search_cache.sqlite');db.execute('CREATE TABLE IF NOT EXISTS cache(key TEXT PRIMARY KEY,payload TEXT)')
    jobs=[];results=[];hits=0;start=time.time()
    for m in models:
        for key,t in truth.items():
            if not key.startswith(m['motif']+'|'):continue
            identifier=key.split('|')[1];cachekey=digest([engine,m['model_hash'],digest(features[t['target']]),digest(t)])
            found=db.execute('SELECT payload FROM cache WHERE key=?',(cachekey,)).fetchone()
            if found and json.loads(found[0])['status'] in ('match','no_match'):results.append(json.loads(found[0]));hits+=1
            else:jobs.append((m,identifier,t,cachekey))
    with ProcessPoolExecutor(10,initializer=init) as pool:
        for i,row in enumerate(pool.map(worker,jobs,chunksize=4),1):
            db.execute('INSERT OR REPLACE INTO cache VALUES (?,?)',(row['key'],json.dumps(row)));results.append(row)
            if i%100==0:db.commit();print('Searched',i,'/',len(jobs),flush=True)
    db.commit();results.sort(key=lambda r:(r['representation'],r['motif'],r['target']))
    from v3_analyze import auc,signed_rank_exact
    metrics=[]
    for m in models:
        rs=[r for r in results if (r['motif'],r['representation'])==(m['motif'],m['representation'])];hp=[r for r in rs if r['group']=='HP']
        values=lambda group,best:[r['lrmsd'] if r['status']=='match' else (3.1 if r['status']=='no_match' else best) for r in rs if r['group']==group]
        metrics.append({'motif':m['motif'],'representation':m['representation'],'auc_lower':auc(values('HP',3.1),values('NHP',0.)),
                        'auc_upper':auc(values('HP',0.),values('NHP',3.1)),'cognate':sum(r['cognate'] for r in hp),'HP_total':len(hp),
                        'truth_unavailable':sum(r['truth_status']!='unique' for r in hp),'statuses':dict(Counter(r['status'] for r in rs))})
    summary={'searches':len(results),'computed':len(jobs),'cache_hits':hits,'seconds':time.time()-start,'metrics':metrics,
             'tie_rule':'increasing original ET rank, ties preserve author supplemental list order; original within-rank tie rule unknown',
             'truth':'independent canonical sequence alignment with all optimal maps up to 128; NOT original family MSA truth',
             'source':'author supplemental definitions verified against current mmCIF; original 2003 coordinates/reference set not recovered'}
    summary['status_counts']=dict(Counter(r['status'] for r in results))
    summary['CA_feasible_independent_cognate_audit']={'cases':sum(r['representation']=='ca' and r['group']=='HP' and r.get('cognate_labels_compatible',False) and r.get('cognate_max_residual',999)<3. for r in results),
        'missed_or_worse':[r['target'] for r in results if r['representation']=='ca' and r['group']=='HP' and r.get('cognate_labels_compatible',False) and r.get('cognate_max_residual',999)<3. and (r['status']!='match' or r['lrmsd']>r['cognate_lrmsd']+1e-8)]}
    delta=[next(r for r in metrics if r['motif']==m['motif'] and r['representation']=='sc')['auc_lower']-m['auc_lower'] for m in metrics if m['representation']=='ca']
    rng=np.random.default_rng(4081);ci=np.quantile(rng.choice(delta,(10000,12),replace=True).mean(1),[.025,.975]).tolist()
    summary['paired_SC_minus_CA']={'mean_delta_auc':float(np.mean(delta)),'bootstrap_95CI':ci,'exact_signed_rank_p':signed_rank_exact(delta),'exploratory':'new original-input analysis after seeing proxy-input results; not a new independent confirmatory study'}
    for rep in ('ca','sc'):
        summary[rep]={'cognate':sum(r['cognate'] for r in metrics if r['representation']==rep),'truth_unavailable':sum(r['truth_unavailable'] for r in metrics if r['representation']==rep),'macro_auc_lower':float(np.mean([r['auc_lower'] for r in metrics if r['representation']==rep]))}
    (OUT/'results.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in results));(OUT/'summary.json').write_text(json.dumps(summary,indent=2))
    print({k:v for k,v in summary.items() if k!='metrics'},flush=True)

if __name__=='__main__':main()
