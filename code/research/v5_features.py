"""Compact, source-verified five-representation features for every reference chain."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import json,hashlib,sqlite3,zlib,time,itertools,inspect
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,wait,FIRST_COMPLETED
import numpy as np,gemmi
from run_pilot import ROOT
from v3_features import digest
from v4_features import TIP,virtual_cb

OUT=ROOT/'pipeline_v5';OUT.mkdir(exist_ok=True)

def pack(c):return zlib.compress(json.dumps(c,separators=(',',':')).encode(),3)
def unpack(b):return json.loads(zlib.decompress(b))
def parser_key():return digest([hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),TIP,inspect.getsource(virtual_cb),gemmi.__version__,np.__version__])

def augment(c,structure):
    ch=next(ch for ch in structure[c['model']-1] if ch.name==c['chain'])
    by={}
    for r in ch:by.setdefault((r.seqid.num,r.seqid.icode.strip(),r.name),[]).append(r)
    rows=[]
    for r in c['residues']:
        matches=by[(r['number'],r['icode'],r['name'])]
        # PDB microheterogeneity can yield repeated residue records. Select the
        # exact frozen CA conformer rather than silently choosing the first.
        matching=[x for x in matches if any(a.name=='CA' and a.occ>0 and np.allclose(a.pos.tolist(),r['ca'],atol=1e-9) for a in x)]
        if len(matching)!=1:raise ValueError(f'Ambiguous residue record {c["target"]}/{r["number"]}: {len(matching)}')
        atoms={}
        for a in matching[0]:
            if a.occ<=0 or a.element.name in ('H','D') or a.altloc not in ('\x00',r['altloc']):continue
            if a.name not in atoms or (-a.occ,a.altloc)<(-atoms[a.name].occ,atoms[a.name].altloc):atoms[a.name]=a
        if 'CA' not in atoms or not np.allclose(atoms['CA'].pos.tolist(),r['ca'],atol=1e-9):raise ValueError('Frozen CA conformer mismatch')
        if r['label']=='G' and all(k in atoms for k in ('N','CA','C')):
            cb=virtual_cb({k:{'xyz':atoms[k].pos.tolist()} for k in ('N','CA','C')});cb_origin='virtual_gly'
        elif 'CB' in atoms:cb=atoms['CB'].pos.tolist();cb_origin='observed'
        else:cb=r['ca'];cb_origin='CA_missing_backbone_or_CB'
        name=TIP.get(r['label'],'CA')
        if r['name']=='MSE' and name=='SD':name='SE'
        rows.append({k:r[k] for k in ('number','icode','name','label','label_seq','ca','sc','complete','fallback') }|
                    {'cb':cb,'cb_origin':cb_origin,'tip':atoms[name].pos.tolist() if name in atoms else r['ca'],'tip_fallback':name not in atoms})
    return {k:c[k] for k in ('target','entry','model','chain','canonical','canonical_source','stratum')}|{'residues':rows}

def compute(job):
    path,expected,stratum,base=job;actual=hashlib.sha256(Path(path).read_bytes()).hexdigest()
    if actual!=expected:raise RuntimeError(f'Frozen coordinate file changed: {path}')
    s=gemmi.read_structure(path);records=[]
    for payload in base:
        c=json.loads(payload);r=augment(c,s);records.append((r['target'],r['entry'],stratum,digest(r),pack(r)))
    return path,actual,stratum,records

def main():
    from v3_environment import verify_environment
    verify_environment();start=time.time();src=sqlite3.connect(ROOT/'pipeline_v3/features.sqlite');db=sqlite3.connect(OUT/'features.sqlite');key=parser_key()
    db.execute('CREATE TABLE IF NOT EXISTS files(path TEXT PRIMARY KEY,source_sha TEXT,parser TEXT,stratum TEXT,entry TEXT)')
    db.execute('CREATE TABLE IF NOT EXISTS chains(target TEXT PRIMARY KEY,entry TEXT,stratum TEXT,feature_hash TEXT,payload BLOB)')
    files=src.execute("SELECT path,source_sha,stratum FROM files WHERE stratum!='evaluation' ORDER BY stratum,path").fetchall()
    done=hit=0
    def jobs():
        nonlocal hit
        for path,sha,stratum in files:
            found=db.execute('SELECT source_sha,parser FROM files WHERE path=?',(path,)).fetchone()
            if found==(sha,key):hit+=1;continue
            entry=Path(path).name.split('.')[0]
            base=[r[0] for r in src.execute('SELECT payload FROM chains WHERE entry=? AND stratum=? ORDER BY target',(entry,stratum))]
            yield str(path),sha,stratum,base
    iterator=iter(jobs())
    with ProcessPoolExecutor(14) as pool:
        pending={pool.submit(compute,j) for j in itertools.islice(iterator,28)}
        while pending:
            finished,pending=wait(pending,return_when=FIRST_COMPLETED)
            for future in finished:
                path,sha,stratum,rows=future.result();entry=Path(path).name.split('.')[0]
                db.execute('DELETE FROM chains WHERE entry=? AND stratum=?',(entry,stratum))
                db.executemany('INSERT INTO chains VALUES (?,?,?,?,?)',rows);db.execute('INSERT OR REPLACE INTO files VALUES (?,?,?,?,?)',(path,sha,key,stratum,entry));done+=1
                if done%500==0:db.commit();print('Reference features',done,'cache',hit,'/',len(files),'elapsed',round(time.time()-start,1),flush=True)
                job=next(iterator,None)
                if job is not None:pending.add(pool.submit(compute,job))
    db.execute('CREATE INDEX IF NOT EXISTS feature_entry ON chains(entry,stratum)');db.commit()
    counts=dict(db.execute('SELECT stratum,COUNT(*) FROM chains GROUP BY stratum'));n=sum(counts.values());assert n==64602
    report={'files':len(files),'entries':db.execute('SELECT COUNT(DISTINCT entry) FROM chains').fetchone()[0],'chain_models':n,'counts':counts,
        'parsed_files':done,'cache_files':hit,'parser':key,'elapsed_seconds':time.time()-start,'source_validation':'every parsed file actual SHA256 equals frozen source inventory; no chain/model removed'}
    (OUT/'feature_manifest.json').write_text(json.dumps(report,indent=2));print(report,flush=True)

if __name__=='__main__':main()
