"""Content-addressed all-chain CA/side-chain features with coherent altlocs."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import hashlib,json,sqlite3,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,ThreadPoolExecutor,wait,FIRST_COMPLETED
import inspect,itertools
import numpy as np,gemmi
from run_pilot import ROOT,DATA

OUT=ROOT/'pipeline_v3';OUT.mkdir(exist_ok=True)
EXPECTED={'A':'CB','R':'CB CG CD NE CZ NH1 NH2','N':'CB CG OD1 ND2','D':'CB CG OD1 OD2','C':'CB SG','Q':'CB CG CD OE1 NE2','E':'CB CG CD OE1 OE2','G':'','H':'CB CG ND1 CD2 CE1 NE2','I':'CB CG1 CG2 CD1','L':'CB CG CD1 CD2','K':'CB CG CD CE NZ','M':'CB CG SD CE','F':'CB CG CD1 CD2 CE1 CE2 CZ','P':'CB CG CD','S':'CB OG','T':'CB OG1 CG2','W':'CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2','Y':'CB CG CD1 CD2 CE1 CE2 CZ OH','V':'CB CG1 CG2'}
PARSER_VERSION='coherent-altloc-polymer-CA-SC-fullseq-v3.1'


def digest(obj):return hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def parse(path):
    # Native mmCIF already has label_seq_id. PDB reference scoring needs no
    # coordinate-to-SEQRES reassignment; avoiding it saves expensive alignments.
    s=gemmi.read_structure(str(path));s.setup_entities()
    entry=Path(path).name.split('.')[0];chains=[]
    for mi,model in enumerate(s):
        for ci,ch in enumerate(model):
            grouped={};aa=0
            annotated=any(r.entity_type==gemmi.EntityType.Polymer and gemmi.find_tabulated_residue(r.name).is_amino_acid() for r in ch)
            peptide_indices=set()
            if not annotated:
                aa_res=[(i,r) for i,r in enumerate(ch) if gemmi.find_tabulated_residue(r.name).is_amino_acid()]
                edges=0
                for (i,left),(j,right) in zip(aa_res,aa_res[1:]):
                    cs=[a for a in left if a.name=='C' and a.occ>0];ns=[a for a in right if a.name=='N' and a.occ>0]
                    if cs and ns and cs[0].pos.dist(ns[0].pos)<=1.9:
                        peptide_indices.update((i,j));edges+=1
                if edges<2:peptide_indices.clear()
            for ri,r in enumerate(ch):
                info=gemmi.find_tabulated_residue(r.name)
                if not info.is_amino_acid() or (r.entity_type!=gemmi.EntityType.Polymer and ri not in peptide_indices):continue
                aa+=1;cas=[a for a in r if a.name=='CA' and a.element.name=='C' and a.occ>0]
                if not cas:continue
                ca=min(cas,key=lambda a:(-a.occ,a.altloc));key=(r.seqid.num,r.seqid.icode.strip())
                tie=(-float(ca.occ),r.name,ca.altloc)
                if key in grouped and tie>=grouped[key][0]:continue
                alt=ca.altloc
                if alt=='\x00':
                    alternates={a.altloc for a in r if a.altloc!='\x00' and a.occ>0}
                    if alternates:alt=min(alternates,key=lambda v:(-np.mean([a.occ for a in r if a.altloc==v]),v))
                atoms={}
                for a in r:
                    if a.occ<=0 or a.element.name in ('H','D') or a.altloc not in ('\x00',alt):continue
                    if a.name not in atoms or (-a.occ,a.altloc)<(-atoms[a.name].occ,atoms[a.name].altloc):atoms[a.name]=a
                label=info.one_letter_code.upper();expected=EXPECTED.get(label,'').split()
                if r.name=='MSE':expected=['SE' if a=='SD' else a for a in expected]
                complete=label in EXPECTED and all(a in atoms for a in expected)
                fallback=label=='G' or not complete or not expected
                xyz=[ca.pos.x,ca.pos.y,ca.pos.z]
                side=[atoms[a].pos.tolist() for a in expected if a in atoms]
                centroid=xyz if fallback else np.mean(side,axis=0).tolist()
                grouped[key]=(tie,{'number':key[0],'icode':key[1],'name':r.name,'label':label,'ca':xyz,'sc':centroid,
                                  'fallback':fallback,'complete':complete,'altloc':alt,'label_seq':r.label_seq})
            if not aa:continue
            residues=[v[1] for v in grouped.values()];poly=ch.get_polymer();entity=s.get_entity_of(poly) if len(poly) else None
            full=''.join(gemmi.find_tabulated_residue(x).one_letter_code.upper() for x in entity.full_sequence) if entity and entity.full_sequence else ''.join(r['label'] for r in residues)
            canonical_source='SEQRES/entity' if entity and entity.full_sequence else 'observed_only'
            if canonical_source=='observed_only':
                for i,r in enumerate(residues):r['label_seq']=i+1
            chains.append({'target':f'{entry}/model{mi+1}/chain{ci+1}:{ch.name}','entry':entry,'model':mi+1,'chain':ch.name,
                           'canonical':full,'canonical_source':canonical_source,'annotation_repaired':bool(peptide_indices),
                           'residues':residues,'polymer_residues':aa})
    return chains


def extract(job):
    path,sha,stratum=job
    try:return path,sha,stratum,parse(path),None
    except Exception as e:return path,sha,stratum,[],str(e)


def source_hash(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    from v3_environment import verify_environment
    verify_environment()
    db=sqlite3.connect(OUT/'features.sqlite');db.execute('CREATE TABLE IF NOT EXISTS files(path TEXT PRIMARY KEY,source_sha TEXT,parser TEXT,stratum TEXT,error TEXT)')
    db.execute('CREATE TABLE IF NOT EXISTS chains(target TEXT PRIMARY KEY,entry TEXT,stratum TEXT,feature_hash TEXT,payload TEXT)')
    parser_hash=digest([inspect.getsource(parse),EXPECTED,PARSER_VERSION])
    jobs=[]
    for directory,stratum in [('allchains','old30'),('additional_inventory','addition90')]:
        with sqlite3.connect(ROOT/directory/'chains.sqlite') as source:
            for path,report in source.execute('SELECT path,report FROM files'):
                sha=json.loads(report)['file_sha256'];found=db.execute('SELECT source_sha,parser FROM files WHERE path=?',(path,)).fetchone()
                if found!=(sha,parser_hash):jobs.append((path,sha,stratum))
    for path in sorted(DATA.glob('*.cif.gz')):
        sha=hashlib.sha256(path.read_bytes()).hexdigest();found=db.execute('SELECT source_sha,parser FROM files WHERE path=?',(str(path),)).fetchone()
        if found!=(sha,parser_hash):jobs.append((str(path),sha,'evaluation'))
    # Validate bytes even on a cache hit. The frozen inventory hash must never
    # stand in for a changed local file. This is cheap compared with parsing.
    sources=[]
    for directory in ('allchains','additional_inventory'):
        with sqlite3.connect(ROOT/directory/'chains.sqlite') as source:
            sources.extend((p,json.loads(r)['file_sha256']) for p,r in source.execute('SELECT path,report FROM files'))
    with ThreadPoolExecutor(8) as pool:
        for (path,expected),actual in zip(sources,pool.map(source_hash,[p for p,h in sources])):
            if actual!=expected:raise RuntimeError(f'Frozen source changed: {path}; refresh inventory in a new dataset version')
    start=time.time()
    with ProcessPoolExecutor(12) as pool:
        iterator=iter(jobs);pending={pool.submit(extract,j) for j in itertools.islice(iterator,24)};i=0
        while pending:
            finished,pending=wait(pending,return_when=FIRST_COMPLETED)
            for future in finished:
                path,sha,stratum,chains,error=future.result()
                db.execute('DELETE FROM chains WHERE entry=? AND stratum=?',(Path(path).name.split('.')[0],stratum))
                db.execute('INSERT OR REPLACE INTO files VALUES (?,?,?,?,?)',(path,sha,parser_hash,stratum,error))
                for c in chains:
                    if stratum=='evaluation':c['target']='eval:'+c['target']
                    c['stratum']=stratum;c['source_sha']=sha;c['parser_hash']=parser_hash
                    db.execute('INSERT OR REPLACE INTO chains VALUES (?,?,?,?,?)',(c['target'],c['entry'],stratum,digest(c),json.dumps(c)))
                i+=1
                if i%1000==0:db.commit();print('Features',i,'/',len(jobs),round(time.time()-start,1),'s',flush=True)
                job=next(iterator,None)
                if job is not None:pending.add(pool.submit(extract,job))
    db.execute('CREATE INDEX IF NOT EXISTS features_entry ON chains(entry,stratum)');db.commit()
    summary={'parser':PARSER_VERSION,'parser_code_sha':parser_hash,'recomputed_files':len(jobs),
             'files':dict(db.execute('SELECT stratum,COUNT(*) FROM files GROUP BY stratum')),
             'chains':dict(db.execute('SELECT stratum,COUNT(*) FROM chains GROUP BY stratum')),
             'errors':db.execute('SELECT path,error FROM files WHERE error IS NOT NULL').fetchall()}
    (OUT/'feature_manifest.json').write_text(json.dumps(summary,indent=2));print(summary);db.close()


if __name__=='__main__':main()
