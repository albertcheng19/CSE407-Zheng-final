"""Enumerate every protein chain in every model of every downloaded entry."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
import json,sqlite3,hashlib,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import gemmi,numpy as np
from run_pilot import ROOT,SUBSET

OUT=ROOT/'allchains'


def extract(path):
    path=Path(path);entry=path.name.split('.')[0]
    try:
        s=gemmi.read_structure(str(path));s.setup_entities()
        rows=[];nonprotein=0
        for mi,model in enumerate(s):
            for ci,chain in enumerate(model):
                residues={};aa_polymer=0
                for res in chain:
                    info=gemmi.find_tabulated_residue(res.name)
                    if res.entity_type!=gemmi.EntityType.Polymer or not info.is_amino_acid():continue
                    aa_polymer+=1
                    atoms=[a for a in res if a.name=='CA' and a.element.name=='C' and a.occ>0]
                    if not atoms:continue
                    atom=sorted(atoms,key=lambda a:(-a.occ,a.altloc))[0]
                    # Microheterogeneous alternatives at one residue position
                    # represent one site, not two independently matchable points.
                    key=(res.seqid.num,res.seqid.icode)
                    candidate=(float(atom.occ),res.name,atom.altloc,
                               info.one_letter_code.upper(),[atom.pos.x,atom.pos.y,atom.pos.z])
                    if key not in residues or (-candidate[0],candidate[1:3])<(-residues[key][0],residues[key][1:3]):
                        residues[key]=candidate
                if aa_polymer==0:
                    nonprotein+=1;continue
                xyz=np.array([v[4] for v in residues.values()],dtype='<f8').reshape((-1,3))
                labels=''.join(v[3] for v in residues.values())
                target=f'{entry}/model{mi+1}/chain{ci+1}:{chain.name}'
                rows.append((target,entry,mi+1,ci+1,chain.name,len(xyz),labels,xyz.tobytes(),
                             json.dumps([[k[0],k[1].strip()] for k in residues]),aa_polymer,
                             hashlib.sha256(labels.encode()+xyz.tobytes()).hexdigest()))
        return str(path),rows,{'entry':entry,'models':len(s),'protein_chains':len(rows),'nonprotein_chain_records':nonprotein,
                              'file_sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
    except Exception as exc:return str(path),[],{'entry':entry,'error':str(exc)}


def main():
    OUT.mkdir(exist_ok=True);files=sorted(SUBSET.glob('*.pdb.gz'))
    db=sqlite3.connect(OUT/'chains.sqlite')
    db.execute('CREATE TABLE IF NOT EXISTS chains(target TEXT PRIMARY KEY,entry TEXT,model INTEGER,ordinal INTEGER,chain TEXT,n INTEGER,labels TEXT,xyz BLOB,residue_ids TEXT,polymer_residues INTEGER,feature_sha256 TEXT)')
    db.execute('CREATE TABLE IF NOT EXISTS files(path TEXT PRIMARY KEY,report TEXT)')
    done={r[0] for r in db.execute('SELECT path FROM files')}
    start=time.time()
    with ProcessPoolExecutor(8) as pool:
        for i,(path,chains,report) in enumerate(pool.map(extract,[p for p in files if str(p) not in done],chunksize=16)):
            db.executemany('INSERT OR REPLACE INTO chains VALUES (?,?,?,?,?,?,?,?,?,?,?)',chains)
            db.execute('INSERT OR REPLACE INTO files VALUES (?,?)',(path,json.dumps(report)))
            if (i+1)%500==0:db.commit();print('Inventoried',i+1,'files',round(time.time()-start,1),'s',flush=True)
    db.commit()
    reports=[json.loads(r[0]) for r in db.execute('SELECT report FROM files')]
    lengths=np.array([r[0] for r in db.execute('SELECT n FROM chains')])
    summary={'input_files':len(files),'inventoried_files':len(reports),'errors':[r for r in reports if 'error'in r],
             'protein_chain_records':int(len(lengths)),'chains_without_CA':int((lengths==0).sum()),
             'chains_too_short_for_5point_motif':int((lengths<5).sum()),
             'models_total':sum(r.get('models',0) for r in reports),
             'length_quantiles':np.quantile(lengths,[0,.25,.5,.75,.95,.99,1]).tolist(),
             'source_bytes':sum(p.stat().st_size for p in files),
             'unit':'entry/model/chain ordinal:auth chain; all models; deposited coordinates only',
             'policy':'all polymer amino-acid chains; no length cap, no sequence deduplication; unique residue positions, highest CA occupancy'}
    (OUT/'inventory.json').write_text(json.dumps(summary,indent=2)+'\n')
    with (OUT/'chain_manifest.tsv').open('w',encoding='utf-8') as f:
        f.write('target\tentry\tmodel\tchain\tca_count\tpolymer_residues\tfeature_sha256\n')
        for r in db.execute('SELECT target,entry,model,chain,n,polymer_residues,feature_sha256 FROM chains ORDER BY target'):
            f.write('\t'.join(map(str,r))+'\n')
    db.close();print(json.dumps(summary,indent=2),flush=True)


if __name__=='__main__':main()
