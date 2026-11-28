"""Modern-reference conceptual MA reproduction; frozen, auditable motif rule."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import argparse, json, random, time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import gemmi
from Bio.Align import PairwiseAligner
from ma_baseline import read_ca, search, align
from run_pilot import ROOT, DATA, SUBSET, dump

OUT=ROOT/'study'


def sequence_map(a,b):
    alg=PairwiseAligner(mode='global',match_score=2,mismatch_score=-1,
                        open_gap_score=-8,extend_gap_score=-.5)
    result=alg.align(''.join(r['label'] for r in a),''.join(r['label'] for r in b))[0]
    mapping={int(i):int(j) for xa,xb in zip(*result.aligned)
             for i,j in zip(range(*xa),range(*xb))}
    identical=sum(a[i]['label']==b[j]['label'] for i,j in mapping.items())
    identity=identical/max(1,len(mapping)); coverage=len(mapping)/len(a)
    return mapping,identity,coverage


def build_motif(identifier):
    path=DATA/(identifier[:4]+'.cif.gz'); rows=read_ca(path,identifier[4:] or None)
    xyz=np.array([r['xyz'] for r in rows])
    if identifier=='16pk':
        numbers=[39,45,376,399,202]
        ix=[next(i for i,r in enumerate(rows) if r['number']==n and not r['icode']) for n in numbers]
        provenance='2006 follow-up Figure 4; table-order ranks; exact labels'
        ligand=None
    else:
        structure=gemmi.read_structure(str(path))
        ligands=[]
        for ch in structure[0]:
            for res in ch:
                if gemmi.find_tabulated_residue(res.name).is_amino_acid() or res.name in ('HOH','WAT'):
                    continue
                atoms=[a for a in res if a.element.name not in ('H','D') and a.occ>0]
                if len(atoms)<6:
                    continue
                pts=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in atoms])
                ds=np.linalg.norm(xyz[:,None]-pts[None,:],axis=2).min(1)
                # Fix before outcome inspection: most CA contacts <=8A,
                # then ligand identifier; select five closest CA positions.
                ligands.append((-int((ds<=8).sum()),res.name,ch.name,str(res.seqid),ds))
        if ligands:
            chosen=sorted(ligands,key=lambda z:z[:4])[0]
            ix=np.argsort(chosen[4],kind='stable')[:5].tolist()
            provenance='largest-contact non-water ligand with >=6 heavy atoms; five nearest CA; distance-order ranks; exact labels'
            ligand={'name':chosen[1],'chain':chosen[2],'residue':chosen[3],'contacts_8A':-chosen[0]}
        else:
            # Reproducible geometric control only, NOT claimed catalytic motif.
            d=np.linalg.norm(xyz[:,None]-xyz[None,:],axis=2)
            center=int(np.argmax(((d<8)&(d>0)).sum(1)))
            ix=np.argsort(d[center],kind='stable')[:5].tolist()
            provenance='NO LIGAND: densest CA neighborhood geometric control; not functional-site reconstruction'
            ligand=None
    return {'id':identifier,'chain':rows[0]['chain'],'source_indices':ix,
            'residues':[rows[i] for i in ix], 'provenance':provenance,'ligand':ligand,
            'original_ET_recovered':False}


def worker(job):
    motif,target_id,path,chain,group,vicinity=job
    record={'motif':motif['id'],'target':target_id,'group':group,'vicinity':vicinity}
    try:
        target=read_ca(path,chain)
        major=read_ca(DATA/(motif['id'][:4]+'.cif.gz'),motif['chain'])
        mapping,identity,coverage=sequence_map(major,target)
        record.update(identity=identity,coverage=coverage,target_length=len(target),chain=target[0]['chain'])
        if group=='reference' and identity>=.3 and coverage>=.7:
            record['status']='homolog_excluded'
            return record
        xyz=np.array([r['xyz'] for r in motif['residues']])
        result=search(xyz,[{r['label']} for r in motif['residues']],
                      np.array([r['xyz'] for r in target]),[r['label'] for r in target],
                      vicinity=vicinity,timeout=5.,node_budget=50000)
        record.update(result)
        if group=='positive':
            expected=[mapping.get(i) for i in motif['source_indices']]
            record['cognate_indices']=expected
            record['mapping_available']=all(i is not None for i in expected)
            record['cognate_exact']=result['status']=='match' and result['indices']==expected
            if record['mapping_available']:
                record['cognate_label_compatible']=all(target[j]['label']==r['label'] for j,r in zip(expected,motif['residues']))
                record['cognate_lrmsd']=align(xyz,np.array([target[j]['xyz'] for j in expected]))[2]
        return record
    except Exception as exc:
        return dict(record,status='error',error=str(exc))


def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--reference',type=int,default=512)
    ap.add_argument('--workers',type=int,default=6); args=ap.parse_args()
    OUT.mkdir(exist_ok=True)
    families=json.loads((DATA/'families.json').read_text())
    motifs=[build_motif(f['major']) for f in families]; dump(OUT/'motifs.json',motifs)
    files=sorted(SUBSET.glob('*.pdb.gz')); random.Random(20261105).shuffle(files)
    original_ids={s[:4].upper() for f in families for s in [f['major']]+f['minors']}
    files=[p for p in files if p.name[:4].upper() not in original_ids][:args.reference]
    dump(OUT/'reference_panel.json',[str(p) for p in files])
    jobs=[]
    for motif,family in zip(motifs,families):
        for f in families:
            for t in f['minors']:
                jobs.append((motif,t,DATA/(t[:4]+'.cif.gz'),t[4:] or None,
                            'positive' if f['major']==family['major'] else 'negative',6.))
        for p in files:
            jobs.append((motif,p.name[:4],p,None,'reference',6.))
        # Prespecified vicinity sensitivity on positives only, no tuning.
        for v in (3.,9.):
            for t in family['minors']:
                jobs.append((motif,t,DATA/(t[:4]+'.cif.gz'),t[4:] or None,'positive',v))
    # Resume exact jobs, using the saved panel + motif definitions and fixed seed.
    output=OUT/'searches.jsonl'; done=set()
    if output.exists():
        for line in output.read_text().splitlines():
            r=json.loads(line); done.add((r['motif'],r['target'],r['group'],r['vicinity']))
    jobs=[j for j in jobs if (j[0]['id'],j[1],j[4],j[5]) not in done]
    dump(OUT/'configuration.json',{'reference_requested':args.reference,'epsilon':3,'k':30,
         'vicinity':6,'sensitivity':[3,9],'timeout':5,'nodes':50000,'workers':args.workers,
         'homolog_filter':'global aligned identity >=30% AND major coverage >=70%',
         'motif_rule':'five CA points, exact amino acid labels; no ET; follow-up 16pk override',
         'reference_unit':'first protein chain per sampled entry; not entity-mapped',
         'seed':20261105})
    start=time.time()
    with ProcessPoolExecutor(args.workers) as pool,output.open('a',encoding='utf-8',buffering=1) as out:
        for i,result in enumerate(pool.map(worker,jobs,chunksize=4)):
            out.write(json.dumps(result,allow_nan=False)+'\n')
            if (i+1)%100==0:
                print(f'{i+1}/{len(jobs)}; {time.time()-start:.1f}s',flush=True)
    print('Finished',len(jobs),flush=True)


if __name__=='__main__':main()
