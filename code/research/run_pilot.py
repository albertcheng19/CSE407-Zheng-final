"""Acquire original targets and run a clearly labeled 16pk surrogate pilot."""
import csv
import gzip
import hashlib
import json
import platform
import random
import sys
import os
import ssl
import certifi
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import scipy
import gemmi
from ma_baseline import read_ca, search

ROOT = Path(os.environ.get('MA_PROJECT_ROOT', Path(__file__).resolve().parent))
DATA = ROOT/'data'
RESULTS = ROOT/'results'
SUBSET = ROOT.parent/'pdb_subset'
FAMILIES = '''16pk 1vpe 1php
1bqk 8paz 1aaj 1aan 1ag6 1b3i 1baw 1bxa 1bxv 1paz 1pza 1pzb 1pzc 1zia 1zib 2plt 2rac 3paz 1aac
1amk 1tpe
1aky 5ukd 1qf9 1uke 1zin 1zio 1zip 2ak2 2ukd 3ukd 4ukd 1ak2
1a6m 1ymc 1dwr 1dws 1dwt 1m6c 1mbs 1mno 1mwd 1myg 1pmb 1wla 1ymb 1azi
1a3k 1slt 1sla 1slc 1qmj
1finA 1hcl 1hck 1b38
1ukrA 1xyn 1xnb 1yna
3lzt 2ihl 2lz2 1jhlA 1ghlA 1fbiX 1lz3 1hhl 1jug 2eql 1gd6A 1f6rA 1hfx
7a3hA 1g01A 1egzA
1juk 1j5tA 1i4nA
1f8eA 1nn2 1nsbA'''


def dump(path, value):
    path.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n',encoding='utf-8')


def acquire(pid):
    path=DATA/(pid+'.cif.gz')
    url=f'https://files.rcsb.org/download/{pid}.cif.gz'
    try:
        if not path.exists():
            with urllib.request.urlopen(url,timeout=40,context=ssl.create_default_context(cafile=certifi.where())) as response:
                content=response.read()
            gzip.decompress(content)
            path.write_bytes(content)
        gemmi.read_structure(str(path))
        return {'id':pid,'status':'ok','url':url,'sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
    except Exception as exc:
        return {'id':pid,'status':'error','error':str(exc),'url':url}


def main():
    DATA.mkdir(exist_ok=True); RESULTS.mkdir(exist_ok=True)
    families=[line.split() for line in FAMILIES.splitlines()]
    assert len(families)==12 and sum(len(f)-1 for f in families)==73
    dump(DATA/'families.json',[{'major':f[0],'minors':f[1:]} for f in families])
    ids=sorted({s[:4] for f in families for s in f})
    with ThreadPoolExecutor(6) as pool:
        acquired=list(pool.map(acquire,ids))
    dump(DATA/'acquisition.json',acquired)
    print('Acquisition:',len(acquired),'errors:',sum(r['status']!='ok' for r in acquired),flush=True)
    dump(RESULTS/'environment.json',{'python':sys.executable,'version':sys.version,'platform':platform.platform(),
         'numpy':np.__version__,'scipy':scipy.__version__,'gemmi':gemmi.__version__})
    # Follow-up paper Figure 4 lists these residues, NOT original ET ranks.
    # Table order is an explicit provisional ranking; labels are exact identity.
    residues=[('R',39),('P',45),('G',376),('G',399),('K',202)]
    major=read_ca(DATA/'16pk.cif.gz')
    motif=[]
    for label,num in residues:
        candidates=[r for r in major if r['number']==num and not r['icode'] and r['label']==label]
        if len(candidates)!=1:
            raise ValueError(f'Missing/ambiguous motif residue {label}{num}')
        motif.append(candidates[0])
    dump(DATA/'motif_16pk_surrogate.json',{'source':'311.2006.pdf, Figure 4',
         'fidelity':'follow-up residue list; original 2005 motif and ET ranks/alternates NOT recovered',
         'rank_rule':'table order','labels':'exact amino acid identity','residues':motif})
    xyz=np.array([r['xyz'] for r in motif]); allowed=[{r['label']} for r in motif]
    # Independent residue identity diagnostic, not a reconstructed myoglobin motif.
    anchor={}
    for pid in ['1a6m','1m6c','1mno']:
        anchor[pid]=[r for r in read_ca(DATA/(pid+'.cif.gz')) if r['number']==68 and not r['icode']]
    dump(RESULTS/'residue68_identity.json',{'status':'identity diagnostic only; original motif unavailable','structures':anchor})
    jobs=[('self','16pk',DATA/'16pk.cif.gz',None)]
    for family in families:
        for identifier in family[1:]:
            jobs.append(('same_family' if family[0]=='16pk' else 'other_family',identifier,
                         DATA/(identifier[:4]+'.cif.gz'),identifier[4:] or None))
    # Entry sampling only: no claim of chain-level nonredundancy or homolog removal.
    selected=sorted(SUBSET.glob('*.pdb.gz'))
    random.Random(0).shuffle(selected)
    sample=selected[:32]
    dump(DATA/'pilot_subset_ids.json',[p.stem.split('.')[0] for p in sample])
    jobs.extend(('modern_unfiltered',p.stem.split('.')[0],p,None) for p in sample)
    with (RESULTS/'pilot.jsonl').open('w',encoding='utf-8',buffering=1) as out:
        for i,(group,identifier,path,chain) in enumerate(jobs):
            row={'target':identifier,'group':group}
            try:
                target=read_ca(path,chain)
                row.update(search(xyz,allowed,np.array([r['xyz'] for r in target]),
                                  [r['label'] for r in target],timeout=10))
                row['target_residues']=len(target)
                row['chain']=target[0]['chain']
                row['mapping']=[target[j] for j in row['indices']] if row['indices'] else None
            except Exception as exc:
                row.update(status='error',error=str(exc))
            out.write(json.dumps(row,allow_nan=False)+'\n')
            print(i+1,len(jobs),identifier,row['status'],row.get('lrmsd'),flush=True)
    rows=[json.loads(s) for s in (RESULTS/'pilot.jsonl').read_text().splitlines()]
    from collections import Counter
    dump(RESULTS/'pilot_summary.json',{'experiment':'16pk surrogate CA pilot; not a 12-motif reproduction',
         'searches':len(rows),'counts':dict(Counter(r['status'] for r in rows)),
         'groups':{g:dict(Counter(r['status'] for r in rows if r['group']==g)) for g in {r['group'] for r in rows}},
         'same_family':[r for r in rows if r['group']=='same_family'],
         'parameters':{'epsilon':3,'k':30,'vicinity':6,'timeout_seconds':10,'node_budget':100000}})


if __name__=='__main__':
    main()
