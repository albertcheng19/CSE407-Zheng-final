"""Geometry-independent family-MSA cognate audit using two fixed MAFFT modes."""
import json,hashlib,subprocess,io,os
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from Bio import AlignIO
from run_pilot import ROOT
from v3_features import digest
from original_motif_recheck import get

OUT=ROOT/'pipeline_v4';SOURCES=ROOT/'proposal_audit_20261105/sources'
DISTRO='ZebraheartBench'

def linux(path):
    p=Path(path).resolve();return '/mnt/'+p.drive[0].lower()+str(p)[2:].replace('\\','/')

def read_map(path):
    rows={};name=None
    for line in path.read_text().splitlines():
        line=line.strip()
        if line.startswith('>'):name=line[1:];rows[name]={}
        elif line and not line.startswith('#'):
            aa,pos,col=[x.strip() for x in line.split(',')]
            rows[name][int(pos)]=None if col=='-' else int(col)
    return rows

def run_family(job):
    motif,features,version=job;mid=motif['motif'];pid=mid[:4];folder=OUT/'msa'/mid;folder.mkdir(parents=True,exist_ok=True)
    msf=next(SOURCES.glob(pid+'_*.msf'));raw=msf.read_text();alignment=AlignIO.read(io.StringIO(raw.replace('Type: A','Type: P')),'msf')
    reference=folder/'reference.fasta';reference.write_text(''.join('>'+r.id+'\n'+str(r.seq).upper()+'\n' for r in alignment))
    sequences={'local_major':get(features,mid)}
    sequences.update({'minor_'+identifier:get(features,identifier) for identifier in motif['minors']})
    added=folder/'added.fasta';added.write_text(''.join('>'+name+'\n'+''.join(c if c in 'ACDEFGHIKLMNPQRSTVWY' else 'X' for c in data['canonical'])+'\n' for name,data in sequences.items()))
    key=digest([hashlib.sha256(msf.read_bytes()).hexdigest(),added.read_text(),version,'MAFFT-add-vs-addfragments-mapout-keeplength-v1'])
    metadata=folder/'manifest.json';maps={}
    for mode in ('add','addfragments'):
        mode_added=folder/(mode+'.fasta');mode_added.write_bytes(added.read_bytes());mapfile=Path(str(mode_added)+'.map');outfile=folder/(mode+'_alignment.fasta')
        previous=json.loads(metadata.read_text()) if metadata.exists() else {}
        valid=previous.get('key')==key and mapfile.exists() and outfile.exists() and all(hashlib.sha256(p.read_bytes()).hexdigest()==previous.get('outputs',{}).get(p.name) for p in (mapfile,outfile))
        if not valid:
            args=['wsl','-d',DISTRO,'--','mafft','--thread','2','--auto','--'+mode,linux(mode_added),'--mapout','--keeplength',linux(reference)]
            with outfile.open('wb') as stdout,(folder/(mode+'.stderr')).open('wb') as stderr:
                r=subprocess.run(args,stdout=stdout,stderr=stderr,timeout=600)
            if r.returncode:raise RuntimeError(f'MAFFT failed for {mid}/{mode}; inspect saved stderr')
        maps[mode]=read_map(mapfile)
        assert set(maps[mode])==set(sequences)
    products=[folder/(mode+suffix) for mode in ('add','addfragments') for suffix in ('.fasta.map','_alignment.fasta')]
    metadata.write_text(json.dumps({'key':key,'mafft':version,'reference_msf_sha256':hashlib.sha256(msf.read_bytes()).hexdigest(),
        'outputs':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in products},
        'note':'fixed later UET MSA, not recovered original MSA; no geometry or search predictions used'},indent=2))
    source=sequences['local_major'];ordered=sorted(motif['residues'],key=lambda r:(r['rank'],r['author_order']))
    positions=[source['residues'][r['source_index']]['label_seq'] for r in ordered];result=[]
    for identifier in motif['minors']:
        target=sequences['minor_'+identifier];lookup={r['label_seq']:i for i,r in enumerate(target['residues']) if r['label_seq'] is not None};proposals={}
        for mode,table in maps.items():
            reverse={col:pos for pos,col in table['minor_'+identifier].items() if col is not None}
            proposals[mode]=[lookup.get(reverse.get(table['local_major'].get(p))) for p in positions]
        agree=proposals['add']==proposals['addfragments']
        status='msa_consensus_unique' if agree and None not in proposals['add'] else ('msa_gap_or_missing_coordinates' if agree else 'msa_modes_disagree')
        result.append({'motif':mid,'identifier':identifier,'target':target['target'],'status':status,'indices':proposals['add'] if status=='msa_consensus_unique' else None,
                       'proposals':proposals,'source_positions':positions,'source':'two frozen MAFFT modes added to later UET MSA; independent of motif search'})
    print('MSA audit complete',mid,flush=True);return result

def main():
    OUT.mkdir(exist_ok=True)
    version=subprocess.run(['wsl','-d',DISTRO,'--','mafft','--version'],capture_output=True,text=True,check=True).stderr.strip()
    features=json.loads((ROOT/'pipeline_v3/evaluation_features.json').read_text());motifs=json.loads((ROOT/'proposal_audit_20261105/original_pilot/author_motifs.json').read_text())
    with ThreadPoolExecutor(3) as pool:rows=[r for rs in pool.map(run_family,[(m,features,version) for m in motifs]) for r in rs]
    baseline=json.loads((ROOT/'proposal_audit_20261105/original_pilot/truth.json').read_text());truth={}
    for row in rows:
        old=baseline[row['motif']+'|'+row['identifier']];row['pairwise_status']=old['status'];row['pairwise_indices']=old['indices']
        row['agrees_with_pairwise']=row['status']=='msa_consensus_unique' and old['status']=='unique' and row['indices']==old['indices']
        row['rescues_pairwise_unknown']=row['status']=='msa_consensus_unique' and old['status']!='unique'
        truth[row['motif']+'|'+row['identifier']]=row
    (OUT/'msa_truth.json').write_text(json.dumps(truth,indent=2))
    from collections import Counter
    summary={'mafft_version':version,'pairs':len(rows),'states':dict(Counter(r['status'] for r in rows)),
        'agrees_with_pairwise':sum(r['agrees_with_pairwise'] for r in rows),'rescues_pairwise_unknown':sum(r['rescues_pairwise_unknown'] for r in rows),
        'differs_from_unique_pairwise':[r['motif']+'|'+r['identifier'] for r in rows if r['status']=='msa_consensus_unique' and r['pairwise_status']=='unique' and not r['agrees_with_pairwise']],
        'scope':'independent MSA consensus operational truth; disagreement with pairwise shown, never chosen by geometry; not original historical ground truth'}
    (OUT/'msa_summary.json').write_text(json.dumps(summary,indent=2));print(summary,flush=True)

if __name__=='__main__':main()
