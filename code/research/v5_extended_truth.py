"""All 224 candidates: native numbering, two independent family-MSA projections."""
import json,hashlib,sqlite3,subprocess,io,re
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
import numpy as np,gemmi
from Bio import AlignIO
from v5_features import OUT
from v4_truth import read_map,linux,DISTRO,SOURCES
from run_pilot import ROOT
from v3_features import digest

def native_maps(rows):
    db=sqlite3.connect(ROOT/'pipeline_v3/features.sqlite');targets={c['target']:c for r in rows for c in r['eligible_chains']};maps={};structures={}
    for target,info in targets.items():
        c=json.loads(db.execute('SELECT payload FROM chains WHERE target=?',(target,)).fetchone()[0]);pid=c['entry'].upper()
        if pid not in structures:
            path=OUT/'validation/coordinates'/(pid+'.cif.gz');s=gemmi.read_structure(str(path));s.setup_entities();structures[pid]=s
        s=structures[pid];chains=[ch for ch in s[c['model']-1] if ch.name==c['chain']] if c['model']<=len(s) else []
        index={};canonical=None
        for ch in chains:
            poly=ch.get_polymer();entity=s.get_entity_of(poly) if len(poly) else None
            if entity and entity.full_sequence:canonical=''.join(gemmi.find_tabulated_residue(x).one_letter_code.upper() for x in entity.full_sequence)
            for r in ch:
                if r.label_seq is not None:index.setdefault((r.seqid.num,r.seqid.icode.strip(),gemmi.find_tabulated_residue(r.name).one_letter_code.upper()),set()).add(r.label_seq)
        norm=lambda seq:''.join(a if a in 'ACDEFGHIKLMNPQRSTVWY' else 'X' for a in seq)
        same=canonical is not None and norm(canonical)==norm(c['canonical'])
        positions=[next(iter(index[k])) if same and len(index.get(k,set()))==1 else None for r in c['residues'] for k in [(r['number'],r['icode'],r['label'])]]
        maps[target]={'entry':c['entry'],'chain':c['chain'],'model':c['model'],'canonical_match':same,'canonical':c['canonical'],
            'canonical_positions':positions,'coordinate_labels':''.join(r['label'] for r in c['residues']),'available_positions':sum(p is not None for p in positions),'coordinate_residues':len(positions)}
    (OUT/'validation/coordinate_maps.json').write_text(json.dumps(maps));return maps

def run_family(job):
    mid,candidates,source,version=job;folder=OUT/'validation/msa'/mid;folder.mkdir(parents=True,exist_ok=True)
    msf=next(SOURCES.glob(mid[:4]+'_*.msf'));aln=AlignIO.read(io.StringIO(msf.read_text().replace('Type: A','Type: P')),'msf')
    ref=folder/'reference.fasta';ref.write_text(''.join('>'+r.id+'\n'+str(r.seq).upper()+'\n' for r in aln))
    normalize=lambda s:''.join(a if a in 'ACDEFGHIKLMNPQRSTVWY' else 'X' for a in s)
    fasta='>local_major\n'+normalize(source['canonical'])+'\n'+''.join('>'+r['sequence_id']+'\n'+normalize(r['sequence'])+'\n' for r in candidates)
    key=digest([hashlib.sha256(msf.read_bytes()).hexdigest(),fasta,version,'candidate-224-two-modes-frozen-v1']);manifest=folder/'manifest.json';prev=json.loads(manifest.read_text()) if manifest.exists() else {};maps={}
    products=[]
    for mode in ('add','addfragments'):
        added=folder/(mode+'.fasta');added.write_text(fasta);mapfile=Path(str(added)+'.map');output=folder/(mode+'_alignment.fasta');products.extend([mapfile,output])
        if not (prev.get('key')==key and all(p.exists() and hashlib.sha256(p.read_bytes()).hexdigest()==prev.get('outputs',{}).get(p.name) for p in (mapfile,output))):
            args=['wsl','-d',DISTRO,'--','mafft','--thread','2','--auto','--'+mode,linux(added),'--mapout','--keeplength',linux(ref)]
            with output.open('wb') as out,(folder/(mode+'.stderr')).open('wb') as err:r=subprocess.run(args,stdout=out,stderr=err,timeout=900)
            if r.returncode:raise RuntimeError(f'MAFFT candidate mapping failed {mid}/{mode}')
        maps[mode]=read_map(mapfile)
    manifest.write_text(json.dumps({'key':key,'version':version,'outputs':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in products}},indent=2));print('Extended MSA',mid,len(candidates),flush=True)
    return mid,maps

def main():
    rows=json.loads((OUT/'validation/candidate_validation.json').read_text());coord=native_maps(rows);models=json.loads((ROOT/'pipeline_v4/models.json').read_text());features=json.loads((ROOT/'pipeline_v4/evaluation_features.json').read_text())
    version=subprocess.run(['wsl','-d',DISTRO,'--','mafft','--version'],capture_output=True,text=True,check=True).stderr.strip();families=sorted({r['motif'] for r in rows})
    jobs=[(mid,[r for r in rows if r['motif']==mid],features[next(m['source'] for m in models if m['motif']==mid)],version) for mid in families]
    with ThreadPoolExecutor(3) as pool:family_maps=dict(pool.map(run_family,jobs))
    results=[]
    for candidate in rows:
        mid=candidate['motif'];m=next(m for m in models if m['motif']==mid and m['representation']=='ca');source=features[m['source']];pp=[source['residues'][i]['label_seq'] for i in m['source_indices']];maps=family_maps[mid];proposals={}
        for mode,table in maps.items():
            reverse={col:pos for pos,col in table[candidate['sequence_id']].items() if col is not None};proposals[mode]=[reverse.get(table['local_major'].get(p)) for p in pp]
        agree=proposals['add']==proposals['addfragments'];seq_status='unique' if agree and None not in proposals['add'] else ('sequence_gap' if agree else 'msa_disagreement');chain_results=[]
        for c in candidate['chain_validation']:
            cm=coord[c['target']];lookup={p:i for i,p in enumerate(cm['canonical_positions']) if p is not None};ix=[lookup.get(p) for p in proposals['add']]
            status='unique' if seq_status=='unique' and None not in ix else ('coordinate_unavailable' if seq_status=='unique' else seq_status)
            chain_results.append({**c,'truth_status':status,'indices':ix if status=='unique' else None,'native_sequence_matches':cm['canonical_match']})
        # Representative is chosen by annotation support and metadata only;
        # the numerical search results are not consulted.
        priority={'function_supported_EC':0,'function_supported_name':1,'broader_family_supported':2,'sequence_homolog_function_unresolved':3,'function_conflict':4,'entity_sequence_mismatch':5,'metadata_error':6}
        representative=min(chain_results,key=lambda c:(priority[c['validation']],c['model']!=1,c['entry'].upper(),c['chain'],c['model']))
        results.append({'motif':mid,'sequence_id':candidate['sequence_id'],'candidate_status':candidate['candidate_status'],'sequence_truth_status':seq_status,
            'canonical_proposals':proposals,'identity':candidate['identity'],'sequence':candidate['sequence'],'representative':representative['target'],'chains':chain_results})
    (OUT/'validation/extended_truth.json').write_text(json.dumps(results,indent=2));summary={'candidates':len(results),'chain_models':sum(len(r['chains']) for r in results),
        'sequence_truth_states':dict(Counter(r['sequence_truth_status'] for r in results)),'chain_truth_states':dict(Counter(c['truth_status'] for r in results for c in r['chains'])),
        'canonical_mapping_match_chains':sum(c['native_sequence_matches'] for r in results for c in r['chains']),'MAFFT':version,
        'truth_policy':'two fixed family-MSA additions must agree; native CIF canonical index linked to frozen coordinate author residue identity; no structural-search fit used',
        'representative_policy':'annotation quality, model1 first, entry ID and author chain; fixed before viewing search scores'}
    (OUT/'validation/truth_summary.json').write_text(json.dumps(summary,indent=2));print(summary,flush=True)

if __name__=='__main__':main()
