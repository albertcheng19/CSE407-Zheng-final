"""Acquire independent functional annotations and canonical sequence metadata."""
import json,ssl,certifi,urllib.request,hashlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from run_pilot import ROOT

OUT=ROOT/'additional_sources'
CTX=ssl.create_default_context(cafile=certifi.where())


def fetch(url,path):
    if not path.exists():
        with urllib.request.urlopen(url,context=CTX,timeout=35) as r:raw=r.read()
        path.parent.mkdir(parents=True,exist_ok=True);path.write_bytes(raw)
    raw=path.read_bytes()
    return {'url':url,'path':str(path),'sha256':hashlib.sha256(raw).hexdigest(),'bytes':len(raw)}


def acquire(motif):
    mid=motif['id'];pid=mid[:4].upper();chain=motif['chain'];sources=[]
    try:
        sources.append(fetch(f'https://www.rcsb.org/fasta/entry/{pid}/download',OUT/'major_sequences'/(pid+'.fasta')))
        entry_path=OUT/'major_metadata'/(pid+'_entry.json')
        sources.append(fetch(f'https://data.rcsb.org/rest/v1/core/entry/{pid}',entry_path))
        entry=json.loads(entry_path.read_bytes());entities=[]
        for eid in entry['rcsb_entry_container_identifiers']['polymer_entity_ids']:
            path=OUT/'major_metadata'/(pid+'_'+eid+'.json')
            sources.append(fetch(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{pid}/{eid}',path))
            data=json.loads(path.read_bytes());ids=data['rcsb_polymer_entity_container_identifiers']
            if chain in ids.get('auth_asym_ids',[]):
                entities.append({'entity_id':eid,'author_chains':ids['auth_asym_ids'],
                                 'name':data.get('rcsb_polymer_entity',{}).get('pdbx_description'),
                                 'uniprot_ids':ids.get('uniprot_ids',[]),
                                 'sequence':data.get('entity_poly',{}).get('pdbx_seq_one_letter_code_can'),
                                 'ec':data.get('rcsb_polymer_entity',{}).get('pdbx_ec',[])})
        return {'motif':mid,'entry':pid,'chain':chain,'entities':entities,'sources':sources}
    except Exception as e:return {'motif':mid,'entry':pid,'chain':chain,'error':str(e),'sources':sources}


def main():
    motifs=json.loads((ROOT/'study/motifs.json').read_text())
    with ThreadPoolExecutor(4) as pool:metadata=list(pool.map(acquire,motifs))
    (OUT/'major_metadata_manifest.json').write_text(json.dumps(metadata,indent=2))
    residues=json.loads((OUT/'mcsa/residues_initial.json').read_bytes())
    report=[]
    for m,md in zip(motifs,metadata):
        hits=[]
        uniprot_ids={u for e in md.get('entities',[]) for u in e.get('uniprot_ids',[])}
        uniprot_hits=[]
        for residue in residues:
            for chain in residue.get('residue_chains',[]):
                if chain.get('pdb_id','').lower()==m['id'][:4].lower():
                    hits.append({'mcsa_id':residue['mcsa_id'],'chain':chain,'annotation':residue.get('main_annotation'),
                                 'roles_summary':residue.get('roles_summary')})
            for sequence in residue.get('residue_sequences',[]):
                if sequence.get('uniprot_id') in uniprot_ids:
                    uniprot_hits.append({'mcsa_id':residue['mcsa_id'],'sequence_annotation':sequence,
                                         'reference_PDB_residues':residue.get('residue_chains',[]),
                                         'annotation':residue.get('main_annotation'),'roles_summary':residue.get('roles_summary')})
        report.append({'motif':m['id'],'direct_PDB_annotations':hits,
                       'exact_UniProt_annotations':uniprot_hits,
                       'same_author_chain_hits':sum(h['chain'].get('chain_name')==m['chain'] for h in hits),
                       'caution':'M-CSA may number biological assembly chains; verify auth IDs; absence is not absence of functional residues'})
    (OUT/'mcsa/major_direct_coverage.json').write_text(json.dumps(report,indent=2))
    for r,md in zip(report,metadata):
        print(r['motif'],'direct M-CSA:',len(r['direct_PDB_annotations']),'exact UniProt M-CSA:',len(r['exact_UniProt_annotations']),'protein:',[e['name'] for e in md.get('entities',[])],md.get('error',''))


if __name__=='__main__':main()
