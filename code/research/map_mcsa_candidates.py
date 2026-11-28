"""Map independent curated UniProt sites onto our major coordinate structures.

No ranks, alternate labels or performance-based selection are invented here.
"""
import json,csv
import gemmi
from run_pilot import ROOT,DATA
from ma_baseline import read_ca


def main():
    p=ROOT/'additional_sources'
    coverage=json.loads((p/'mcsa/major_direct_coverage.json').read_text())
    metadata={m['motif']:m for m in json.loads((p/'major_metadata_manifest.json').read_text())}
    result=[]
    for item in coverage:
        mid=item['motif'];md=metadata[mid];pid=mid[:4].upper();chain=md['chain']
        ca=read_ca(DATA/(mid[:4]+'.cif.gz'),chain)
        block=gemmi.cif.read(str(DATA/(mid[:4]+'.cif.gz'))).sole_block()
        scheme=block.find('_pdbx_poly_seq_scheme.',['entity_id','seq_id','mon_id','pdb_seq_num','auth_seq_num','pdb_strand_id','pdb_ins_code'])
        candidates=[]
        for hit in item['exact_UniProt_annotations']:
            annotation=hit['sequence_annotation'];positions=set()
            for ent in md.get('entities',[]):
                if annotation['uniprot_id'] not in ent['uniprot_ids']:continue
                entity=json.loads((p/'major_metadata'/(pid+'_'+ent['entity_id']+'.json')).read_text())
                for alignment in entity.get('rcsb_polymer_entity_align',[]):
                    if alignment.get('reference_database_accession')!=annotation['uniprot_id']:continue
                    for region in alignment.get('aligned_regions',[]):
                        offset=annotation['resid']-region['ref_beg_seq_id']
                        if 0<=offset<region['length']:positions.add((ent['entity_id'],region['entity_beg_seq_id']+offset))
            possible=[]
            for row in scheme:
                if (row[0],int(row[1])) not in positions or chain not in row[5].split(','):continue
                ins=row[6] if row[6] not in ('.','?') else ''
                for value in {row[3],row[4]}:
                    try:num=int(value)
                    except ValueError:continue
                    for res in ca:
                        if res['number']==num and res['icode']==ins and res['name']==annotation['code'].upper():
                            if res not in possible:possible.append(res)
            candidates.append({'mcsa_id':hit['mcsa_id'],'uniprot':annotation['uniprot_id'],
                               'uniprot_residue':annotation['resid'],'expected_code':annotation['code'],
                               'status':'verified_unique_mapping' if len(possible)==1 else ('ambiguous' if possible else 'unmapped_or_missing'),
                               'coordinate_residues':possible,'annotation':hit['annotation'],
                               'reference_PDB_residues':hit['reference_PDB_residues']})
        result.append({'motif':mid,'candidate_sites':candidates,'ET_ranks_available':False,'allowed_alternate_labels_available':False})
        print(mid,len(candidates),'annotations,',sum(c['status']=='verified_unique_mapping' for c in candidates),'uniquely mapped')
    (p/'mcsa/mapped_major_candidates.json').write_text(json.dumps(result,indent=2))
    with (p/'mcsa/mapped_major_candidates.tsv').open('w',newline='') as f:
        writer=csv.writer(f,delimiter='\t');writer.writerow(['major','mcsa_id','uniprot','uniprot_position','author_chain','author_residue','amino_acid','status'])
        for m in result:
            for r in m['candidate_sites']:
                residues=r['coordinate_residues'] or [{}]
                for c in residues:writer.writerow([m['motif'],r['mcsa_id'],r['uniprot'],r['uniprot_residue'],c.get('chain',''),c.get('number',''),c.get('name',''),r['status']])


if __name__=='__main__':main()
