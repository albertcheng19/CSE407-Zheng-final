"""Use independent same-UniProt residue mapping to audit alignment truth."""
import json,shutil
from concurrent.futures import ThreadPoolExecutor
from v3_features import OUT,digest
from run_pilot import ROOT,DATA
from fetch_reproduction_resources import fetch


def metadata(feature):
    pid=feature['entry'].upper();folder=OUT/'sifts_metadata';folder.mkdir(exist_ok=True)
    def get(name,url):
        path=folder/name;old=ROOT/'additional_sources/major_metadata'/name
        if not path.exists() and old.exists():shutil.copy2(old,path)
        info=fetch(url,path);return json.loads(path.read_bytes()),info
    try:
        entry,info=get(pid+'_entry.json',f'https://data.rcsb.org/rest/v1/core/entry/{pid}');sources=[info];entities=[]
        for eid in entry['rcsb_entry_container_identifiers']['polymer_entity_ids']:
            data,info=get(pid+'_'+eid+'.json',f'https://data.rcsb.org/rest/v1/core/polymer_entity/{pid}/{eid}');sources.append(info)
            if feature['chain'] not in data['rcsb_polymer_entity_container_identifiers'].get('auth_asym_ids',[]):continue
            canonical=''.join(data.get('entity_poly',{}).get('pdbx_seq_one_letter_code_can','').split())
            normalize=lambda s:''.join(x if x in 'ACDEFGHIKLMNPQRSTVWY' else 'X' for x in s)
            if normalize(canonical)!=normalize(feature['canonical']):continue
            entities.append(data)
        return feature['target'],entities,sources,None
    except Exception as e:return feature['target'],[],[],str(e)


def main():
    features=json.loads((OUT/'evaluation_features.json').read_text());models=json.loads((OUT/'models.json').read_text())
    truth=json.loads((OUT/'truth.json').read_text());families=json.loads((DATA/'families.json').read_text())
    selected=set(m['source'] for m in models)
    for t in truth.values():selected.add(t['target'])
    with ThreadPoolExecutor(6) as pool:downloads=list(pool.map(metadata,[features[t] for t in sorted(selected)]))
    by_target={t:entities for t,entities,sources,error in downloads};audit=[]
    def references(target,index):
        refs=set()
        for entity in by_target.get(target,[]):
            for aln in entity.get('rcsb_polymer_entity_align',[]):
                if aln.get('reference_database_name')!='UniProt':continue
                for region in aln['aligned_regions']:
                    off=index+1-region['entity_beg_seq_id']
                    if 0<=off<region['length']:refs.add((aln['reference_database_accession'],region['ref_beg_seq_id']+off))
        return refs
    for m in models:
        if m['config'] not in ('legacy_CA','hybrid_CA'):continue
        src=features[m['source']]
        for fam in families:
            for identifier in fam['minors']:
                key=digest([m['motif'],identifier,m['site_version']]);old=truth[key];target=features[old['target']]
                positions=[]
                for index in m['unpermuted_indices']:
                    pos=src['residues'][index]['label_seq']
                    if pos is None:positions.append(set());continue
                    source_refs=references(src['target'],pos-1)
                    matches={i for i,r in enumerate(target['residues']) if r['label_seq'] is not None and references(target['target'],r['label_seq']-1)&source_refs}
                    positions.append(matches)
                if positions and all(len(p)==1 for p in positions):
                    new=[next(iter(p)) for p in positions]
                    conflict=old['status']=='unique' and old['indices']!=new
                    audit.append({'motif':m['motif'],'target':identifier,'site_version':m['site_version'],'old_status':old['status'],
                                  'old_indices':old['indices'],'sifts_indices':new,'conflict':conflict})
                    if conflict:truth[key]={**old,'status':'ambiguous_mapping_conflict','sifts_indices':new}
                    else:truth[key]={**old,'status':'unique','indices':new,'mapping_source':'same-UniProt RCSB/SIFTS, canonical sequence equality verified'}
    backup=OUT/'truth_alignment_only.json'
    if not any('mapping_source' in t for t in json.loads((OUT/'truth.json').read_text()).values()):backup.write_text((OUT/'truth.json').read_text())
    (OUT/'truth.json').write_text(json.dumps(truth,indent=2));(OUT/'sifts_audit.json').write_text(json.dumps({'mapping_audits':audit,
        'metadata_errors':{t:e for t,entities,sources,e in downloads if e},'sources':[s for t,entities,sources,e in downloads for s in sources]},indent=2))
    print('SIFTS validated',len(audit),'pair/site-version mappings; rescued',sum(r['old_status']!='unique' and not r['conflict'] for r in audit),
          'conflicts',sum(r['conflict'] for r in audit),flush=True)


if __name__=='__main__':main()
