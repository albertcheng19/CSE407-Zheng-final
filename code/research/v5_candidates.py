"""Acquire independent metadata/numbering and predefine functional adjudication."""
import json,hashlib,ssl,certifi,urllib.request,time,gzip,re
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
from collections import Counter
import gemmi
from v5_features import OUT
from run_pilot import ROOT

FOLDER=OUT/'validation';FOLDER.mkdir(exist_ok=True);CTX=ssl.create_default_context(cafile=certifi.where())

def fetch(url,path):
    path.parent.mkdir(exist_ok=True,parents=True)
    if not path.exists():
        for attempt in range(3):
            try:
                with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'CourseProject-reproducibility/1.0'}),context=CTX,timeout=30) as response:raw=response.read()
                if path.suffix=='.json':json.loads(raw)
                elif path.suffix=='.gz':gzip.decompress(raw)
                temp=path.with_suffix(path.suffix+'.tmp');temp.write_bytes(raw);temp.replace(path);break
            except Exception:
                if attempt==2:raise
                time.sleep(1+attempt)
    raw=path.read_bytes();return {'url':url,'path':str(path),'sha256':hashlib.sha256(raw).hexdigest(),'bytes':len(raw)}

def acquire(pid):
    sources=[]
    try:
        ep=FOLDER/'metadata'/(pid+'_entry.json');sources.append(fetch('https://data.rcsb.org/rest/v1/core/entry/'+pid,ep));entry=json.loads(ep.read_bytes());entities=[]
        for eid in entry['rcsb_entry_container_identifiers'].get('polymer_entity_ids',[]):
            p=FOLDER/'metadata'/(pid+'_'+eid+'.json');sources.append(fetch(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{pid}/{eid}',p));entities.append(json.loads(p.read_bytes()))
        cif=FOLDER/'coordinates'/(pid+'.cif.gz');sources.append(fetch(f'https://files.rcsb.org/download/{pid}.cif.gz',cif))
        return {'entry':pid,'entities':entities,'entry_metadata':entry,'sources':sources}
    except Exception as e:return {'entry':pid,'error':str(e),'sources':sources}

# These are function/family descriptions, fixed before inspecting structural
# scores. Kinase superfamily homologs are not all CDK2; broad matches are graded.
TERMS={
 '16pk':[['phosphoglycerate','kinase']], '1bqk':[['pseudoazurin'],['amicyanin'],['plastocyanin'],['azurin'],['auracyanin'],['cupredoxin']],
 '1amk':[['triose','isomerase']], '1aky':[['adenylate','kinase'],['adenosine','monophosphate','kinase']],
 '1a6m':[['myoglobin']], '1a3k':[['galectin']], '1finA':[['cyclin','dependent','kinase']],
 '1ukrA':[['xylanase']], '3lzt':[['lysozyme']], '7a3hA':[['endoglucanase'],['cellulase']],
 '1juk':[['indole','glycerol','phosphate','synthase']], '1f8eA':[['neuraminidase'],['sialidase']]}
EXPECTED={'16pk':'2.7.2.3','1amk':'5.3.1.1','1aky':'2.7.4.3','1ukrA':'3.2.1.8','3lzt':'3.2.1.17','7a3hA':'3.2.1.4','1juk':'4.1.1.48','1f8eA':'3.2.1.18'}

def compatible_sequence(candidate,entity,block):
    norm=lambda s:''.join(a if a in 'ACDEFGHIKLMNPQRSTVWY' else 'X' for a in ''.join(s.split()))
    api=norm(entity.get('entity_poly',{}).get('pdbx_seq_one_letter_code_can',''));candidate=norm(candidate)
    if api==candidate:return True,{'method':'exact_canonical_sequence'}
    if len(api)!=len(candidate):return False,{'method':'length_mismatch'}
    eid=str(entity['rcsb_polymer_entity_container_identifiers']['entity_id']);native=None
    for row in block.find(['_entity_poly.entity_id','_entity_poly.pdbx_seq_one_letter_code_can']):
        if row[0]==eid:native=norm(gemmi.cif.as_string(row[1]))
    if native!=api:return False,{'method':'API_native_canonical_disagreement'}
    monomers={int(row[1]):row[2] for row in block.find(['_entity_poly_seq.entity_id','_entity_poly_seq.num','_entity_poly_seq.mon_id']) if row[0]==eid}
    standard=set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split());differences=[]
    for i,(a,b) in enumerate(zip(candidate,api),1):
        if a==b:continue
        mon=monomers.get(i);raw=gemmi.find_tabulated_residue(mon).one_letter_code.upper() if mon else None
        label=(raw if raw in 'ACDEFGHIKLMNPQRSTVWY' else 'X') if raw is not None else None
        if not mon or mon in standard or label!=a:return False,{'method':'unexplained_sequence_difference','position':i}
        differences.append({'position':i,'monomer':mon,'coordinate_parser_code':a,'native_and_API_canonical_code':b})
    return True,{'method':'native_modified_monomer_encoding_verified','differences':differences}

def classify(mid,entity):
    p=entity.get('rcsb_polymer_entity',{});text=re.sub('[^a-z0-9]+',' ',p.get('pdbx_description','').lower())
    ecs=p.get('pdbx_ec',[]);ecs=[ecs] if isinstance(ecs,str) else ecs
    ecs=[v for item in ecs for v in re.split(r'[,;\s]+',item) if v]
    names=any(all(token in text for token in terms) for terms in TERMS[mid]);wanted=EXPECTED.get(mid)
    # Distinguish a shared fold from documented altered biological activity.
    if mid in ('1juk','1ukrA') and any(t in text for t in ('retro aldolase','retroaldolase','kemp eliminase')):return 'function_conflict',text,ecs
    if mid=='3lzt' and 'lactalbumin' in text:return 'function_conflict',text,ecs
    if mid=='1a6m' and 'cytoglobin' in text:return 'broader_family_supported',text,ecs
    if mid=='1a3k' and all(t in text for t in ('lectin','galactose','binding','soluble')):return 'broader_family_supported',text,ecs
    if mid=='1bqk' and 'blue copper protein' in text:return 'broader_family_supported',text,ecs
    if mid=='1finA':
        cdk=bool(re.search(r'\bcdk\d*\b|\bcdc2\b|cell division control protein',text)) or all(t in text for t in ('cyclin','dependent','kinase'))
        if cdk:return ('function_supported_name' if re.search(r'kinase\s*2\b|\bcdk2\b',text) else 'broader_family_supported'),text,ecs
        explicit_other=any(t in text for t in ('calmodulin','camp dependent','lammer','concanavalin')) or bool(re.search(r'serine threonine (?:protein )?kinase\s+(?:4\b|sik3\b)',text))
        if 'kinase' in text and explicit_other:return 'function_conflict',text,ecs
        if ('kinase' in text and any(t in text for t in ('mitogen','mapk','erk','src','tyrosine','casein','aurora','glycogen','serine threonine kinase'))) or (ecs and any(ec.startswith('2.7.11.') and ec!='2.7.11.22' for ec in ecs)):
            return 'function_conflict',text,ecs
    exact=wanted is not None and wanted in ecs
    contradiction=bool(wanted and ecs and any(len(ec.split('.'))==4 and ec!=wanted for ec in ecs) and not exact)
    if contradiction:return 'function_conflict',text,ecs
    if exact:return 'function_supported_EC',text,ecs
    if names:
        if mid=='1finA' and not re.search(r'kinase\s*2\b|cdk2\b',text):return 'broader_family_supported',text,ecs
        if mid=='1a3k' and not re.search(r'galectin\s*3\b',text):return 'broader_family_supported',text,ecs
        return 'function_supported_name',text,ecs
    return 'sequence_homolog_function_unresolved',text,ecs

def linked_uniprot_review(mid,entity,pid,chain,status,entry_metadata):
    """Conservative independent annotation review, only for unspecified entities.

    Never override an explicit RCSB engineered/function conflict. Promoted
    positives remain broad-family sensitivity units, outside the strict cohort.
    """
    if status!='sequence_homolog_function_unresolved':return status,None
    for uid in entity.get('rcsb_polymer_entity_container_identifiers',{}).get('uniprot_ids',[]):
        path=FOLDER/'uniprot'/(uid+'.json')
        try:source=fetch('https://rest.uniprot.org/uniprotkb/'+uid+'.json',path);data=json.loads(path.read_bytes())
        except Exception:continue
        linked=[]
        for x in data.get('uniProtKBCrossReferences',[]):
            if x['database']!='PDB' or x['id'].upper()!=pid:continue
            for prop in x.get('properties',[]):
                if prop['key']=='Chains' and any(chain in segment.split('=')[0].strip().split('/') for segment in prop['value'].split(',')):linked.append(prop['value'])
        if not linked:continue
        desc=data.get('proteinDescription',{});names=[];ecs=[]
        for name in ([desc['recommendedName']] if 'recommendedName' in desc else [])+desc.get('alternativeNames',[])+desc.get('submissionNames',[]):
            names.append(name.get('fullName',{}).get('value',''));ecs.extend(v['value'] for v in name.get('ecNumbers',[]))
        fake={'rcsb_polymer_entity':{'pdbx_description':' '.join(names),'pdbx_ec':ecs}};reviewed='reviewed (Swiss-Prot)' in data.get('entryType','');derived,_,_=classify(mid,fake)
        if derived in ('function_supported_EC','function_supported_name','broader_family_supported'):
            return 'broader_family_supported',{'method':'linked_UniProt_family_support','previous_status':status,'source':source,'reviewed':reviewed,'protein_names':names,'EC':ecs,'PDB_chain_mapping':linked,'strict_function_positive':False}
        if derived=='function_conflict' and reviewed:
            return derived,{'method':'linked_reviewed_UniProt_function_conflict','previous_status':status,'source':source,'reviewed':True,'protein_names':names,'EC':ecs,'PDB_chain_mapping':linked}
    # An entry title is usable only when it refers to a single protein entity;
    # this supports the broad family, without inventing an exact EC assignment.
    title=entry_metadata.get('struct',{}).get('title','');single=entry_metadata.get('rcsb_entry_info',{}).get('polymer_entity_count_protein')==1
    if single and mid=='7a3hA' and re.search(r'\bcellulase\b',title,re.I):
        return 'broader_family_supported',{'method':'single_protein_RCSB_entry_title','previous_status':status,'title':title,'strict_function_positive':False,'url':'https://www.rcsb.org/structure/'+pid}
    return status,None

def main():
    candidates=json.loads((ROOT/'pipeline_v4/extended/candidates.json').read_text());entries=sorted({c['entry'].upper() for r in candidates for c in r['eligible_chains']});results=[]
    with ThreadPoolExecutor(5) as pool:
        futures={pool.submit(acquire,pid):pid for pid in entries}
        for i,future in enumerate(as_completed(futures),1):
            r=future.result();results.append(r)
            if i%25==0:print('Candidate metadata',i,'/',len(entries),flush=True)
    (FOLDER/'acquisition.json').write_text(json.dumps(results,indent=2));by={r['entry']:r for r in results};rows=[]
    for candidate in candidates:
        chain_rows=[]
        for c in candidate['eligible_chains']:
            result=by[c['entry'].upper()]
            if 'error' in result:chain_rows.append({**c,'validation':'metadata_error','error':result['error']});continue
            entities=[e for e in result['entities'] if c['chain'] in e.get('rcsb_polymer_entity_container_identifiers',{}).get('auth_asym_ids',[])]
            block=gemmi.cif.read_file(str(FOLDER/'coordinates'/(c['entry'].upper()+'.cif.gz')))[0]
            compatible=[(e,compatible_sequence(candidate['sequence'],e,block)) for e in entities];entities=[e for e,(ok,proof) in compatible if ok]
            if len(entities)!=1:chain_rows.append({**c,'validation':'entity_sequence_mismatch','entities':len(entities)});continue
            entity=entities[0];status,name,ecs=classify(candidate['motif'],entity);ids=entity['rcsb_polymer_entity_container_identifiers']
            status,review=linked_uniprot_review(candidate['motif'],entity,c['entry'].upper(),c['chain'],status,result['entry_metadata'])
            proof=next(proof for e,(ok,proof) in compatible if ok and e is entity)
            chain_rows.append({**c,'validation':status,'description':name,'EC':ecs,'entity_id':ids['entity_id'],'uniprot_ids':ids.get('uniprot_ids',[]),'sequence_mapping_evidence':proof,
                'initial_release_date':result['entry_metadata'].get('rcsb_accession_info',{}).get('initial_release_date'),'annotation_review':review})
        priority={'function_supported_EC':0,'function_supported_name':1,'broader_family_supported':2,'sequence_homolog_function_unresolved':3,'function_conflict':4,'entity_sequence_mismatch':5,'metadata_error':6}
        status=min((c['validation'] for c in chain_rows),key=lambda s:priority[s])
        rows.append({**candidate,'candidate_status':status,'chain_validation':chain_rows})
    (FOLDER/'candidate_validation.json').write_text(json.dumps(rows,indent=2))
    report={'candidates':len(rows),'entries':len(entries),'candidate_status_counts':dict(Counter(r['candidate_status'] for r in rows)),
        'chain_status_counts':dict(Counter(c['validation'] for r in rows for c in r['chain_validation'])),'acquisition_errors':{r['entry']:r['error'] for r in results if 'error' in r},
        'rules':{'EC':EXPECTED,'description_terms':TERMS},'scope':'annotation-supported status not geometry; broad family and conflicting function excluded from strict functional-positive cohort but retained in homolog cohort'}
    (FOLDER/'metadata_validation_summary.json').write_text(json.dumps(report,indent=2));print(report,flush=True)

if __name__=='__main__':main()
