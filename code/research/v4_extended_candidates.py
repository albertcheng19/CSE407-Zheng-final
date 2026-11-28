"""Inventory all-chain sequence homolog candidates; not yet a validated test set."""
import json,hashlib,sqlite3,subprocess,time
from pathlib import Path
from collections import defaultdict,Counter
from v4_features import OUT
from v4_truth import linux,DISTRO
from original_motif_recheck import get
from run_pilot import ROOT,DATA
from v3_features import digest

def norm(seq):return ''.join(a if a in 'ACDEFGHIKLMNPQRSTVWY' else 'X' for a in seq)

def inventory_valid(manifest,fasta,records,dataset):
    return (manifest.get('dataset')==dataset and fasta.exists() and records.exists()
        and manifest.get('fasta_sha256')==hashlib.sha256(fasta.read_bytes()).hexdigest()
        and manifest.get('records_sha256')==hashlib.sha256(records.read_bytes()).hexdigest())

def main():
    folder=OUT/'extended';folder.mkdir(exist_ok=True);db=sqlite3.connect(ROOT/'pipeline_v3/features.sqlite')
    sequence_manifest=folder/'sequence_manifest.json';fasta=folder/'reference.fasta'
    metadata=db.execute("SELECT target,entry,feature_hash FROM chains WHERE stratum!='evaluation' ORDER BY target").fetchall()
    dataset=digest(metadata);inventory={};empty=0
    if sequence_manifest.exists() and inventory_valid(json.loads(sequence_manifest.read_text()),fasta,folder/'sequence_records.json',dataset):
        inventory=json.loads((folder/'sequence_records.json').read_text());print('All-chain sequence inventory cache hit',flush=True)
    else:
        for target,entry,payload in db.execute("SELECT target,entry,payload FROM chains WHERE stratum!='evaluation' ORDER BY target"):
            c=json.loads(payload);sequence=norm(c['canonical'])
            if not sequence:empty+=1;continue
            sid='s'+hashlib.sha256(sequence.encode()).hexdigest()
            if sid not in inventory:inventory[sid]={'sequence':sequence,'chains':[]}
            assert inventory[sid]['sequence']==sequence
            inventory[sid]['chains'].append({'target':target,'entry':entry,'chain':c['chain'],'model':c['model'],'stratum':c['stratum']})
        fasta.write_text(''.join('>'+sid+'\n'+r['sequence']+'\n' for sid,r in inventory.items()))
        (folder/'sequence_records.json').write_text(json.dumps(inventory))
        sequence_manifest.write_text(json.dumps({'dataset':dataset,'chain_models':len(metadata),'unique_sequences':len(inventory),'empty_sequences':empty,'fasta_sha256':hashlib.sha256(fasta.read_bytes()).hexdigest(),'records_sha256':hashlib.sha256((folder/'sequence_records.json').read_bytes()).hexdigest()},indent=2))
    print('Sequence reference',len(metadata),'chain/model records;',len(inventory),'unique sequences',flush=True)
    features=json.loads((OUT/'evaluation_features.json').read_text());families=json.loads((DATA/'families.json').read_text());query=[]
    for f in families:
        query.append(('major_'+f['major'],get(features,f['major'])['canonical']))
        query.extend(('held_'+identifier,get(features,identifier)['canonical']) for identifier in f['minors'])
    queries=folder/'queries.fasta';queries.write_text(''.join('>'+name+'\n'+norm(seq)+'\n' for name,seq in query))
    version=subprocess.run(['wsl','-d',DISTRO,'--','mmseqs','version'],capture_output=True,text=True,check=True).stdout.strip()
    fields='query,target,fident,alnlen,qstart,qend,qlen,tstart,tend,tlen,evalue,bits,qcov,tcov'
    key=digest([dataset,hashlib.sha256(fasta.read_bytes()).hexdigest(),queries.read_text(),version,fields,'minid.3-qcov.7-e1e-5-sensitive7.5-max100000-v1'])
    hits=folder/'hits.tsv';manifest=folder/'search_manifest.json'
    if not (manifest.exists() and hits.exists() and json.loads(manifest.read_text()).get('key')==key and json.loads(manifest.read_text()).get('hits_sha256')==hashlib.sha256(hits.read_bytes()).hexdigest()):
        args=['wsl','-d',DISTRO,'--','mmseqs','easy-search',linux(queries),linux(fasta),linux(hits),linux(folder/'tmp'),'--threads','6','--min-seq-id','0.3','-c','0.7','--cov-mode','2','-e','1e-5','-s','7.5','--max-seqs','100000','--format-output',fields]
        with (folder/'search.log').open('wb') as log:
            r=subprocess.run(args,stdout=log,stderr=subprocess.STDOUT,timeout=1200)
        if r.returncode:raise RuntimeError('MMseqs2 search failed; inspect extended/search.log')
        manifest.write_text(json.dumps({'key':key,'version':version,'arguments':args,'hits_sha256':hashlib.sha256(hits.read_bytes()).hexdigest()},indent=2))
    rows=[]
    for line in hits.read_text().splitlines():
        values=line.split('\t');r=dict(zip(fields.split(','),values))
        for k in ('fident','evalue','bits','qcov','tcov'):r[k]=float(r[k])
        rows.append(r)
    near={r['target'] for r in rows if r['fident']>=.95 and r['qcov']>=.9}
    original_entries={f['major'][:4].lower() for f in families}|{t[:4].lower() for f in families for t in f['minors']}
    candidates=[]
    for r in rows:
        if not r['query'].startswith('major_') or r['target'] in near:continue
        eligible=[c for c in inventory[r['target']]['chains'] if c['entry'].lower() not in original_entries]
        if not eligible:continue
        candidates.append({'motif':r['query'][6:],'sequence_id':r['target'],'identity':r['fident'],'query_coverage':r['qcov'],'target_coverage':r['tcov'],'evalue':r['evalue'],
            'sequence':inventory[r['target']]['sequence'],'eligible_chains':eligible,'status':'sequence-homolog candidate only; functional annotation and cognate validation pending'})
    candidates.sort(key=lambda r:(r['motif'],-r['identity'],r['sequence_id']));(folder/'candidates.json').write_text(json.dumps(candidates,indent=2))
    summary={'all_reference_chain_models':len(metadata),'unique_reference_sequences':len(inventory),'mmseqs_version':version,'raw_alignment_hits':len(rows),
        'near_original_sequences_excluded':len(near),'original_entries_excluded':len(original_entries),'candidate_unique_sequence_family_pairs':len(candidates),
        'per_family':{f['major']:{'unique_sequences':sum(r['motif']==f['major'] for r in candidates),'chain_models':sum(len(r['eligible_chains']) for r in candidates if r['motif']==f['major'])} for f in families},
        'scope':'candidates drawn from existing complete library, exact-sequence inventory is only a search index; no structures/chains deleted; no claim of validated external accuracy yet',
        'near_rule':'exclude >=95% local identity with >=90% original-query coverage against any of 12 majors or 73 minors; includes domain-level near matches',
        'remaining':'functional metadata checks, sequence-cluster separation, independent MSA correspondences and frozen representation evaluation'}
    (folder/'summary.json').write_text(json.dumps(summary,indent=2));print(summary,flush=True)

if __name__=='__main__':main()
